"""Offline 48-trial schedule inspector for the exact N6 reading curve."""
import argparse
import csv
from fractions import Fraction as F
import json
from math import erf, sqrt
from pathlib import Path

import numpy as np

from .algebra import Action, IDLE, G, menu, require
from .reliability import features, ceiling
from .frontier import plan, N
from .schedules import signature_check

HERE = Path(__file__).resolve().parent
ACTIVE = tuple(range(1, 12))   # N6 seed 66, with A unavailable for interventions.
ALLOWED = set(menu(12, ACTIVE))
SAMPLES = (1, 60, 600, 2146)


def support(s):
    return "".join(chr(65+j) for j in range(12) if (s >> j) & 1)


def demonstration(limit):
    """For a zero guarantee, keep the 61-slot plan except its only single pulse.

    Use a prefix of the remaining readings. If necessary keep just one
    meter in the last funded trial. This instance uses exactly the
    requested number of slots, even when the guaranteed value is zero.
    """
    if limit >= 61:
        return plan(limit, ACTIVE)
    todo, out = limit, []
    for act in plan(61, ACTIVE):
        if len(act.read) <= 1 or not todo:
            out.append(IDLE)
        else:
            used = act.read[:todo]
            out.append(Action(act.up, act.down, used))
            todo -= len(used)
    require(todo == 0, "Insufficient slots in demonstration")
    return out


def ip(a, b):
    """Inverse-covariance product in units of G for a single action."""
    return 2*sum(x*y for x, y in zip(a, b, strict=True))-F(2, 1+len(a))*sum(a)*sum(b)


def signals(orders, rivals, exact):
    """Return action-wise unshifted bits, residuals, contributions and shared trunk offset."""
    small, large = rivals
    require(small & large == small and small != large, "Expected a nested witness for these plans")
    u, v = [[a.code(s) for a in orders] for s in rivals]
    delta = [tuple(x-y for x, y in zip(l, r)) for l, r in zip(u, v)]
    base = [(a.single,)*len(a.read) for a in orders]
    num = sum(ip(x, y) for x, y in zip(base, delta))
    den = sum(ip(x, x) for x in base)
    shift = -num/den if den else F(0)
    require(abs(shift) <= 1, "Trunk range")
    rows, total, changed = [], F(0), []
    for i, act in enumerate(orders):
        if any(delta[i]):
            changed.append(i)
        res = [x+shift*t for x, t in zip(delta[i], base[i])]
        score = ip(res, res)
        total += score
        rows.append([act.up, act.down, act.read, u[i], v[i], list(map(float, res)), float(score)])
    require(total == exact, f"Total distance mismatch: {total}, {exact}")
    require(len(changed) == int(exact > 0), "Unexpected number of affected trials")
    return dict(trees=[support(s) for s in rivals], shift=float(4*shift),
                focus=changed[0] if changed else next((i for i, a in enumerate(orders) if a.price), 0),
                rows=rows)


def model(limit, value, witness, table):
    orders = demonstration(limit)
    require(len(orders) == N and set(orders) <= ALLOWED and sum(len(a.read) for a in orders) == limit,
            "Schedule ineligible")
    cost = sum(a.price for a in orders)
    require(cost <= 1728, "Over budget")
    # A canonical label i is mapped to i+1, except 11 -> 0.
    def relabel(s):
        return ((s << 1) % 4096) + (s >> 11)
    pair = tuple(relabel(x) for x in witness)
    signal = signals(orders, pair, value)
    counts = [sum(a.price == price for a in orders) for price in (36, 156, 0)]
    risk, counts95 = {}, None
    if limit:
        z, w, b, c = features(orders)
        flat, times = np.unique((z*z)@w*c-b*b, return_counts=True)
        dist = times, flat/(3*c)
        require(sum(times) == 4083 and int(flat[0]) == 0, "Incomplete family")
    if limit >= 61:
        counts95 = [int(table[limit][field]) for field in ("necessary_K95", "sufficient_K95")]
    for k in SAMPLES:
        d = G(k)*float(value)
        two = (1+erf(sqrt(d)/2))/2
        many = ceiling(k, dist) if limit else 1/4083
        if limit >= 61:
            require(abs(many-float(table[limit][f"upper_{k}"])) < 1.e-12 and
                    abs(two-float(table[limit][f"binary_{k}"])) < 1.e-12, "Sampling mismatch")
        require(0 < many <= two+1.e-12, "Unexpected order of accuracy bounds")
        risk[k] = [d, two, many]
    return dict(limit=limit, risk=risk, value=float(value), exact=str(value), counts95=counts95,
                cost=cost/10, counts=counts, **signal)


def build(target, archive=None):
    with (HERE/"results/curve.csv").open(encoding="utf8") as f:
        curve = list(csv.DictReader(f))
    require([int(z["slots"]) for z in curve] == list(range(97)), "Incomplete curve")
    with (HERE/"results/sampling.csv").open(encoding="utf8") as f:
        table = {int(row["slots"]): row for row in csv.DictReader(f)}
    require(sorted(table) == list(range(61, 97)), "Sampling table")
    records = None
    if archive:
        from .records import read
        records = read(archive/"curve.json.gz")["rows"]
        require(all(t["index_map"]["n6-66-0"] == [*ACTIVE, 0] for t in records), "Actuator map")
    results = {}
    for cap in range(61, 97):
        z = records[cap]["exhaustive"] if records else signature_check(12, plan(cap))
        require(z["positive"] == 8333403 and z["fraction"] == curve[cap]["per_trial"], "Candidate scan")
        results[cap] = z["minimizer"]
    data = [model(i, F(z["total"]), results[max(61, i)], table) for i, z in enumerate(curve)]
    for r, z in zip(data, curve):
        require(abs(r["risk"][60][0]-float(z["D_60"])) < 1e-14 and
                abs(r["risk"][60][1]-float(z["accuracy_60"])) < 1e-14, "Risk mismatch")
    template = (HERE/"explorer.html").read_text(encoding="utf8")
    require(template.count("@@RECORDS@@") == 1, "Template data tag")
    content = template.replace("@@RECORDS@@", json.dumps(data, allow_nan=False, separators=(",", ":")))
    require(len(content.encode("utf8")) < 1000000 and "https://" not in content, "Expect self-contained page")
    target.parent.mkdir(exist_ok=True, parents=True)
    with target.open("x", encoding="utf8", newline="\n") as f:
        f.write(content)
    print("Validated 97 limits, 4656 trial rows and 388 pairs of Gaussian bounds")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("target", type=Path)
    ap.add_argument("--archive", type=Path, help="use verified minimizers from the supplementary run")
    options = ap.parse_args()
    build(options.target, options.archive)
