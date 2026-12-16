"""Post-run check of voltage feasibility over the larger engineering boxes.

Start from the noon readings, terminal memberships and quoted actions.
Compute each extremum by choosing endpoints branch by branch. No conic
solver, fitted coefficients or history matrix enters this calculation.
"""
import argparse
from fractions import Fraction
import json
import math
from pathlib import Path

from probe.model import make_case
from prepare import CONFIG


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def lines(path):
    return [json.loads(line) for line in path.read_text(encoding="utf8").splitlines()]


def average(x):
    return sum(Fraction(float(a)) for a in x) / len(x)


def noon(inputs):
    h = inputs.history
    rows = slice(CONFIG["forecast_hour"], None, 24)
    p, q = ([average(col) for col in h[field][rows].T] for field in ("P", "Q"))
    return p, q, average(h["V0sq"][rows])


def bounds(inputs, floor, p, q, source, added):
    n = len(p)
    common = tuple(range(n))
    old = [(i,) for i in common] + list(inputs.laterals) + [common]
    require(inputs.group not in old, "Repeated branch")
    low, high = [source]*n, [source]*n
    # (2 * 0.001 ohm) / (0.4 kV squared / 0.2 MVA) = 1/400.
    for group in old + ([inputs.group] if added else []):
        extra = group == inputs.group
        a = sum(p[j] for j in group) / 400
        b = sum(q[j] for j in group) / 400
        r0 = floor if extra else 0
        r1 = CONFIG["segment_r_max_mohm" if extra else "r_max_mohm"]
        x1 = CONFIG["segment_x_max_mohm" if extra else "x_max_mohm"]
        for i in group:
            low[i] -= max(a*r0, a*r1) + max(0, b*x1)
            high[i] -= min(a*r0, a*r1) + min(0, b*x1)
    return list(zip(low, high))


def evaluate(grid):
    inputs, records, low, high, widths = {}, [], [], [], []
    for row in lines(grid / "history.jsonl"):
        family, seed, r = row["name"].split("-")
        data = make_case(family, int(seed), int(r)).inputs
        require(list(data.group) == row["group"], "Changed proposal")
        require(row["ps"] == 2 and row["hours"] == 192, "Unexpected main history")
        inputs[row["name"]] = (data, noon(data), row["sigma2"], row["roles"])
    for g in lines(grid / "gates.jsonl"):
        if g["status"] != "ready":
            continue
        data, (p, q, source), sigma2, (a, _, c) = inputs[g["case"]]
        noise = 2.33*math.sqrt(sigma2)/2
        band = (.96 + noise, 1.035 - noise)
        require(list(band) == g["v_band"], "Inconsistent buffer")
        v0, v1 = [Fraction(v)**2 for v in band]
        require(v0 <= source <= v1, "Unacceptable source")
        changes = ((0, 0), (3, 0), (0, 3), (3, -3))
        for bid, (ka, kc) in zip(g["screen"], changes, strict=True):
            u = [Fraction(0)] * len(p)
            u[a], u[c] = Fraction(ka, 200), Fraction(kc, 200)
            require(list(map(float, u)) == bid["order"] and bid["accepted"], "Unexpected action")
            for j, shift in enumerate(u):
                require(-data.room_down[j] <= float(shift) <= data.room_up[j], "Device range")
            require(bid["cost"] == round(1.2*(ka + max(kc, 0)) - 4*min(kc, 0), 2), "Price")
            after = [x+y for x, y in zip(p, u)]
            require(sum(after)**2 + sum(q)**2 <= 1, "Transformer capacity")
            for added, ends in zip((False, True), bid["voltage"], strict=True):
                outer = bounds(data, g["floor"], after, q, source, added)
                for (lo, hi), tighter in zip(outer, ends, strict=True):
                    require(v0 <= lo <= hi <= v1, "Box crossed a buffered limit")
                    # Allow 1e-10 for outward rounding of the archived cone bounds
                    # and for different floating-point orders in the noon mean.
                    require(lo-1e-10 <= tighter["lo"] <= tighter["hi"] <= hi+1e-10, "Nesting")
                    low.append(lo)
                    high.append(hi)
                    widths.append(min(math.sqrt(lo)-band[0], band[1]-math.sqrt(hi)))
            records.append(g["id"])
    require((len(inputs), len(set(records)), len(records), len(low)*2) == (24, 38, 152, 14688),
            "Expected the complete primary grid")
    return dict(histories=len(inputs), ready=len(set(records)), menu_entries=len(records),
                box_extrema=len(low)*2, min_pu=math.sqrt(min(low)), max_pu=math.sqrt(max(high)),
                minimum_buffered_terminal_slack_pu=min(widths))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("grid", type=Path)
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    report = json.dumps(evaluate(args.grid), indent=2) + "\n"
    if args.out:
        args.out.parent.mkdir(exist_ok=True, parents=True)
        args.out.write_text(report, encoding="utf8", newline="\n")
    print(report, end="")
