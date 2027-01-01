"""Shared by make_tables.py and make_figures.py: the collected records, sums over cases, paired comparisons.

Conventions of every table and figure:
  - a method with repetitions (RAND-H 5, RAND-F 2) is averaged within each case first;
  - MAST is pooled: meters kept / meters over the cases; a paired difference is the pooled difference in points;
  - an interval is the 95% percentile interval of 20,000 bootstrap draws of the 24 (seed, n) groups: cases of one seed
    with the same number of meters share the meters' gains and hourly noise draws (node_study.Meters), so the 96 cases
    are not independent (the four layouts are the same in every seed, and this dependence is not removed);
  - better / worse / tied counts cases by their (mean) meters kept; the sign tests are exact and two-sided, over the
    cases and over the groups' summed differences;
  - a certificate count that is not known for every tree is None in every sum ("not verified"), never a smaller number or 0;
  - nothing is dropped in silence: a record that stands twice, a case with another number of repetitions, a value that only some
    repetitions have, and a comparison of two methods on different cases are errors.
"""
import json
import math
from collections import defaultdict

import numpy as np

SETS = ("A", "M", "A+M")
SUMS = ("n", "kept", "right", "rb", "nb", "cab", "cabs", "false", "missed", "false_cab", "exact", "f1", "certified",
        "false_cert", "failed", "seconds", "dual_seconds", "day_seconds", "settled", "committed", "kwh", "kwh_delivered",
        "accepted", "short", "hours", "at_cap", "at_twelve", "orders", "users", "up", "down", "kept_TN", "kept_TL")
KNOWN = ("certified", "false_cert")                          # a sum of these needs every tree


def load(out):
    return json.load(open(f"{out}/paper_data.json", encoding="utf-8"))


def pick(R, point, method, part="A+M", seeds=None):
    """{case: record averaged over its repetitions} of a method at a point; part: A, M or A+M."""
    by = defaultdict(list)
    for r in R:
        if r["point"] == point and r["method"] == method and (part == "A+M" or r["set"] == part) \
                and (seeds is None or r["seed"] in seeds):
            by[r["case"]].append(r)
    out = {}
    if len({len(rs) for rs in by.values()}) > 1:
        raise ValueError(f"{point} {method}: {sorted({len(rs) for rs in by.values()})} repetitions a case")
    for c, rs in by.items():
        if len({r.get("rep", 1) for r in rs}) != len(rs):
            raise ValueError(f"{point} {method} {c}: a repetition stands twice")
        part_of = [k for k in SUMS if k not in KNOWN and 0 < sum(r.get(k) is not None for r in rs) < len(rs)]
        if part_of:
            raise ValueError(f"{point} {method} {c}: only some repetitions have {part_of}")
        x = dict(rs[0], reps=len(rs), all=rs)
        for k in SUMS:
            if k in KNOWN and any(r.get(k) is None for r in rs):
                x[k] = None
            elif all(r.get(k) is not None for r in rs):
                x[k] = sum(r[k] for r in rs)/len(rs)
        x["stopped"] = sum((r.get("solver") or {}).get("stopped", 0) for r in rs)
        x["miqps"] = sum((r.get("solver") or {}).get("miqps", 0) for r in rs)
        x["max_gap"] = max((r.get("solver") or {}).get("max_gap", 0) for r in rs)
        out[c] = x
    return out


def total(X):
    """Sums over the cases, and the rates every table prints."""
    t = {k: sum(x.get(k) or 0 for x in X.values()) for k in SUMS+("stopped", "miqps")}
    N = len(X)
    t.update({k: None for k in KNOWN if any(x.get(k) is None for x in X.values())}, certs=any(x.get("certified") is not None for x in X.values()))
    t.update(N=N, mast=100*t["kept"]/t["n"], path=100*t["right"]/t["n"], behind=100*t["rb"]/t["nb"] if t["nb"] else 0.,
             F1=t["f1"]/N, minutes=t["seconds"]/60/N, max_gap=max(x["max_gap"] for x in X.values()))
    return t


def count(t, k, form=".0f"):
    """A certificate count of a sum (`total`) in words: "none made" for a method without certificates, "not verified" where a tree of the sum has no answer."""
    return "none made" if not t["certs"] else "not verified" if t[k] is None else format(t[k], form)


def group(r):
    return r["seed"], r["n"]


def sign(b, w):
    k = b+w
    return min(1., 2*sum(math.comb(k, i) for i in range(min(b, w)+1))/2**k) if k else 1.


def pair(X, Y, key="kept", draws=20000, seed=813):
    """X minus Y, case by case. Both must hold the same cases; a comparison on fewer is asked for by giving fewer."""
    if set(X) != set(Y):
        raise ValueError(f"other cases: {len(set(X)-set(Y))} only in the first, {len(set(Y)-set(X))} only in the second")
    C = sorted(X)
    d = {c: X[c][key]-Y[c][key] for c in C}
    G = defaultdict(lambda: [0., 0])
    for c in C:
        G[group(X[c])][0] += d[c]
        G[group(X[c])][1] += X[c]["n"]
    g = np.array(list(G.values()), float)
    rng = np.random.default_rng(seed)
    i = rng.integers(0, len(g), (draws, len(g)))
    boot = 100*g[i, 0].sum(1)/g[i, 1].sum(1)
    b, w = sum(x > 1e-9 for x in d.values()), sum(x < -1e-9 for x in d.values())
    gb, gw = int((g[:, 0] > 1e-9).sum()), int((g[:, 0] < -1e-9).sum())
    return dict(cases=len(C), diff=100*g[:, 0].sum()/g[:, 1].sum(), lo=float(np.percentile(boot, 2.5)),
                hi=float(np.percentile(boot, 97.5)), better=b, worse=w, tied=len(C)-b-w, p=sign(b, w), groups=len(g),
                gbetter=gb, gworse=gw, gtied=len(g)-gb-gw, gp=sign(gb, gw))


def show(p):
    return (f"{p['diff']:+.2f} [{p['lo']:+.2f}, {p['hi']:+.2f}] {p['better']}/{p['worse']}/{p['tied']} p {p['p']:.2g}; "
            f"groups {p['gbetter']}/{p['gworse']}/{p['gtied']} p {p['gp']:.2g} (n {p['cases']})")


def interval(X, draws=20000, seed=813):
    """The pooled MAST (%) of X and its 95% interval over the (seed, n) groups."""
    G = defaultdict(lambda: [0., 0])
    for x in X.values():
        G[group(x)][0] += x["kept"]
        G[group(x)][1] += x["n"]
    g = np.array(list(G.values()), float)
    i = np.random.default_rng(seed).integers(0, len(g), (draws, len(g)))
    boot = 100*g[i, 0].sum(1)/g[i, 1].sum(1)
    return 100*g[:, 0].sum()/g[:, 1].sum(), float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))
