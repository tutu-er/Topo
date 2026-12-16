"""Necessary and sufficient sample counts under the matched Gaussian model.

K is the number of independent samples at EACH meter in EACH of the two
windows. Correct means selecting exactly the true tree. A decoder may abstain.
The primary AC outcomes and the distance-optimal designs are left unchanged.
"""
import argparse
import csv
from dataclasses import asdict
from fractions import Fraction as F
from math import comb
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import csr_matrix
from scipy.special import ndtr, ndtri

from .algebra import G, proper, require
from .frontier import D, N, COST, plan
from .records import inputs, read, save
from .schedules import schedule61, schedule96

SIZES = tuple(range(2, D))
WINDOWS = (1, 60, 600, 2146)
TARGET = .95
MARGIN = 4.6
SOURCES = ["frontier.py", "reliability.py", "RELIABILITY.md"]


def mean_scores(r):
    """Mean against flat for groups of size r at trunk shift -a. Order P1,P2,T1,T2."""
    a = F(r*(r-1), D*(D-1))
    v = a*(1-a)
    j = a*F(D-r, D-2)
    return v, F(4, 3)*(v+j), 2*j, F(8, 3)*j*(2-F(r-2, D-3))


def edge_distance(m):
    """One two-lateral group. Count each transfer hit twice."""
    return F(4*m, 3)-F(m*m, 144)


def universal(integer):
    """Lower bounds on the mass used by disjoint outputs under a common flat law.

    Each pair (multiplicity, distance in units of G) applies AFTER Jensen.
    The continuous relaxation is attained by uniform two-meter pulses
    on the fully actuated menu. The integral improvement for size two
    follows from a separate hit count. It is not an achievability result.
    """
    rows = [(1, F(0))]
    for r in SIZES:
        a, b, c, d = mean_scores(r)
        require(a <= b and c <= d <= 4*b and 4*36 < 156, "Per-CNY dominance")
        if integer and r == 2:
            rows += [(36, edge_distance(1)), (30, edge_distance(2))]
        else:
            rows.append((comb(D, r), N*b))
    require(sum(t for t, u in rows) == 4083, "Incomplete reference family")
    return rows


def array(rows):
    return np.asarray([n for n, _ in rows]), np.asarray([float(x) for _, x in rows])


def occupancy(p, k, dist):
    """Minimum Q mass by Neyman-Pearson, including Q's own declaration."""
    counts, u = dist
    return float(counts @ ndtr(ndtri(p)-np.sqrt(2*G(k)*u)))


def ceiling(k, dist):
    upper = ndtr(2.)
    require(occupancy(upper, k, dist) > 1, "Outside the convexity range")
    out = brentq(lambda p: occupancy(p, k, dist)-1, 1.e-9, upper, xtol=1.e-14)
    require(abs(occupancy(out, k, dist)-1) < 1.e-10, "Bad probability root")
    return float(out)


def first_integer(ok):
    start, stop = 0, 1
    while not ok(stop):
        start, stop = stop, 2*stop
        require(stop < 1 << 24, "No finite threshold found")
    while stop-start > 1:
        mid = (start+stop)//2
        if ok(mid):
            stop = mid
        else:
            start = mid
    return stop


def necessary(dist):
    out = {f"upper_{k}": ceiling(k, dist) for k in WINDOWS}
    n = first_integer(lambda k: occupancy(TARGET, k, dist) <= 1)
    a, b = (occupancy(TARGET, k, dist) for k in (n-1, n))
    require(a > 1+1.e-9 and b < 1-1.e-9, "Ambiguous necessary sample count")
    return dict(**out, necessary_K95=n, previous_mass=a, current_mass=b)


def features(orders):
    """3 times the normalized quadratic form in sum-and-difference coordinates.

    A single coordinate x gives 3x^2. A double (x,y) gives (x+y)^2
    + 3(x-y)^2. The common trunk vector is 1 for a single pulse, 2
    for its double sum, and zero for a double difference or any transfer.
    """
    s = np.array(proper(D), dtype=np.int64)
    incidence = (s[:, None] >> np.arange(D)) & 1
    columns, weights, trunk = [], [], []
    for a in orders:
        if not a.read:
            continue
        sign = incidence[:, a.up].copy()
        if not a.single:
            sign -= incidence[:, a.down]
        x = sign * incidence[:, a.read[0]]
        if len(a.read) == 1:
            columns.append(x)
            weights.append(3)
            trunk.append(a.single)
        else:
            y = sign * incidence[:, a.read[1]]
            columns.extend([x+y, x-y])
            weights.extend([1, 3])
            trunk.extend([2*a.single, 0])
    z = np.column_stack(columns)
    w, v = np.array(weights), np.array(trunk)
    c, b = int(v @ (w*v)), z @ (w*v)
    require(c > 0 and b.min() == 0 and b.max() <= c, "Common flat trunk does not work")
    return z, w, b, c


def geometry(orders):
    """Count exact distance numerators by row. O(H^2 M) arithmetic in small blocks."""
    z, w, b, c = features(orders)
    n = len(z)
    diag = (z*z) @ w
    flat = c*diag-b*b
    den = 3*c
    require(flat[0] == 0 and min(flat[1:]) > 0, "Flat has a duplicate")
    keys, values, offsets = [], [], [0]
    # Integer sums of products are exact in fp64, absolute partial sums <= 12*96.
    require(z.shape[1] <= 96 and abs(z).max() <= 2 and max(w) <= 3, "Unexpected menu")
    x, y = z.astype(float), (z*w).astype(float).T.copy()
    for i in range(0, n, 128):
        ids = np.arange(i, min(i+128, n))
        cross = (x[ids] @ y).astype(np.int64)
        t = c*(diag[ids, None]+diag-2*cross)-(b[ids, None]-b)**2
        require(t.min() == 0 and np.array_equal(t[:, 0], flat[ids]), "Reference mismatch")
        for j, row in zip(ids, t):
            count = np.bincount(row)
            require(row[j] == 0 and count[0] == 1, "Expected complete separation")
            ix = np.flatnonzero(count)[1:]
            keys.append(ix)
            values.append(count[ix])
            offsets.append(offsets[-1]+len(ix))
    keys = np.concatenate(keys)
    support = np.flatnonzero(np.bincount(keys))
    mapping = np.empty(support[-1]+1, dtype=np.int32)
    mapping[support] = np.arange(len(support))
    weights = csr_matrix((np.concatenate(values), mapping[keys], offsets), shape=(n, len(support)))
    require(np.all(weights.sum(1).A1 == n-1) and np.all(weights.sum(0).A1 % 2 == 0), "Pair counts")
    return flat, support, den, weights


def tails(k, support, den, hist):
    """One Gaussian probability per opponent distance, then a separate sum per true tree."""
    d = G(k)*(support/den)
    sums = hist @ ndtr((MARGIN-d)/np.sqrt(2*d))
    j = int(np.argmax(sums))
    return float(sums[j]), j


def schedule(s, orders, published, expected, bound):
    require(len(orders) == N and sum(a.price for a in orders) <= COST, "Physical schedule")
    require(sum(len(a.read) for a in orders) == s, "Slots")
    for a, raw in zip(orders, published, strict=True):
        require(dict(asdict(a), read=list(a.read)) == raw, "Published action changed")
    flat, support, den, hist = geometry(orders)
    minimum = F(int(support[0]), den)
    require(minimum == expected, "Independent distance reconstruction")
    values, counts = np.unique(flat, return_counts=True)
    fixed = necessary((counts, values/den))
    pair = {f"binary_{k}": float(ndtr(np.sqrt(G(k)*float(minimum)/2))) for k in WINDOWS}
    for k in WINDOWS:
        require(fixed[f"upper_{k}"] <= min(pair[f"binary_{k}"], bound[f"upper_{k}"])+1.e-12,
                "Contradictory bounds")
    n = first_integer(lambda k: tails(k, support, den, hist)[0] <= 1-TARGET)
    prev, _ = tails(n-1, support, den, hist)
    current, j = tails(n, support, den, hist)
    require(prev > .05+1.e-10 and current < .05-1.e-10, "Ambiguous sufficient count")
    require(bound["necessary_K95"] <= fixed["necessary_K95"] <= n, "Reversed K limits")
    return dict(slots=s, **pair, **fixed, sufficient_K95=n, previous_union=prev,
                current_union=current, worst_mask=proper(D)[j], pair_levels=len(support))


def output_csv(path, result):
    with path.open("x", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=result[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(result)


def main(frontier, raw, target):
    """Record bounds for the full history gate and the exact plans already tested."""
    base = read(frontier/"curve.json.gz")
    cases = {}
    for r in base["histories"]:
        require(r["covered"] == r["candidates"] and r["min_endpoint_slack"] > 0, "Full family premise")
        case = r["case"]
        cases[case] = cases.get(case, 0)+r["covered"]
    require(len(cases) == 4 and set(cases.values()) == {4083}, "History coverage")
    original = inputs(SOURCES)
    relax, integral = [necessary(array(universal(v))) for v in (False, True)]
    result = []
    for s in range(61, 97):
        record = base["rows"][s]
        require(record["slots"] == s, "Invalid sweep order")
        row = schedule(s, plan(s), record["plan"], F(record["upper"]["total"]), integral)
        print(s, round(row["upper_60"], 8), row["necessary_K95"], row["sufficient_K95"], flush=True)
        result.append(row)
    endpoints = []
    for name in sorted(cases):
        rec = read(raw/"full"/(name+".json.gz"))
        active = rec["active"]
        for row, generator, s in zip(rec["actual_plans"], (schedule61, schedule96), (61, 96), strict=True):
            require(row["slots"] == s, "Endpoint order")
            optimum = F(base["rows"][s]["upper"]["total"])
            require(row["fraction"] == str(optimum/N), "Endpoint mismatch")
            z = schedule(s, generator(active), row["orders"], optimum, integral)
            endpoints.append(dict(case=name, **z))
            print(name, s, round(z["upper_60"], 8), z["necessary_K95"], z["sufficient_K95"], flush=True)
    require(original == inputs(SOURCES), "Source drift")
    target.mkdir(exist_ok=True, parents=True)
    output_csv(target/"sampling.csv", result)
    output_csv(target/"sampling_primary.csv", endpoints)
    save(target/"reliability.json", dict(software=original, histories=cases, K=list(WINDOWS),
                                         target=TARGET, tau=MARGIN, relaxed=relax, integer=integral,
                                         universal_terms=[[m, str(v)] for m, v in universal(True)],
                                         schedules=len(result), primary_rows=len(endpoints),
                                         checks=(len(result)+len(endpoints))*comb(4083, 2)))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("frontier", type=Path)
    ap.add_argument("raw", type=Path)
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    main(args.frontier, args.raw, args.out)
