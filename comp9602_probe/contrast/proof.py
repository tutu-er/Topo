"""Independent calculations for the cost frontier and executable witnesses."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb
from time import perf_counter

import numpy as np
from scipy.optimize import linprog

from multi.algebra import mask, proper, require
from .design import (CP, CT, IDLE, counts, integer_bound, lossless, normalize,
                     price, separation, six, twelve)
from .risk import assess, no_loss, scales


def menu(d, active):
    """All distinct commanded pairs and untouched reporter pairs."""
    active = sorted(active)
    for i in active:
        for k, l in combinations(sorted(set(range(d))-{i}), 2):
            yield i, IDLE, k, l
    for i, j in combinations(active, 2):
        for k, l in combinations(sorted(set(range(d))-{i, j}), 2):
            yield i, j, k, l


def signatures(d, rows, groups=None):
    """Ternary codes for the positive-resistance floor, flat first."""
    if groups is None:
        groups = proper(d)
    if not rows:
        return np.empty((len(groups), 0), dtype=np.int8)
    require(all(normalize(a) == tuple(a) and max(a) < d for a in rows), "Illegal command")
    b = ((np.asarray(groups)[:, None] >> np.arange(d)) & 1).astype(np.int8)
    b = np.column_stack([b, np.zeros(len(b), dtype=np.int8)])
    i, j, k, l = np.asarray(rows).T
    return np.ascontiguousarray((b[:, i]-b[:, j])*(b[:, k]-b[:, l]))


def distinct_after_deletion(g):
    """No hashing. Compare integers with balanced ternary digits or raw bytes."""
    n, length = g.shape
    require(length > 0 and set(np.unique(g)) <= {-1, 0, 1}, "Expected a ternary code")
    if length <= 39:
        terms = g*(3**np.arange(length, dtype=np.int64))
        total = terms.sum(1)
        return [len(np.unique(total-col)) for col in terms.T]
    # Do not attempt to pack a 66-trit number in a 64-bit accumulator.
    num = []
    for k in range(length):
        key = np.ascontiguousarray(np.delete(g, k, axis=1), dtype=np.int8)
        num.append(len(np.unique(key.view(f"V{length-1}"))))
    return num


def cover(d, g):
    """Only comparisons against flat. Necessary in general, not sufficient."""
    groups = np.asarray(proper(d))
    require(np.all(g[0] == 0), "Unexpected flat code")
    touch = np.count_nonzero(g, axis=1)
    return {int(s): int(t) for s, t in zip(groups, touch) if int(s).bit_count() in (2, d-1)}


def direct_lp(d, horizon, hits, metric="hit", active=None, cut=False):
    """Reference with one LP row per pair, no prior grouping of actions."""
    if d > 7:
        raise ValueError("Use only for small reference checks")
    t0 = perf_counter()
    active = range(d) if active is None else active
    rows = list(menu(d, active))
    cost = np.array([float(CP if j == IDLE else CT) for i, j, k, l in rows])
    # Independent definition: compare membership of each endpoint pair.
    g = []
    for s in proper(d):
        v = {i for i in range(d) if s >> i & 1}
        g.append([int(i in v and k in v) - int(i in v and l in v)
                  - int(j in v and k in v) + int(j in v and l in v)
                  for i, j, k, l in rows])
    g = np.asarray(g)
    np.testing.assert_array_equal(g, signatures(d, rows))
    lo, hi = np.triu_indices(len(g), k=1)
    require(metric in ("hit", "sq"), "Unknown metric")
    diff = (g[lo] != g[hi]).astype(float) if metric == "hit" else (g[lo]-g[hi])**2
    A = np.vstack([-diff, np.ones(len(rows))])
    b = np.r_[np.full(len(lo), -float(hits)), float(horizon)]
    if cut:
        require(d >= 4 and metric == "hit" and hits == 1, "Use cut for integer one-hit plans")
        A = np.vstack([A, [-3 if j == IDLE else -5 for i, j, k, l in rows]])
        b = np.r_[b, -2*comb(d, 2)]
    p = linprog(cost, A_ub=A, b_ub=b, method="highs-ds",
                options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9})
    out = dict(d=d, horizon=horizon, demand=hits, metric=metric, cut=cut, actions=len(rows),
               cost=p.fun, pairs=len(lo), status=p.status, iterations=p.nit,
               seconds=perf_counter()-t0)
    require(p.status in (0, 2), "Reference solver did not finish")
    if p.success:
        y = p.ineqlin.marginals
        defect = max(0., (A@p.x-b).max(), -p.x.min(), (A.T@y-cost).max(), y.max(), abs(p.fun-b@y))
        require(defect < 1e-7, "Reference primal/dual residual")
        out.update(dual=float(b@y), violation=float(defect))
    return out


def alias(horizon=39):
    """A deliberately defective design meeting even the individual witness rows."""
    require(horizon in (39, 48), "Defined for 39 or 48 slots")
    out = []
    remaining = horizon-39
    for seed, period in [((0, IDLE, 1, 4), 12), ((0, 1, 2, 3), 12),
                         ((0, 1, 5, 6), 12), ((0, 6, 3, 9), 3)]:
        for r in range(period):
            i, j, k, l = normalize(tuple((x+r) % 12 if x >= 0 else x for x in seed))
            if j >= 0 and remaining and (k % 3 == 0) == (l % 3 == 0):
                remaining -= 1
                out.extend([(i, IDLE, k, l), (j, IDLE, k, l)])
            else:
                out.append((i, j, k, l))
    require(not remaining, "Not enough invisible reporter pairs")
    return out


def check_alias(horizon):
    s, t = mask(range(0, 12, 3)), mask(i for i in range(12) if i % 3)
    rows = alias(horizon)
    g = signatures(12, rows)
    hits = cover(12, g)
    require(min(hits.values()) == 2 and counts(rows) == price(12, horizon), "Budget control")
    code = signatures(12, rows, [s, t])
    require(np.array_equal(code[0], code[1]), "Alias lost")
    return dict(horizon=horizon, rows=rows, s=s, t=t, min_hits_flat=min(hits.values()),
                distinct=len(np.unique(g, axis=0)), signed_word=code[0])


def check_lift(d, rows, active):
    require(set(rows) <= set(menu(d, active)), "Device not available")
    g = signatures(d, rows)
    sizes = distinct_after_deletion(g)
    critical = cover(d, g)
    require(min(critical.values()) == 2 and min(sizes) == len(g), "Failed erasure certificate")
    p, t, cost = counts(rows)
    if d == 12:
        require((p, t, cost) == price(d, len(rows)), "Certificate gap")
    return dict(active=sorted(active), n=len(rows), p=p, t=t, cost=float(cost),
                codewords=len(g), pairs=comb(len(g), 2), min_hits=2, after_loss=1,
                critical_counts=dict(Counter(critical.values())), distinct_after_loss=sizes,
                rows=rows)


def check_one(d, active):
    rows = six(active, 0) if d == 3 else lossless(active)
    g = signatures(d, rows)
    n, length = g.shape
    p, t, cost = counts(rows)
    require(set(rows) <= set(menu(d, active)) and len(np.unique(g, axis=0)) == n,
            "Missing command or coincident codes")
    groups = proper(d)
    incidence = g[[s.bit_count() == 2 for s in groups]] != 0
    degree = incidence.sum(1)
    singles = incidence[degree == 1].sum(0)
    if d == 12:
        require((p, t, cost) == integer_bound(d, 48, 0) and set(singles) == {1}
                and set(degree) == {1, 2}, "Single-coverage argument")
    return dict(d=d, active=sorted(active), rows=rows, p=p, t=t, n=length,
                cost=float(cost), distinct=n, pairs_by_coverage=dict(Counter(map(int, degree))),
                max_owned=int(max(singles)), risk=no_loss(g))


def verify():
    small = []
    for metric in ("hit", "sq"):
        for d, n in [(3, 4), (4, 4), (4, 5), (5, 9), (6, 11), (6, 15), (7, 15)]:
            ans = direct_lp(d, n, 2, metric, (0, 2) if d == 3 else None)
            expected = price(d, n) if d > 3 else counts(six())
            require((ans["status"] == 2) == (expected is None), "Feasibility differs")
            if expected is not None:
                gap = abs(ans["cost"]-float(expected[-1]))
                require(gap < 1e-7, "Full LP disagrees with the formula")
                ans.update(formula=float(expected[-1]), gap=gap)
            small.append(ans)
    for cut in (False, True):
        for d, n in [(4, 3), (5, 6), (6, 9), (6, 12), (7, 14)]:
            ans = direct_lp(d, n, 1, cut=cut)
            expected = integer_bound(d, n, 0) if cut else price(d, n, 1)
            require((ans["status"] == 2) == (expected is None), "Cut infeasibility differs")
            if expected is not None:
                gap = abs(ans["cost"]-float(expected[-1]))
                require(gap < 1.e-7, "Strengthened LP disagrees with the formula")
                ans.update(formula=float(expected[-1]), gap=gap)
            small.append(ans)
    lifts = [check_lift(3, six(active), active) for active in ((0, 2), range(3))]
    for active in [range(12), range(1, 12)]:
        for horizon in (39, 48, 49, 66):
            lifts.append(check_lift(12, twelve(horizon, active), active))
    for x in lifts:
        if x["n"] <= 39:
            x["risk"] = assess(signatures(3 if x["n"] < 39 else 12, x["rows"]))
    once = [check_one(d, a) for d, a in [(3, (0, 2)), (12, range(12)), (12, range(1, 12))]]
    # Removing one transfer from the 48-slot plan costs only 15.6. Fill
    # the spare slot by a pulse. A single surviving hit is guaranteed.
    cheap = twelve()
    cheap[next(i for i, a in enumerate(cheap) if a[1] != IDLE)] = cheap[0]
    g = signatures(12, cheap)
    require(counts(cheap)[2] <= 384 and len(np.unique(g, axis=0)) == len(g)
            and min(cover(12, g).values()) == 1 and separation(12, 48, 384) == Fraction(328, 165),
            "Expected a one-hit schedule with fractional upper bound below two")
    return dict(small=small, lifts=lifts, once=once, scales=scales(),
                bad=[check_alias(n) for n in (39, 48)],
                budget_384=dict(rows=cheap, cost=float(counts(cheap)[2]), hits=1, after_loss=0))
