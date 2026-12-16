"""Finite LPs in the scalar trunk shifts with rational bounds on the continuous game."""
from fractions import Fraction
import math
from time import perf_counter

import numpy as np
from scipy.optimize import linprog

from .algebra import require

D = 1 << 19        # units for a dual shift
W = 1 << 36        # units for dual resource prices and row weights
WEIGHT = 1 << 40   # LP primal witness only
EPS = 2e-7
LIMIT = 150


def design_grid(game, w, b, k):
    """Idle absorbs rounding residue, including any primal feasibility tolerance."""
    n = np.floor(np.maximum(0., w)*WEIGHT).astype(np.int64)
    n[0] = WEIGHT-n[1:].sum()
    cost = int(game.price @ n)-WEIGHT*b
    slots = int(game.meters @ n)-WEIGHT*k
    if max(-n[0], cost, slots) > 0:
        for i in np.argsort(-n[1:])+1:
            need = max(-int(n[0]), math.ceil(cost/int(game.price[i])), math.ceil(slots/int(game.meters[i])))
            if need <= 0:
                break
            take = min(int(n[i]), need)
            n[i] -= take
            n[0] += take
            cost -= take*int(game.price[i])
            slots -= take*int(game.meters[i])
    game.feasible(n, b, k)
    return n


def master(game, b, k, scores):
    m = len(game.actions)
    A = np.vstack((game.price, game.meters, -scores))
    r = linprog(np.r_[np.zeros(m), -1.],
                A_ub=np.column_stack((A, np.r_[0., 0., np.ones(len(scores))])),
                b_ub=np.r_[b, k, np.zeros(len(scores))],
                A_eq=np.r_[np.ones(m), 0.][None, :], b_eq=[1.],
                bounds=[(0., None)]*m + [(None, None)], method="highs-ds",
                options={"primal_feasibility_tolerance": 1e-9,
                         "dual_feasibility_tolerance": 1e-9, "time_limit": 30.})
    if not r.success:
        raise ArithmeticError(f"Restricted master status {r.status}: {r.message}")
    n = design_grid(game, r.x[:-1], b, k)
    return n, -r.fun, np.maximum(0., -r.ineqlin.marginals)


def dual_grid(dual, pairs, shifts):
    require(dual[2:].sum() > 0, "No cut weights in LP dual")
    alpha = np.floor(W*dual[2:]/dual[2:].sum()).astype(np.int64)
    alpha[np.argmax(alpha)] += W-alpha.sum()
    return {"prices": [round(float(x)*W) for x in dual[:2]],
            "mix": [[int(pairs[i]), int(shifts[i]), int(alpha[i])] for i in np.flatnonzero(alpha)]}


def upper(game, b, k, witness):
    """Exact dual bound evaluated on all columns, including unused actions."""
    lam, mu = witness["prices"]
    mix = witness["mix"]
    require(min(lam, mu) >= 0 and sum(r[2] for r in mix) == W, "Dual normalization")
    require(all(0 <= p < len(game.A) and abs(d) <= D and n > 0 for p, d, n in mix),
            "Invalid shift or mass")
    p, d, n = np.array(mix, dtype=np.int64).T
    # |A|<=48, |B|<=4. The two int64 products are bounded by 48W and 4DW.
    # All larger quantities below use unbounded Python integers.
    a = n @ game.A[p]
    y = (n*d) @ game.B[p]
    z = sum(weight*delta*delta for _, delta, weight in mix)
    vals = (int(x)*D*D + 2*int(t)*D + int(c)*z +
            3*D*D*(lam*(b-int(cost)) + mu*(k-int(read)))
            for x, t, c, cost, read in zip(a, y, game.C, game.price, game.meters))
    return Fraction(max(vals), 3*W*D*D)


def cut_scores(game, p, ds):
    d = np.asarray(ds, dtype=float)[:, None]/D
    return (game.A[p]+2*d*game.B[p]+d*d*game.C)/3


def as_upper(x):
    return math.nextafter(float(x), math.inf) if x else 0.


def as_lower(x):
    return math.nextafter(float(x), -math.inf) if x else 0.


def compact(n):
    return [[int(i), int(n[i])] for i in np.flatnonzero(n)]


def expand(game, entries):
    n = np.zeros(len(game.actions), np.int64)
    for i, v in entries:
        require(0 <= i < len(n) and v > 0 and n[i] == 0, "Noncanonical action counts")
        n[i] = v
    return n


def solve(game, b, k, tol=EPS, limit=LIMIT):
    start = perf_counter()
    require(tol > 0 and min(b, k) >= 0 and limit > 0, "Bad tolerance or resource limit")
    lo, hi = None, None
    pairs, shifts = list(range(len(game.A))), [0]*len(game.A)
    seen = set(zip(pairs, shifts))
    trace, reason = [], "iteration_limit"
    for iteration in range(1, limit+1):
        t0 = perf_counter()
        n, value, dual = master(game, b, k, cut_scores(game, pairs, shifts))
        lp_s = perf_counter()-t0
        witness = dual_grid(dual, pairs, shifts)
        u = upper(game, b, k, witness)
        v, worst = game.minimum(n)
        require(v <= u and abs(value-float(u)) <= 5e-7, "Inconsistent LP value")
        if lo is None or v > lo:
            lo, best, best_it = v, n.copy(), iteration
        if hi is None or u < hi:
            hi, best_dual, upper_it = u, witness, iteration
        require(hi >= lo, "Invalid game bounds")
        trace.append(dict(it=iteration, rows=len(pairs), design=compact(n), witness=witness, worst=worst,
                          value=value, lp_upper=as_upper(u), candidate=as_lower(v),
                          upper=as_upper(hi), lower=as_lower(lo), gap=as_upper(hi-lo),
                          lp_s=lp_s, check_s=perf_counter()-t0-lp_s, elapsed_s=perf_counter()-start))
        if hi-lo <= Fraction(str(tol)):
            reason = "absolute_gap"
            break
        # Add one shift for every violating pair. At C=0, shift 0 is exact.
        fixed, minimizers = game.distance(n)
        changed = False
        for p in np.flatnonzero(fixed < value-tol/8):
            key = (int(p), int(round(minimizers[p]*D)))
            if key not in seen:
                seen.add(key)
                pairs.append(key[0])
                shifts.append(key[1])
                changed = True
        if not changed:
            reason = "stalled"
            break
    return dict(lower=as_lower(lo), upper=as_upper(hi), gap=as_upper(hi-lo), best_it=best_it,
                upper_it=upper_it, design=compact(best), witness=best_dual, trace=trace,
                iterations=len(trace), reason=reason, seconds=perf_counter()-start)


def point(game, b, k, fit):
    start = perf_counter()
    vals = game.fit_scores(fit)
    n, nominal, dual = master(game, b, k, vals)
    mass = dual[2:]/sum(dual[2:])
    # One independent floating-point check of the finite fitted-pair LP.
    ub = max(mass@vals + dual[0]*(b-game.price) + dual[1]*(k-game.meters))
    actual = min(vals@(n/n.sum()))
    require(abs(ub-nominal) < 1e-6 and abs(actual-nominal) < 1e-6, "Point LP mismatch")
    return dict(design=compact(n), nominal=float(actual), upper=float(ub), seconds=perf_counter()-start)
