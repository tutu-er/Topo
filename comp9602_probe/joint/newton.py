"""A second-order step for the optimal decision accuracy as a function of w.

Differentiate the risk equalization once. The second derivative follows
by cancellation of the unknown second derivatives of all pair margins.
No finite differences or automatic differentiation in the algorithm.
A separate global LP, not a quadratic prediction, gives the upper rate.
"""
from dataclasses import dataclass
from math import sqrt
from time import perf_counter

import clarabel as cl
import numpy as np
from scipy import sparse

from multi.algebra import require
from multi.solve import WEIGHT, design_grid
from .balance import Decisions, phi
from .design import Cut, optimize, solve_lp, unique_binary


@dataclass
class Model:
    gradient: np.ndarray   # gradient of s divided by s
    physical: np.ndarray   # distance and trunk terms in -Hess(s)/s
    decision: np.ndarray   # change in optimal margins in -Hess(s)/s
    tangent_error: float
    ridge: float
    frozen: bool


def curvature(p, w, f, rows, shift, test, dec):
    """Scaled first and second derivatives at an interior information point.

    At zero pulse mass use a smooth extension with the current trunk
    shifts fixed. The candidate is still checked on the exact problem.
    The same extension is used if the denominator is below 1e-11.
    """
    g = p.graph
    s, t = test.s, test.margin
    i, j, m = dec.i, dec.j, dec.m
    r = np.sqrt(f)
    dr = rows/(2*r[:, None])
    lengths, growth = np.tile(r, 2), np.tile(dr, (2, 1))
    rev = np.roll(t, g.p)
    v = m*phi(t)/lengths
    total = np.bincount(i, v, g.n)
    require(min(total) > 0, "Degenerate row derivative")
    v /= total[i]
    prob = np.bincount(i*g.n+j, v, g.n**2).reshape(g.n, g.n)
    b = np.bincount(i, v*t*lengths, g.n)
    rhs = np.zeros((g.n, p.m))
    np.add.at(rhs, i, -(s*v*rev)[:, None]*growth)
    # Use a common graph Jacobian for all action directions.
    factor = test.support*r/(test.support@f)        # mu/(mu^T r)
    grad = factor@dr
    for ridge in (0., 1.e-11):
        lhs = np.eye(g.n)-((1-ridge)*prob+ridge/g.n)
        try:
            v = np.linalg.solve(np.column_stack((lhs[:, :-1], -b)), rhs)
        except np.linalg.LinAlgError:
            if ridge:
                raise
            continue
        ds = v[-1]
        error = float(max(abs(ds/s-grad)))
        if error < 1e-6 or ridge:
            break
    dy = np.vstack((v[:-1], np.zeros(p.m)))
    dt = ((rev/lengths)[:, None]*growth+(dy[i]-dy[j])/(s*lengths[:, None])
          -np.outer(t, ds/s))
    physical = (dr.T*(factor/r))@dr
    c = p.C@w
    if c > 1e-11:
        h = p.B+shift[:, None]*p.C
        physical += (h.T*(factor/(r*c)))@h
    decision = (dt.T*(np.tile(factor, 2)*s*t))@dt
    require(np.all(np.isfinite(physical+decision)) and error < 1e-4, "Unstable tangent")
    return Model(grad, physical, decision, error, ridge, bool(c <= 1e-11))


def subproblem(p, b, k, w, model, physical_only=False):
    """A QP over feasible allocations. Its objective never enters a certificate."""
    m = p.m
    h = model.physical.copy()
    if not physical_only:
        h += model.decision
    h += 1e-9*np.eye(m)
    q = -h@w-model.gradient
    a = sparse.csc_matrix(np.vstack([np.ones(m), p.price/36, p.meters, -np.eye(m)]))
    rhs = np.r_[1., b/36., k, np.zeros(m)]
    settings = cl.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 1
    settings.max_iter = 150
    settings.time_limit = 15.
    settings.tol_gap_abs = settings.tol_feas = settings.tol_gap_rel = 1e-11
    res = cl.DefaultSolver(sparse.csc_matrix(np.triu(h)), q, a, rhs,
                           [cl.ZeroConeT(1), cl.NonnegativeConeT(m+2)], settings).solve()
    return np.asarray(res.x), str(res.status), res.iterations


def accelerate(p, b, k, eps=.05, tol=2e-6, cap=250, period=12, physical_only=False):
    """Global bound at every accepted point, with periodic LP maximizers.

    A positive-distance initialization is part of the timing. All
    exploratory points are rounded onto the feasible resource grid.
    """
    begin = perf_counter()
    require(period > 0 and cap > 0 and tol > 0, "Invalid iteration controls")
    dec = Decisions(p.graph, eps)
    first = optimize(p, b, k, eps, "distance", tol=1e-6)
    require(first["rate"] > 0, "Zero maximin rate")
    cuts = list(unique_binary(first["proof"][1]))
    w = first["w"]
    lo, hi, hist, log = 0., np.inf, [], []
    calls = 0

    def evaluate(x, threshold=0.):
        nonlocal calls
        f, rows, shift = p.project(x)
        if min(f) <= threshold:
            return f, rows, shift, None
        calls += 1
        return f, rows, shift, dec.optimize(f)

    current = evaluate(w)
    for it in range(1, cap+1):
        f, rows, shift, t = current
        if t is not None:
            cuts.append(Cut(t.support@rows, shift, t, -1, np.sqrt(f)))
            if t.rate > lo:
                lo, best = t.rate, (w, t)
        else:
            j = int(np.argmin(f))
            cuts.append(Cut(rows[j], shift, None, j))
        sol, up, dual = solve_lp(p, b, k, cuts)
        if up < hi:
            hi, proof = up, (dual, tuple(cuts))
        require(0 < lo <= hi+2e-9, "Inverted Newton bounds")
        hist.append((lo, hi, len(cuts), t.iterations if t else 0, perf_counter()-begin,
                     t.max_residual if t else 0., float(t.support@f/t.rate-1) if t else 0.))
        if hi <= lo*(1+tol) or it == cap:
            break

        info = dict(move="LP", calls=calls, backtracks=0, qp=None)
        log.append(info)
        if t is not None and it % period != 0:
            try:
                model = curvature(p, w, f, rows, shift, t, dec)
                z, status, count = subproblem(p, b, k, w, model, physical_only)
                info.update(qp=status, qp_iterations=count, frozen=model.frozen,
                            tangent_error=model.tangent_error, ridge=model.ridge)
                step = z-w
                inc = model.gradient@step
                if status in ("Solved", "AlmostSolved") and inc > 0 and np.all(np.isfinite(z)):
                    for attempt in range(11):
                        scale = 2.**(-attempt)
                        v = design_grid(p, w+scale*step, b, k)/WEIGHT
                        trial = evaluate(v, t.rate)
                        if trial[3] and sqrt(trial[3].rate/t.rate) > 1+1e-4*scale*inc:
                            w, current = v, trial
                            info.update(move="QP", backtracks=attempt)
                            break
                    else:
                        info["backtracks"] = 11
            except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
                info["failure"] = repr(exc)
            if info["move"] == "QP":
                continue
        # With exact arithmetic the next supporting row at the LP
        # maximizer either closes the gap or excludes its neighborhood.
        w = design_grid(p, sol, b, k)/WEIGHT
        current = evaluate(w, .5*lo)
    return dict(mode="joint", rate=lo, upper=hi, w=best[0], decision=best[1], proof=proof,
                trace=hist, relative=(hi-lo)/lo, it=len(hist), moves=log, calls=calls,
                init_s=first["seconds"], init_lp=first["it"],
                reason="gap" if hi <= lo*(1+tol) else "cap", seconds=perf_counter()-begin)
