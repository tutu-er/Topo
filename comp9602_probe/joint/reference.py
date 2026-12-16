"""Independent conic model with explicit margins and outer approximations to Q.

This routine uses neither supporting prices on designs nor balancing.
The solver values are numerical comparisons. The rigorous bounds are
reconstructed by proof.py with a different formulation.
"""
from time import perf_counter
import warnings

import cvxpy as cp
import numpy as np
from scipy.sparse import coo_matrix
from scipy.special import ndtr, ndtri

from multi.algebra import require
from multi.solve import design_grid, WEIGHT
from .balance import SCALE


def lifted(panel, b, k, eps=.05, rounds=6, step=.14):
    start = perf_counter()
    p = panel
    g = p.graph
    u = -ndtri(eps)
    # Use the unscaled variables x, where F(x) must dominate the
    # squared standardized margin sum divided by (2u)^2.
    x = cp.Variable(p.m, nonneg=True)
    h = cp.Variable(g.p, nonneg=True)
    z = cp.Variable(2*g.p)
    risk = cp.Variable(2*g.p, nonneg=True)
    t = cp.sum(x)
    a, y, c = p.A @ x, p.B @ x, p.C @ x
    thresholds = (z[:g.p]+z[g.p:])/(2*u)
    i, _, copies = g.arcs()
    incidence = coo_matrix((copies, (i, np.arange(len(i)))), shape=(g.n, 2*g.p)).tocsr()
    constraints = [
        (p.price-b)@x/36 <= 0, (p.meters-k)@x <= 0,
        cp.SOC(c+h, cp.vstack([2*y, c-h]), axis=0),
        cp.SOC(a-h+1, cp.vstack([2*thresholds, a-h-1]), axis=0),
        z >= u, incidence @ risk <= 1.]

    def tangent(grid):
        slope = np.exp(-grid**2/2)/(np.sqrt(2*np.pi)*eps)
        intercept = ndtr(-grid)/eps+slope*grid
        return risk >= intercept-cp.multiply(slope, z)

    # Every tangent underestimates Q on nonnegative arguments, so this
    # relaxation omits no feasible exposure. Solver tolerances still apply.
    grid = np.arange(u, 5.65, step)
    constraints.append(tangent(grid[:, None]))
    log, alerts = [], []
    for _ in range(rounds):
        job = cp.Problem(cp.Minimize(t), constraints)
        with warnings.catch_warnings(record=True) as caught:
            val = job.solve(solver="CLARABEL", max_threads=1, time_limit=45., max_iter=250,
                            canon_backend="SCIPY", tol_gap_abs=2e-8, tol_gap_rel=2e-8, tol_feas=2e-8)
        require(job.status in ("optimal", "optimal_inaccurate") and np.isfinite(val), "Lifted model")
        alerts.extend(str(rec.message) for rec in caught)
        z0 = np.maximum(z.value, u)
        # A feasible upper estimate is obtained by increasing all margins
        # together, then re-evaluating every true tail and distance.
        n = design_grid(p, x.value/val, b, k)
        f = p.project(n/WEIGHT)[0]
        require(min(f) > 0, "Blind lifted candidate")
        lhs = np.max(incidence@ndtr(-z0))
        lo, hi = 1., 1.5
        for _ in range(36):
            mid = (lo+hi)/2
            if np.max(incidence @ ndtr(-z0*mid)) <= eps:
                hi = mid
            else:
                lo = mid
        require(np.max(incidence@ndtr(-z0*hi)) <= eps, "Margin repair")
        need = max((hi*(z0[:g.p]+z0[g.p:]))**2/f)/SCALE
        estimate = val*(4*u*u)/SCALE
        log.append(dict(value=estimate, repaired=float(need), row_max=float(lhs),
                        status=job.status, steps=job.solver_stats.num_iters,
                        solver_s=job.solver_stats.solve_time))
        if abs(need/estimate-1) <= 2.e-6:
            break
        constraints.append(tangent(z0))
    return dict(steps=log, warnings=sorted(set(alerts)), seconds=perf_counter()-start,
                nominal=max(r["value"] for r in log), repaired=min(r["repaired"] for r in log))
