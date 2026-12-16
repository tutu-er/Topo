"""One LP per iteration. No inner optimization, guessed menu or Hessian."""
from time import perf_counter

import numpy as np
from scipy.optimize import linprog
from scipy.special import ndtr, ndtri, log_ndtr, ndtri_exp

from joint.balance import SCALE as E
from joint.proof import Q, exact_values
from multi.algebra import require
from multi.solve import WEIGHT
from .bounds import verify, witness


def candidate(task, raw, a, eps, tied, rows):
    """Share the actual distance, normalize excessive tail sums, reprice K."""
    p, R = task.panel, task.resources
    w = np.maximum(0., raw)
    w /= w.sum()
    # Absorb solver tolerances and grid residue with idle actions.
    limits = -R[:, 0]
    usage = (R+limits[:, None]) @ w
    w /= max(1., max(usage/limits))*(1+1.e-13)
    n = np.floor(WEIGHT*w).astype(np.int64)
    n[0] = WEIGHT-sum(n[1:])
    require(min(n) >= 0 and max(R@n) <= 0, "Rounding failure")
    f = p.project(n/WEIGHT)[0]
    if min(f) <= 0.:
        return np.inf, None
    d = np.sqrt(E*raw.sum()*f)
    shared = a*np.tile(d/a.reshape(2, -1).sum(0), 2)
    ratio = np.maximum(1., rows@ndtr(-shared)/eps)
    # Use log tails so large but finite distances cannot round to infinity.
    safe = -ndtri_exp(log_ndtr(-shared)-np.log(ratio[p.graph.arcs()[0]]))
    mat = safe.reshape(2, -1)
    mat[:, tied] = mat[:, tied].max(axis=0)
    margins = np.ceil(safe*(1+1.e-9)*Q).astype(np.int64)
    need = max((margins.reshape(2, -1).sum(0)/Q)**2/f)/E
    return float(need), dict(counts=n.tolist(), margins=margins.tolist())


def solve(task, eps=.05, midpoint=False, tol=1e-6, limit=70):
    """Adapt simultaneous distance and Gaussian tail tangents to the LP plan."""
    start = perf_counter()
    p, R = task.panel, task.resources
    g, m, n = p.graph, p.m, p.graph.p
    i, _, copies = g.arcs()
    require(0 < eps < .5 and tol > 0 and limit > 0, "Invalid tolerances")
    # Variables y = E*x/z, directed margins a, probability shares p/eps.
    u = -ndtri(eps)
    z = (2*u)**2
    scale = np.maximum(1., np.max(abs(R), axis=1))
    rows = np.zeros((g.n, 2*n))
    rows[i, np.arange(2*n)] = copies
    pair = np.tile(np.eye(n), 2)
    tied = (g.left == g.right) | midpoint
    eq = np.zeros((sum(tied), m+4*n))
    eq[:, m:m+2*n] = np.column_stack((np.eye(n), -np.eye(n)))[tied]
    A = [np.column_stack((R/scale[:, None], np.zeros((len(R), 4*n)))),
         np.column_stack((np.zeros((g.n, m+2*n)), rows))]
    B = [np.zeros(len(R)), np.ones(g.n)]
    blocks, trace, retries = [], [], []

    def tail(q):
        blocks.append((sum(map(len, B)), q, None))
        slope = np.exp(-q*q/2)/(eps*np.sqrt(2*np.pi))
        A.append(np.column_stack((np.zeros((2*n, m)), -np.diag(slope), -np.eye(2*n))))
        B.append(-ndtr(-q)/eps-slope*q)

    for point in np.r_[u, np.arange(2., 6.01, .5)]:
        tail(np.full(2*n, point))
    require(min(exact_values(p, [1]*m)) > 0, "An indistinguishable pair needs a different menu")
    _, cuts, shifts = p.project(np.ones(m)/m)
    a = np.full(2*n, -ndtri(eps/(g.H-1)))
    best, plan, status = np.inf, None, "round limit"
    for it in range(1, limit+1):
        t = pair@a
        blocks.append((sum(map(len, B)), t, shifts))
        A.append(np.column_stack((-cuts, 2*t[:, None]*pair/z, np.zeros((n, 2*n)))))
        B.append(t*t/z)
        tail(a)
        args = (np.r_[np.ones(m), np.zeros(4*n)], np.vstack(A), np.concatenate(B),
                eq, np.zeros(sum(tied)), [(0., None)]*m+[(u, None)]*(2*n)+[(0., None)]*(2*n))
        options = dict(time_limit=30., primal_feasibility_tolerance=1.e-9,
                       dual_feasibility_tolerance=1.e-9)
        result = linprog(*args, method="highs-ds", options=options)
        if result.status == 4:  # numerical failure, not an infeasibility proof
            retries.append(dict(round=it, error=result.message))
            result = linprog(*args, method="highs-ipm", options=options)
        require(result.success, f"LP {it}: {result.message}")
        raw = z*result.x[:m]/E
        a = np.maximum(u, result.x[m:m+2*n])
        _, cuts, shifts = p.project(raw)
        value, feas = candidate(task, raw, a, eps, tied, rows)
        if value < best:
            best, plan = value, feas
        trace.append([float(raw.sum()), best if plan else None, result.nit])
        if plan and best <= (1+tol)*raw.sum():
            status = "nominal gap"
            break
    require(plan is not None, "No separable candidate before round limit")
    elapsed = perf_counter()-start
    proof = dict(plan=plan, weights=witness(result, scale, blocks, z, eps))
    bounds = verify(task, proof, eps, midpoint)
    return dict(proof=proof, bounds=bounds, reason=status, rounds=it, trace=trace, retries=retries,
                solver_s=elapsed, check_s=perf_counter()-start-elapsed)
