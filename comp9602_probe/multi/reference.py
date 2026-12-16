"""Independent second-order cone formulation using path incidences.

Compute mean changes from an intervention matrix and an observation
map. Construct an explicit SOC for each candidate pair, rather than a
master with finitely many shifts. This is a numerical cross-check.
"""
from time import perf_counter
import warnings

import numpy as np
from scipy import sparse
import cvxpy as cp

from .algebra import require


def rebuild(game):
    d = max(max(s.bit_length() for s in game.groups),
            1+max(max((a.up, a.down, *a.read)) for a in game.actions))
    m, pairs = len(game.actions), len(game.pairs)
    supports = np.array([[(s >> i) & 1 for i in range(d)] for s in game.groups])
    injection = np.zeros((m, d))
    prices, channels = np.zeros(m), np.zeros(m)
    P, Q, R = np.zeros((pairs, m)), np.zeros((pairs, m)), np.zeros(m)
    for j, act in enumerate(game.actions):
        if act.up >= 0:
            injection[j, act.up] = 1
        if act.down >= 0:
            injection[j, act.down] = -1
        channels[j] = len(act.read)
    prices[:] = 36*(injection > 0).sum(axis=1) + 120*(injection < 0).sum(axis=1)
    flows = injection @ supports.T
    for size in (1, 2):
        idx = np.flatnonzero(channels == size)
        if not len(idx):
            continue
        meters = np.array([game.actions[i].read for i in idx])
        precision = 2*np.linalg.inv(np.eye(size)+np.ones((size, size)))
        readings = supports[:, meters]*flows[idx].T[:, :, None]
        z = readings[game.pairs[:, 0]] - readings[game.pairs[:, 1]]
        trunk = injection[idx].sum(1)[:, None]*np.ones((1, size))
        P[:, idx] = np.sum((z@precision)*z, axis=-1)
        Q[:, idx] = np.sum((z@precision)*trunk, axis=-1)
        R[idx] = np.sum((trunk@precision)*trunk, axis=-1)
    require(np.array_equal(prices, game.price) and np.array_equal(channels, game.meters),
            "Independent bid mismatch")
    require(max(np.max(abs(x*3-y)) for x, y in zip((P, Q, R), (game.A, game.B, game.C))) < 1e-10,
            "Path geometry mismatch")
    return P, Q, R, prices, channels


def reference(game, b, k):
    start = perf_counter()
    P, Q, R, price, reads = rebuild(game)
    w, t = cp.Variable(P.shape[1], nonneg=True), cp.Variable()
    C = cp.Variable(nonneg=True)
    y, z = sparse.csc_matrix(P)@w-t, sparse.csc_matrix(Q)@w
    constraints = [cp.sum(w) == 1, price@w <= b, reads@w <= k, C == R@w,
                   cp.SOC(y+C, cp.vstack([2*z, y-C]), axis=0)]
    problem = cp.Problem(cp.Maximize(t), constraints)
    with warnings.catch_warnings(record=True) as messages:
        value = problem.solve(solver="CLARABEL", max_threads=1, max_iter=300, time_limit=60.,
                              tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    require(problem.status in ("optimal", "optimal_inaccurate") and np.isfinite(value),
            f"Reference status {problem.status}")
    x = w.value
    a, b1, c = P@x, Q@x, R@x
    shortfall = max(0., value-min(a - b1*b1/c if c > 0 else a))
    infeas = max(abs(sum(x)-1), max(0., price@x-b), max(0., reads@x-k), max(0., -min(x)))
    return dict(seconds=perf_counter()-start, value=float(value), status=problem.status,
                iterations=problem.solver_stats.num_iters, shortfall=float(shortfall),
                infeasibility=float(infeas), warnings=[str(w.message) for w in messages])
