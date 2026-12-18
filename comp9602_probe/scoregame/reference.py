"""Small-scale independent checks, kept separate from the spectral game.

The box SDP uses every pair of labels, with no oscillation lemma or
averaging. The single SDP uses the contrast lemma but has no input
benchmarks: their scaled dual problems are embedded in its constraints.
"""

from itertools import combinations
from time import perf_counter

import cvxpy as cp
import numpy as np
from scipy.linalg import helmert

from cutprobe.range_check import labels, raw_score

from .proof import require


def run(problem):
    start = perf_counter()
    val = problem.solve(
        solver="CLARABEL",
        tol_gap_abs=1e-8,
        tol_gap_rel=1e-8,
        tol_feas=1e-8,
        max_iter=500,
    )
    cost = perf_counter() - start
    require(problem.status == "optimal" and np.isfinite(val), "Reference solve failed")
    return dict(
        value=float(val),
        steps=problem.solver_stats.num_iters,
        status=problem.status,
        seconds=cost,
    )


def subset_sums(d, k):
    return cp.hstack([cp.sum(d[list(s)]) for s in combinations(range(d.size), k)])


def boxes(c):
    """Separate the two boxes in every pair by one linear functional."""
    m = len(c)
    h = helmert(m).T
    g = cp.Variable((m - 1, m - 1), symmetric=True)
    d = cp.multiply(c, cp.diag(h @ g @ h.T))
    s, t = np.asarray(list(combinations(labels(m).astype(float), 2))).transpose(1, 0, 2)
    a = cp.Variable((len(s), m - 1))
    z = a @ h.T
    worst = cp.multiply(1.5 * (s - t), z) - cp.multiply(0.5 * (s + t), cp.abs(z))
    cons = [cp.sum(worst, axis=1) >= 1]
    for i in range(len(s)):
        v = a[i : i + 1]
        cons.append(cp.bmat([[g, v.T], [v, np.ones((1, 1))]]) >> 0)

    def check(obj):
        result = run(cp.Problem(cp.Minimize(obj), cons))
        u = np.linalg.cholesky(g.value).T @ h.T
        result["separation"] = float(min(raw_score(u, 1.0)))
        require(result["separation"] > 1 - 3e-6, "Box reference not feasible")
        return result

    # Explicit coalitions test top-k ordering independently of price_step.
    objs = [cp.max(subset_sums(d, k)) for k in range(1, m + 1)]
    records = {f"k{k}": check(obj) for k, obj in enumerate(objs, 1)}
    ratios = [obj / records[f"k{k}"]["value"] for k, obj in enumerate(objs, 1)]
    for name, terms in [("joint", ratios), ("ends", [ratios[0], ratios[-1]])]:
        records[name] = check(cp.max(cp.hstack(terms)))
    return records


def single(c):
    """One finite SDP in the primal design and scaled benchmark witnesses."""
    m = len(c)
    h = helmert(m).T
    edges = [h[i] - h[j] for i, j in combinations(range(m), 2)]
    g = cp.Variable((m - 1, m - 1), symmetric=True)
    d = cp.multiply(c, cp.diag(h @ g @ h.T))
    rho = cp.Variable(nonneg=True)
    cons = [g >> np.outer(b, b) for b in edges]
    for k in range(1, m + 1):
        p = cp.Variable(m, nonneg=True)
        mats = [cp.Variable(g.shape, PSD=True) for _ in edges]
        paid = sum(b @ a @ b for b, a in zip(edges, mats, strict=True))
        costs = h.T @ cp.diag(cp.multiply(c, p)) @ h
        cons.extend([p <= rho, cp.sum(p) == k * rho, sum(mats) == costs])
        # Threshold epigraph of the top-k sum, polynomial in m.
        t = cp.Variable()
        cons.append(k * t + cp.sum(cp.pos(d - t)) <= paid)
    result = run(cp.Problem(cp.Minimize(rho), cons))
    u = np.linalg.cholesky(g.value).T @ h.T
    result["separation"] = float(min(raw_score(u, 1.0)))
    require(result["separation"] > 1 - 3e-6, "Single SDP reference not feasible")
    return result
