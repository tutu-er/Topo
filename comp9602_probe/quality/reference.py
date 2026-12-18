"""Small independent checks. None of these conic programs selects the reported probes."""

from itertools import combinations, combinations_with_replacement

import cvxpy as cp
import numpy as np
from scipy.linalg import null_space
from scipy.optimize import lsq_linear


def masks(g):
    # Only for validation. Never called by the two-class optimizer.
    if g.eta == 1:
        return np.ones((1, g.k))
    values = []
    for removed in combinations(range(g.k), g.bad):
        w = np.ones(g.k)
        w[list(removed)] = float(g.eta)
        values.append(w)
    return np.stack(values)


def pairs(w):
    """Precisions for two different, unannounced covariances at a common atom."""
    return np.unique(
        [2 / (1 / a + 1 / b) for a, b in combinations_with_replacement(w, 2)], axis=0
    )


def run(task, tol):
    value = task.solve(
        solver="CLARABEL", tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol, max_iter=300
    )
    if task.status not in ("optimal", "optimal_inaccurate") or not np.isfinite(value):
        raise ArithmeticError(f"Reference failed with {task.status}")
    return dict(
        value=float(value), status=task.status, iterations=task.solver_stats.num_iters
    )


def full_sdp(patterns, n, limit=4, tol=1e-8):
    """All entries of X are free. Give every mask separate box multipliers.

    The reference handles |d| <= limit. The linear term is
    (A1) .* (X1), not X A1. Eliminate the common bias by a QR-like
    orthonormal basis for the complement of the whitened constant.
    """
    k = patterns.shape[1]
    x = cp.Variable((k, k), symmetric=True)
    t = cp.Variable()
    constraints = [x >> 0, cp.trace(x) == 1]
    for w in patterns:
        sw = np.sqrt(np.r_[w, np.ones(n)])
        c = null_space(sw.reshape(1, -1)).T[:, :k] * sw[:k]
        a = c.T @ c
        b = cp.multiply(a.sum(axis=1), cp.sum(x, axis=1))
        base = cp.sum(x) * a.sum() - t
        if limit is not None:
            adj = cp.Variable(k)
            abs_adj = cp.Variable(k)
            constraints.extend([adj <= abs_adj, -adj <= abs_adj])
            b = b - adj
            base = base - 2 * limit * cp.sum(abs_adj)
        z = cp.reshape(b, (k, 1), order="C")
        block = cp.bmat(
            [[cp.multiply(a, x), z], [z.T, cp.reshape(base, (1, 1), order="C")]]
        )
        constraints.append(block >> 0)
    problem = cp.Problem(cp.Maximize(t), constraints)
    out = run(problem, tol)
    out.update(
        blocks=len(patterns),
        min_eigenvalue=float(np.linalg.eigvalsh(x.value)[0]),
        trace_error=float(abs(np.trace(x.value) - 1)),
    )
    if out["status"] != "optimal":
        cross = problem.solve(
            solver="SCS", eps_abs=1e-9, eps_rel=1e-9, max_iters=100000
        )
        if problem.status != "optimal" or not np.isfinite(cross):
            raise ArithmeticError(f"Second SDP solver returned {problem.status}")
        out["scs"] = dict(
            value=float(cross),
            status=problem.status,
            iterations=problem.solver_stats.num_iters,
        )
    return out


def refit(u, w, n, limit=4):
    """Fit h, free common shifts and the two trees' separate local gains."""
    k, t = u.shape
    m = k + n
    weight = np.sqrt(np.r_[w, np.ones(n)])[:, None]
    line = np.vstack([np.tile(u.sum(axis=0), (k, 1)), np.zeros((n, t))])
    blocks = [line] + [np.tile(row, (m, 1)) for row in np.eye(t)]
    ids = np.eye(m)
    for sign in [-1, 1]:
        blocks.extend(sign * np.outer(ids[i], u[i]) for i in range(k))
    mat = np.stack([(weight * B).ravel() for B in blocks], axis=1)
    bounds = np.r_[4.0, np.full(t, np.inf), np.full(2 * k, limit / 2)]
    lower = -bounds
    lower[0] = 1
    fit = lsq_linear(
        mat,
        np.zeros(len(mat)),
        bounds=(lower, bounds),
        method="bvls",
        max_iter=2000,
        tol=1e-13,
    )
    if not fit.success:
        raise ArithmeticError(fit.message)
    delta = mat @ fit.x
    return float(delta @ delta)


def worst(u, patterns, n, limit=4):
    return min(refit(u, w, n, limit) for w in patterns)


def history_refit(case, u, w, tol=1e-8):
    """Raw squared-voltage model and both full QR history domains.

    Optimize all R, X and one common offset per trial. Do not insert
    the reduced local box, the closest-pair parameters, or h = 1.
    """
    k, t = u.shape
    m = len(case["meters"])
    unit = case["unit_coeff"]
    responses = []
    cons = []
    for tree in case["trees"]:
        p = np.array([[int(j in s) for s in tree["family"]] for j in case["meters"]])
        x = cp.Variable(len(tree["lo"]))
        responses.append(p @ cp.diag(x[: p.shape[1]]) @ p[:k].T)
        radius = np.sqrt(2 * (case["cap"] - tree["penalty"]) - tree["constant"])
        cons.extend(
            [
                x >= np.array(tree["lo"]) / unit,
                x <= np.array(tree["hi"]) / unit,
                cp.norm(unit * np.asarray(tree["A"]) @ x - tree["c"]) <= radius,
            ]
        )
    change = (responses[1] - responses[0]) @ u + np.ones((m, 1)) @ cp.Variable((1, t))
    scale = np.sqrt(np.r_[w, np.ones(m - k)])[:, None]
    objective = cp.Minimize(cp.norm(cp.multiply(scale, change), "fro"))
    out = run(cp.Problem(objective, cons), tol)
    out["value"] = out["value"] ** 2
    return out
