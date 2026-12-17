"""Independent checks in the original coordinates, for small instances only."""

from itertools import combinations
from math import isfinite

import numpy as np
from scipy.optimize import linprog, lsq_linear


def groups(n):
    return ((np.arange((1 << n) - 1)[:, None] >> np.arange(n)) & 1).astype(float)


def raw(menu):
    """Component responses to a unit-cost pulse as functions of trunk and line."""
    s = groups(menu.n)
    u = menu.profiles()
    d = np.asarray(list(combinations(range(len(s)), 2)))
    # Columns shared across experiments, in units of one 4-milliohm line.
    return s, d, u.sum(axis=1), s @ u.T


def point_plan(menu, parameters):
    """Nominal maximin at the separately fitted old and new impedances."""
    s, pairs, a, B = raw(menu)
    theta = np.asarray(parameters)
    if theta.shape != (len(s), 2) or not np.isfinite(theta).all():
        raise ValueError("Require a historical fit for every map")
    z = theta[:, 0, None] * a + theta[:, 1, None] * B
    D = (z[pairs[:, 0]] - z[pairs[:, 1]]) ** 2
    k = menu.size
    r = linprog(
        np.r_[np.zeros(k), -1.0],
        np.column_stack((-D, np.ones(len(D)))),
        np.zeros(len(D)),
        [np.r_[np.ones(k), 0.0]],
        [1.0],
        method="highs-ds",
        options={
            "primal_feasibility_tolerance": 1e-9,
            "dual_feasibility_tolerance": 1e-9,
        },
    )
    if not r.success:
        raise ArithmeticError(r.message)
    from .design import simplex

    return simplex(r.x[:k]), float(-r.fun)


def all_pairs(menu, x, width=15.0, floor=1.0, ceiling=4.0):
    """Brute-force bounded least squares. Never eliminate the unknown trunk."""
    _, pairs, a, B = raw(menu)
    weight = np.sqrt(np.asarray(x, float))
    objectives = []
    for i, j in pairs:
        mat = np.column_stack([a, B[i], -B[j]]) * weight[:, None]
        low = np.array([-width, floor, floor], dtype=float)
        high = np.array([width, ceiling, ceiling])
        active = low < high
        q = low.copy()
        if np.any(active):
            r = lsq_linear(
                mat[:, active],
                -mat[:, ~active] @ q[~active],
                bounds=(low[active], high[active]),
                method="bvls",
                tol=1e-12,
            )
            if not r.success:
                raise ArithmeticError("Pair fit failure")
            q[active] = r.x
        objectives.append(float(np.sum((mat @ q) ** 2)))
    k = int(np.argmin(objectives))
    return dict(value=objectives[k], pair=pairs[k].tolist(), count=len(pairs))


def conic(menu, width=15.0):
    """Full pair/parameter minimax game via perspectives. No cut theorem.

    The adversary mixes pairs. Conditional on each pair, Jensen permits a
    single mean parameter. The designer can place the full budget on the
    best action against this mixture. Minimize its expected square.
    """
    import cvxpy as cp

    _, pairs, a, B = raw(menu)
    n, k = len(pairs), menu.size
    q = cp.Variable(n, nonneg=True)
    d = cp.Variable(n)
    r = cp.Variable(n)
    s = cp.Variable(n)
    t = cp.Variable()
    h = cp.Variable((n, k), nonneg=True)
    constraints = [
        cp.sum(q) == 1,
        d <= width * q,
        -d <= width * q,
        q <= r,
        r <= 4 * q,
        q <= s,
        s <= 4 * q,
        cp.sum(h, axis=0) <= t,
    ]
    for j in range(k):
        z = (
            a[j] * d
            + cp.multiply(B[pairs[:, 0], j], r)
            - cp.multiply(B[pairs[:, 1], j], s)
        )
        constraints.append(cp.SOC(q + h[:, j], cp.vstack((2 * z, q - h[:, j])), axis=0))
    problem = cp.Problem(cp.Minimize(t), constraints)
    value = problem.solve(
        solver="CLARABEL",
        max_iter=300,
        tol_gap_abs=1e-9,
        tol_feas=1e-9,
        tol_gap_rel=1e-9,
    )
    if problem.status != cp.OPTIMAL or not isfinite(value):
        raise ArithmeticError(problem.status)
    return dict(
        pairs=n,
        method="CLARABEL",
        value=float(value),
        status=problem.status,
        iterations=problem.solver_stats.num_iters,
    )
