"""Independent checks. None of these solvers is used to choose the probes."""

import cvxpy as cp
import numpy as np
from scipy.optimize import lsq_linear


def program(objective, restrictions):
    task = cp.Problem(objective, restrictions)
    value = task.solve(
        solver="CLARABEL",
        tol_gap_abs=1e-9,
        tol_gap_rel=1e-9,
        tol_feas=1e-9,
        max_iter=300,
    )
    if task.status not in ("optimal", "optimal_inaccurate"):
        raise ArithmeticError(f"Reference solve failed: {task.status}")
    return dict(value=float(value), status=task.status)


def nuclear(widths, n):
    """Maximize the separating gap over centered contractions in trace norm."""
    b = np.asarray(widths)
    k, m = len(b), len(b) + n
    z = cp.Variable((m, k))
    obj = cp.sum(z[:k]) - b @ cp.abs(cp.diag(z[:k]))
    return program(cp.Maximize(obj), [cp.sum(z, axis=0) == 0, cp.normNuc(z) <= 1])


def refit(widths, n, probe):
    """Raw two-tree fit, with common offsets and separate local coefficients.

    Restrict h to [1,4], an interval which attains the minimum even in the
    unbounded model. The vector of each tree's slopes is shared over trials.
    """
    b, u = np.asarray(widths), np.asarray(probe)
    k, t = u.shape
    unit = np.eye(k + n)
    signals = [np.outer(unit[:, i], u[i]) for i in range(k)]
    line = np.outer(unit[:, :k].sum(axis=1), u.sum(axis=0))
    cols = [line] + [np.outer(np.ones(k + n), z) for z in np.eye(t)]
    bounds = [4] + [np.inf] * t
    for sign in [-1, 1]:
        for i in np.flatnonzero(b):
            cols.append(sign * signals[i])
            bounds.append(b[i] / 2)
    a = np.column_stack([s.ravel() for s in cols])
    lower = -np.asarray(bounds)
    lower[0] = 1.0
    fit = lsq_linear(
        a,
        np.zeros(a.shape[0]),
        bounds=(lower, bounds),
        method="bvls",
        tol=1e-13,
        max_iter=1000,
    )
    if not fit.success:
        raise ArithmeticError(fit.message)
    return dict(
        value=float(np.linalg.norm(a @ fit.x)),
        h=float(fit.x[0]),
        stationarity=float(fit.optimality),
    )
