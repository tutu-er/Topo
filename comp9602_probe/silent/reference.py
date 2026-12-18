"""Independent checks. None of these solvers is used to choose the probes."""

import cvxpy as cp
import numpy as np
from scipy.optimize import lsq_linear


def program(objective, restrictions, tol=1e-8):
    task = cp.Problem(objective, restrictions)
    value = task.solve(
        solver="CLARABEL",
        tol_gap_abs=tol,
        tol_gap_rel=tol,
        tol_feas=tol,
        max_iter=300,
    )
    if task.status not in ("optimal", "optimal_inaccurate"):
        raise ArithmeticError(f"Reference solve failed: {task.status}")
    return dict(value=float(value), status=task.status)


def nuclear(widths, n, tol=1e-8):
    """Solve the target-energy primal, returning the equivalent unit gap."""
    b = np.asarray(widths)
    k, m = len(b), len(b) + n
    z = cp.Variable((m, k))
    obj = cp.sum(z[:k]) - b @ cp.abs(cp.diag(z[:k]))
    sol = program(cp.Minimize(cp.normNuc(z)), [cp.sum(z, axis=0) == 0, obj >= 4], tol)
    return dict(value=4 / sol["value"], energy=sol["value"] ** 2, status=sol["status"])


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


def historical(case, calibration=None, probe=None, tol=1e-8):
    """Solve over both full QR history cones, with independent tree fits.

    With no probe, minimize the spectral norm. With a probe, directly
    compute its least favorable response gap in Frobenius norm.
    """
    k = len(case["inside"])
    m = len(case["meters"])
    unit = case["unit_coeff"]
    project = np.eye(m) - np.ones((m, m)) / m
    restrictions, responses = [], []
    for raw in case["trees"]:
        # Parameters are in increments of the minimum line resistance.
        z = np.array(
            [[int(j in group) for group in raw["family"]] for j in case["meters"]]
        )
        x = cp.Variable(len(raw["lo"]))
        r = x[: z.shape[1]]
        responses.append(z @ cp.diag(r) @ z[:k].T)
        radius = np.sqrt(2 * (case["cap"] - raw["penalty"]) - raw["constant"])
        restrictions += [
            x >= np.array(raw["lo"]) / unit,
            x <= np.array(raw["hi"]) / unit,
            cp.norm(unit * np.array(raw["A"]) @ x - raw["c"]) <= radius,
        ]
        if calibration is not None:
            base = case["trees"][0]
            center = np.array(base["fit"]) / unit
            for j, bound in enumerate(calibration):
                p, q = raw["local"][j]
                i, h = base["local"][j]
                restrictions.append(
                    cp.abs(x[p] + x[q] - (center[i] + center[h])) <= bound / 2
                )
    delta = project @ (responses[1] - responses[0])
    cost = cp.norm(delta, 2) if probe is None else cp.norm(delta @ probe, "fro")
    return program(cp.Minimize(cost), restrictions, tol)


def nominal_gap(b, n):
    """Distance for the equal, same-sign nominal design, via a direct refit."""
    k = len(b)
    u = np.ones((k, 1)) / np.sqrt(k)
    return refit(b, n, u)["value"]
