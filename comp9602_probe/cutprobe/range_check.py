"""Independent checks for the subset game.

The all-label SDP uses a separating vector for each pair of boxes. It
knows nothing about ranges, contacts, price tests or graph designs.
The rational certificate uses only the Loewner constraints, a grounded
linear system and a row-sum bound. It never takes a matrix square root.
"""

from fractions import Fraction as Q
from itertools import combinations
from time import perf_counter

import cvxpy as cp
import numpy as np
from scipy.linalg import helmert
from scipy.optimize import lsq_linear


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def labels(m):
    masks = np.arange(2**m - 1)[:, None]
    return (masks & (1 << np.arange(m))) != 0


def raw_score(u, width):
    """Refit every individual gain in both labels by bounded least squares.

    u represents a centered design. The background is identically absent
    by construction, including when u is a numerical factor of a centered X.
    """
    if width < 0 or not np.isfinite(width):
        raise ValueError("Finite nonnegative width required")
    m = u.shape[1]
    require(np.allclose(u.sum(1), 0, atol=1e-10), "Expected centered signals")
    scores = []
    for s, t in combinations(labels(m), 2):
        a = np.column_stack([u[:, s], -u[:, t]])
        if width:
            sol = lsq_linear(
                a,
                np.zeros(len(a)),
                bounds=(1.0, 1.0 + width),
                method="bvls",
                tol=1e-14,
                max_iter=1000,
            )
            # BVLS can stop on a small change before satisfying the KKT test.
            # Check the worst linearized improvement over the actual gain box.
            require(sol.success, "Box solver failed")
            x = np.clip(sol.x, 1.0, 1.0 + width)
            for _ in range(200):
                y = a @ x
                grad = 2 * (a.T @ y)
                corner = np.where(grad >= 0, 1.0, 1.0 + width)
                if 0 <= grad @ (x - corner) < 1e-11:
                    break
                # Coordinate minimization removes the last residual on nearly
                # degenerate faces. The linearized gap certifies all variables.
                for j, col in enumerate(a.T):
                    d = col @ col
                    if d:
                        x[j] = np.clip(x[j] - col @ (a @ x) / d, 1.0, 1.0 + width)
            else:
                raise ArithmeticError("Box first-order residual")
        else:
            y = a.sum(1)
        scores.append(y @ y)
    return np.asarray(scores)


def reference(c, width=None):
    """With width given solve the full box SDP, else solve the reduced SDP."""
    start = perf_counter()
    m = len(c)
    h = helmert(m).T
    z = cp.Variable((m - 1, m - 1), symmetric=True)
    x = h @ z @ h.T
    if width is None:
        p = [(h[i] - h[j]) for i, j in combinations(range(m), 2)]
        constraints = [z >> np.outer(b, b) for b in p]
    else:
        if width < 0 or not np.isfinite(width):
            raise ValueError("Finite nonnegative width required")
        pairs = list(combinations(labels(m).astype(float), 2))
        s, t = np.asarray(pairs).transpose(1, 0, 2)
        center = (s - t) * (1 + width / 2)
        radius = (s + t) * (width / 2)
        p = cp.Variable((len(pairs), m - 1))
        b = p @ h.T
        supports = cp.multiply(center, b) - cp.multiply(radius, cp.abs(b))
        constraints = [cp.sum(supports, axis=1) >= 1]
        for row in range(len(pairs)):
            a = p[row : row + 1]
            constraints.append(cp.bmat([[z, a.T], [a, np.ones((1, 1))]]) >> 0)
    problem = cp.Problem(cp.Minimize(c @ cp.diag(x)), constraints)
    value = problem.solve(
        solver="CLARABEL",
        tol_gap_abs=1e-8,
        tol_gap_rel=1e-8,
        tol_feas=1e-8,
        max_iter=500,
    )
    elapsed = perf_counter() - start
    require(problem.status == "optimal" and np.isfinite(value), "Reference failed")
    if width is None:
        margin = min(np.linalg.eigvalsh(z.value - np.outer(b, b))[0] for b in p)
    else:
        factor = np.linalg.cholesky(z.value).T @ h.T
        margin = raw_score(factor, width).min() - 1
    require(margin > -2e-6, "Reference residual")
    return dict(
        value=value,
        status=problem.status,
        steps=problem.solver_stats.num_iters,
        margin=margin,
        seconds=elapsed,
    )


def qlap(m, weights):
    out = np.full((m, m), Q(0), dtype=object)
    for (i, j), v in zip(combinations(range(m), 2), weights, strict=True):
        require(v >= 0, "Negative weight")
        out[i, j] = out[j, i] = -v
        out[i, i] += v
        out[j, j] += v
    return out


def resistances(x):
    """All effective resistances from exact elimination, fixing the last node."""
    m = len(x)
    mat = np.column_stack([x[:-1, :-1], np.eye(m - 1, dtype=int).astype(object)])
    for i in range(m - 1):
        require(mat[i, i] > 0, "Not connected")
        mat[i] = mat[i] / mat[i, i]
        for j in range(m - 1):
            if j != i:
                mat[j] -= mat[i] * mat[j, i]
    inv = np.full((m, m), Q(0), dtype=object)
    inv[:-1, :-1] = mat[:, m - 1 :]
    return [inv[i, i] + inv[j, j] - 2 * inv[i, j] for i, j in combinations(range(m), 2)]


def rationals(arr):
    return np.vectorize(lambda x: Q(float(x)), otypes=[object])(arr)


def certify(c, edges, weights, witness):
    """Prove cost bounds for the supplied floating values read as dyadics."""
    c, g, w, a = map(rationals, (c, edges, weights, witness))
    m = len(c)
    require(min(c) > 0 and a.shape == (m, m), "Bad prices or witness")
    x = qlap(m, g)
    cost = sum(c * x.diagonal())
    worst = max(resistances(x))
    upper = cost * worst
    # Scale the trial rank-one dual matrices so that their sum is <= C.
    error = a @ qlap(m, w) @ a.T - np.diag(c) + 1 / sum(1 / c)
    slack = max(abs(error).sum(1)) / min(c)
    val = sum(
        weight * (a[i, i] + a[j, j] - a[i, j] - a[j, i]) ** 2
        for (i, j), weight in zip(combinations(range(m), 2), w, strict=True)
    )
    lower = val / (1 + slack)
    require(0 < lower <= upper, "Invalid rational cost interval")
    return dict(
        lower=lower, upper=upper, gap=upper / lower - 1, slack=slack, scale=worst
    )
