"""Checks of the two-cone value, the constructed probes and the original game."""

from fractions import Fraction as Q
from itertools import combinations

import cvxpy as cp
import numpy as np

from .overlap import TOL, overlap, point, price, value


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def cones(m, q):
    """Direct conic reference. Uses no scalar prices or construction."""
    n = m - 1
    x, y, c, z = cp.Variable(4, nonneg=True)
    a = float(q)
    problem = cp.Problem(
        cp.Maximize(z),
        [
            x + y / n + (n - 1 / n) * z <= 1,
            c <= z,
            cp.SOC(a + y, cp.hstack([2 * c, a - y])),
            cp.SOC(x + y - 2 * z, cp.hstack([2 * (z - c), x - y])),
        ]
        + ([c == 0] if not q else []),
    )
    opt = problem.solve(
        solver="CLARABEL",
        tol_gap_abs=1e-10,
        tol_gap_rel=1e-10,
        tol_feas=1e-10,
        max_iter=200,
    )
    require(problem.status == cp.OPTIMAL and np.isfinite(opt), problem.status)
    violation = max(float(np.max(r.violation())) for r in problem.constraints)
    require(violation < 1e-7, "Conic feasibility error")
    return dict(
        value=float(opt),
        iterations=problem.solver_stats.num_iters,
        status=problem.status,
        residual=violation,
    )


def certify(m, q, sol, tol=TOL):
    """Re-evaluate exact identities and enclosure independently of solver status."""
    n, q = m - 1, Q(q)
    lo_bound, h = sol.lower, sol.upper
    p = sol.point
    require(0 < lo_bound <= h <= Q(1, m) and m * (h - lo_bound) <= tol, "Scalar gap")
    require(float(lo_bound) - 1e-15 <= float(p.z) <= float(h) + 1e-15, "Primal value")
    if sol.t is not None:
        t = sol.t
        require(point(n, t) == p and overlap(n, t) <= q, "Wrong price or overlap")
        require(price(n, p.c**2 / p.y, t) == p.z, "Comparison certificate")
        require(p.z == lo_bound and p.x + p.y / n + (n - Q(1, n)) * p.z == 1, "Budget")
        require(0 <= p.c <= p.z <= min(p.x, p.y) and p.c**2 <= q * p.y, "Cross term")
        require((p.x - p.z) * (p.y - p.z) == (p.z - p.c) ** 2, "Unclosed second cone")
    elif q >= Q(1, m):
        require(lo_bound == h == p.x == p.y == p.c == p.z == Q(1, m), "Plateau")
    else:
        require(
            n * (1 - m * lo_bound) ** 2 >= 4 * lo_bound * lo_bound
            and n * (1 - m * h) ** 2 <= 4 * h * h,
            "Zero endpoint",
        )

    if sol.history:
        left, right = Q(0), Q(1)
        for t, lo, hi in sol.history:
            require(t == (left + right) / 2, "Non-bisection step")
            # Polynomial sign after clearing the scalar equation's denominator.
            diff = (1 + t) * (1 - n * t * t) ** 2 - q * n * t / value(n, t)
            if n * t * (1 + t) < 1 or (n * t * t < 1 and diff > 0):
                left = t
            else:
                right = t
            require(
                lo == value(n, right) and hi == min(Q(1, m), value(n, left)), "Trace"
            )
        require(h == hi and (sol.t is None or sol.t == right), "Wrong final bracket")
    else:
        require(q == 0 or q >= Q(1, m), "Missing iterations")


def centered(u):
    """Compute the Gram matrix after one common shift is profiled out."""
    h = u.sum(1)
    v = u if not np.any(h) else u - np.outer(h, h @ u) / (h @ h)
    return v.T @ v


def check_frame(u, p, q):
    """Validate a floating implementation against the exact target."""
    m = u.shape[1]
    require(not np.any(u[0, 1:]), "First support")
    require(not np.any(u[2:, 0]) and u[1, 0] ** 2 <= float(q) + 1e-14, "Shared support")
    require(np.sum(u * u) < 1 + 1e-13, "Trace")
    expected = float(p.z) * (m * np.eye(m) - 1) / (m - 1)
    err = np.max(np.abs(centered(u) - expected))
    require(err < 1e-11, "Simplex frame")
    return float(err)


def exact_game(u, floor=Q(1), ceiling=Q(4)):
    """Exact audit of small binary commands. No cut assumption for the pair loop.

    After projecting the common shift, the optimum over the two contrasts
    occurs with at least one at its floor (homogeneity). Check both faces.
    An empty label has zero signal, regardless of its dummy coefficient.
    """
    m = u.shape[1]
    if not 2 <= m <= 8 or floor < 0 or ceiling < floor:
        raise ValueError("Small instance and ordered nonnegative bounds required")
    w = np.array([[Q(float(x)) for x in row] for row in u], dtype=object)
    g = w.T @ w
    d = g.sum(axis=1)
    total = sum(d)
    h = g if not total else g - np.outer(d, d) / total
    masks = range(2**m - 1)
    s = np.array([[(j >> i) & 1 for i in range(m)] for j in masks], dtype=object)
    dots = (s @ h) @ s.T
    a = dots.diagonal()

    def face(i, j):
        b = dots[i, j]
        coef = min(ceiling, max(floor, floor * b / a[j])) if a[j] else floor
        return floor**2 * a[i] + coef**2 * a[j] - 2 * floor * coef * b

    obj, i, j = min(
        (min(face(i, j), face(j, i)), i, j) for i, j in combinations(masks, 2)
    )
    # Independent flat comparisons and sign conditions. The cut identity is
    # asserted by callers only for frames where its hypotheses hold.
    cut, mask = min((a[k], k) for k in range(1, 2**m - 1))
    b = (s[mask] @ d) / total if total else Q(0)
    if b > Q(1, 2):
        mask, b = ((1 << m) - 1) ^ mask, 1 - b
    return dict(
        phi=obj,
        pair=(i, j),
        count=len(a) * (len(a) - 1) // 2,
        cut=cut,
        mask=mask,
        shift=b,
        budget=g.trace(),
        min_edge=min(-h[i, j] for i, j in combinations(range(m), 2)),
    )
