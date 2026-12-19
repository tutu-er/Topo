"""General fallback for robust.design. Requires CVXPY and Clarabel.

The leading block of the dual multiplier is a readout Gram matrix. Only its
diagonal and row sums are needed. No randomization or rank truncation is used.
"""

import numpy as np

from robust import _finish, _transverse, risk


def _mixture(raw, v):
    """Repair round-off in a permutation mixture by shrinking toward its mean."""
    delta = raw - raw.mean()
    x = np.cumsum(np.sort(delta)[::-1])[:-1]
    y = np.cumsum(np.sort(v)[::-1] - v.mean())[:-1]
    alpha = np.divide(y, x, out=np.ones_like(x), where=x > 0)
    return v.mean() + min(1.0, alpha.min()) * delta


def solve(v, kappa, g, robust, tol=1e-9, extra=None, count=0):
    """Spectral dual SDP for known caps or an arbitrary permuted list."""
    try:
        import cvxpy as cp
    except ModuleNotFoundError as exc:
        raise ModuleNotFoundError(
            "This input needs the general SDP. Install cvxpy and clarabel."
        ) from exc

    k = len(v)
    level = cp.Variable(nonneg=True)
    shift = cp.Variable(k)
    constraints = []
    if extra is not None:
        d = cp.Variable(k)
        constraints = [d >= 0, d <= level, cp.sum(d) == level * count]
        caps = level * v + cp.multiply(extra, d)
    elif robust and len(np.unique(v)) == 2:
        # Scaled marginal probability of receiving a high-variance label.
        d = cp.Variable(k)
        constraints = [d >= 0, d <= level, cp.sum(d) == level * np.sum(v == v.max())]
        caps = level * v.min() + np.ptp(v) * d
    elif robust:
        D = cp.Variable((k, k), nonneg=True)
        constraints = [cp.sum(D, axis=0) == level, cp.sum(D, axis=1) == level]
        caps = D @ v
    else:
        caps = level * v
    M = np.ones((k, k)) - cp.diag(shift)
    block = cp.bmat([[cp.diag(caps) + g * level * np.ones((k, k)), M], [M, np.diag(kappa)]]) >> 0
    model = cp.Problem(cp.Minimize(level), [block, *constraints])
    model.solve(solver="CLARABEL", tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    if model.status not in ("optimal", "optimal_inaccurate"):
        raise ArithmeticError(f"Check the spectral SDP: {model.status}")
    if extra is not None:
        theta = np.clip(d.value / level.value, 0, 1)
        mix = v + extra * theta * min(1.0, count / max(theta.sum(), 1e-30))
    else:
        mix = _mixture(caps.value / level.value, v) if robust else v
    L = np.linalg.cholesky(np.diag(mix) + g)
    norm = np.linalg.norm(np.linalg.solve(L, M.value) / np.sqrt(kappa), 2)
    return block.dual_value[:k, :k], 1 / norm**2, model.status, model.solver_stats.num_iters


def recover(v, kappa, g, robust, tol=1e-9, *, case=None, details=None):
    """Called only after the direct test fails. Check actual risk against the dual."""
    extra, count = (case.extra, case.count) if case is not None else (None, 0)
    R, lower, status, steps = solve(v, kappa, g, robust, tol, extra, count)
    if details is not None:
        details.update(sdp_status=status, sdp_iterations=steps)
    x = R.sum(axis=1) / R.sum()
    z = R.diagonal() / R.sum()
    b = np.sqrt(np.maximum(0, z - x * x))
    # Exact zero rows can appear as small positive values in an interior-point solve.
    small = z < 10 * tol * z.max()
    x[small] = b[small] = 0
    if not robust or 2 * b.max() >= b.sum():
        y = -b.copy()
        y[b.argmax()] *= -1
    else:
        y = _transverse(b)
    plan = _finish(np.column_stack((x, y)), kappa, "SDP", lower)
    mode = "robust" if robust else "known"

    def value(q):
        return case.risk(q.W) if case is not None else risk(q.W, np.sqrt(v), 1 / g, mode)

    # Rounding a tiny, nonzero row to a collinear one can destroy a useful input.
    # Also check the actual one-trial design suggested by the large projections.
    read = 2 * x * x > z
    if read.any() and not read.all():
        weights = read.astype(float) if robust else read / v
        if extra is not None:
            weights = case.reader_weights(read)
        one = _finish(weights[:, None], kappa, "SDP", lower)
        if value(one) <= (1 + tol) * value(plan):
            plan = one
    gap = value(plan) / lower - 1
    if not np.isfinite(gap) or abs(gap) > 5e-6:
        raise ArithmeticError(f"Inspect reconstruction: status={status}, gap={gap:.3g}")
    return plan
