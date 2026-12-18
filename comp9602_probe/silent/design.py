"""Box uncertainty in local gains. Only NumPy is needed for the design."""

from dataclasses import dataclass

import numpy as np


@dataclass
class Mode:
    t: float
    value: float
    high: np.ndarray
    slope: float
    u: np.ndarray | None = None
    v: np.ndarray | None = None


@dataclass
class Design:
    probe: np.ndarray
    decoder: np.ndarray
    threshold: float
    lower: float
    upper: float
    fit: np.ndarray
    trace: list[dict]
    reason: str
    construction: str


def mode(b, n, t):
    """Compress identical references and split off contrasts on the top tie."""
    k = b.size
    high = b >= t
    q = int(high.sum())
    # Right subspace of vectors constant on high. The columns are orthonormal.
    basis = np.column_stack((high / np.sqrt(q), np.eye(k)[:, ~high]))
    c = basis.sum(axis=0) - np.minimum(t, b)[:, None] * basis
    avg = c.sum(axis=0) / (k + n)
    matrix = np.vstack((c - avg, -np.sqrt(n) * avg))
    left, s, right_t = np.linalg.svd(matrix, full_matrices=False)
    if q >= 2 and t >= s[0]:
        return Mode(t, t, high, 1 / q)
    u = basis @ right_t[0]
    v = left[:, 0]
    if u[high][0] < 0:
        u, v = -u, -v
    # Equal to the common high-set slope in exact arithmetic. Taking max
    # avoids accepting a spurious zero on one side of a near-multiple SVD.
    return Mode(t, s[0], high, np.max(-u * v[:-1]), u, v)


def planar(q, mean):
    """q planar unit vectors averaging to (mean,0), including odd q."""
    z = np.zeros((q, 2))
    if q % 2:
        z[-1, 0] = 1 if mean >= 0 else -1
    x = (q * mean - z[-1, 0]) / (q - q % 2)
    y = np.sqrt(max(0.0, 1 - x * x))
    z[: 2 * (q // 2)] = np.tile([[x, y], [x, -y]], (q // 2, 1))
    return z


def recover(lo, hi):
    """Build primal probes and their separating functional from two supports."""
    if lo is hi:
        return lo.u[:, None], lo.v[:, None], "single"
    if hi.u is not None:
        weight = hi.slope / (hi.slope - lo.slope)
        scale = np.sqrt([weight, 1 - weight])
        u = np.column_stack((lo.u, hi.u)) * scale
        v = np.column_stack((lo.v, hi.v)) * scale
        x, y = u.sum(axis=0)
        rotate = np.array([[x, -y], [y, x]]) / np.hypot(x, y)
        return u @ rotate, v @ rotate, "regular"
    # hi is a contrast. Use the larger tied set at lo, even across a breakpoint.
    high = lo.high
    q = int(high.sum())
    a, c = lo.u[high][0], lo.v[:-1][high].mean()
    root = 1 / np.sqrt(1 + q * a * c)
    u = root * np.outer(lo.u, [1.0, 0.0])
    v = root * np.outer(lo.v, [1.0, 0.0])
    z = planar(q, (a - c) / (a + c))
    radius = root * (a + c) / 2
    u[high] = radius * ([1.0, 0.0] + z)
    v[:-1][high] = radius * ([1.0, 0.0] - z)
    return u, v, "contrast"


def initial(b, n):
    """At a feasible common/contrast tie, both supports are explicit."""
    k = len(b)
    beta = np.sqrt(n / (k + n))
    t = k * beta / (1 + beta)
    if b.min() >= t:
        high = np.ones(k, dtype=bool)
        u = np.ones(k) / np.sqrt(k)
        v = np.r_[beta * u, -np.sqrt(k / (k + n))]
        return Mode(t, t, high, -beta / k, u, v), Mode(t, t, high, 1 / k)
    hi = mode(b, n, b.max())
    return (hi, hi) if hi.slope <= 0 else (mode(b, n, 0.0), hi)


def solve(widths, n=1, tol=1e-9):
    """Return a design for k local difference bounds and n reference meters.

    Bounds here are floating point diagnostics. proof.certify independently
    checks the final design and upper witness using rational arithmetic.
    """
    b = np.asarray(widths, float)
    if b.ndim != 1 or b.size < 2 or not np.all(np.isfinite(b) & (b >= 0)):
        raise ValueError("Need at least two finite nonnegative difference bounds")
    if not isinstance(n, (int, np.integer)) or isinstance(n, bool) or n < 1:
        raise ValueError("Need a positive integer number of references")
    if not np.isfinite(tol) or tol <= 0:
        raise ValueError("Need a finite positive search tolerance")

    lo, hi = initial(b, n)
    trace = []
    while True:
        u, v, kind = recover(lo, hi)
        best = min((lo, hi), key=lambda x: x.value)
        signal = u.sum(axis=0) @ v[:-1].sum(axis=0)
        gap = signal - b @ np.abs((u * v[:-1]).sum(axis=1))
        trace.append(
            dict(
                step=len(trace),
                left=lo.t,
                right=hi.t,
                construction=kind,
                lower=gap,
                upper=best.value,
                width=hi.t - lo.t,
            )
        )
        if lo is hi:
            reason = "endpoint or zero slope"
            break
        if hi.t - lo.t <= tol:
            reason = "closed form" if hi.t == lo.t else "level tolerance"
            break
        t = lo.t + (hi.t - lo.t) / 2
        if not lo.t < t < hi.t:
            reason = "floating-point resolution"
            break
        mid = mode(b, n, t)
        if mid.slope < 0:
            lo = mid
        elif mid.slope > 0:
            hi = mid
        else:
            lo = hi = mid
    decoder = np.vstack((v[:-1], np.tile(v[-1] / np.sqrt(n), (n, 1))))
    return Design(
        u,
        decoder,
        signal / 2,
        gap,
        best.value,
        np.minimum(b, best.t),
        trace,
        reason,
        kind,
    )
