"""Shared-line design. NumPy for all examples, optional conic.py for general data.

Rows are laterals and columns are trials. Public inputs sd are standard deviations.
Internal v are variances, kappa are positive effort prices, g is reference variance.
"""

from typing import NamedTuple

import numpy as np


class Plan(NamedTuple):
    U: np.ndarray
    W: np.ndarray
    method: str
    lower: float  # lower bound on unit-budget variance for the chosen objective


def risk(W, sd, n=1, mode="robust"):
    """Evaluate the same readout for fixed, uniform-mean or adversarial labels."""
    v = np.asarray(sd, float) ** 2
    r = np.sum(W**2, axis=1)
    if mode == "robust":
        v, r = np.sort(v), np.sort(r)
    elif mode == "mean":
        v = np.full_like(v, v.mean())
    elif mode != "known":
        raise ValueError("mode must be known, mean or robust")
    return float(v @ r + np.sum(W.sum(axis=0) ** 2) / n)


def _finish(W, kappa, method, lower):
    """Best probes for any nonzero readout direction. Normalize both matrices."""
    W = W[:, np.any(W != 0, axis=0)]
    s = W.sum(axis=0)
    r = np.sum(W**2, axis=1)
    t = np.divide(W @ s, r, out=np.zeros_like(r), where=r > 0)
    U = (s - t[:, None] * W) / kappa[:, None]
    scale = np.sqrt(np.sum(kappa[:, None] * U**2))
    if not np.isfinite(scale) or scale == 0:
        raise ArithmeticError("No shared signal in the recovered direction")
    return Plan(U / scale, W / scale, method, float(lower))


def _chain(lengths, target=0.0):
    """Planar vectors of given lengths with sum (target,0), or None if impossible."""
    r = abs(target)
    hi = np.cumsum(lengths)
    lo = np.maximum(2 * np.maximum.accumulate(lengths) - hi, 0)
    tol = 2e-12 * hi[-1]
    if r < lo[-1] - tol or r > hi[-1] + tol:
        return None
    # Work backwards along the chain, intersecting two intervals at each step.
    z = np.empty(len(lengths), complex)
    end = complex(target)
    for i in range(len(z) - 1, 0, -1):
        r, a = abs(end), lengths[i]
        prev = (max(lo[i - 1], abs(r - a)) + min(hi[i - 1], r + a)) / 2
        if r == 0:
            start = complex(prev)
        else:
            x = (r * r + prev * prev - a * a) / (2 * r)
            start = end / r * complex(x, np.sqrt(max(0, prev * prev - x * x)))
        z[i], end = end - start, start
    z[0] = end
    return np.column_stack((z.real, z.imag))


def _transverse(b):
    """Prefer signed pairs when possible, otherwise close a planar polygon."""
    order = np.argsort(b)
    line = b.copy()
    line[order[::2]] *= -1
    if abs(line.sum()) <= 1e-13 * b.sum():
        return line[:, None]
    if abs(2 * b.max() - b.sum()) <= 1e-12 * b.sum():
        line = -b
        line[b.argmax()] *= -1
        return line[:, None]
    return _chain(b)


def _two(v, kappa, g, robust):
    """Two laterals. Minimize on each side of the equal-power breakpoint."""
    ka, kb = kappa
    split = ka / (ka + kb)
    low, high = sorted(v)
    pieces = [(0, split, low, high), (split, 1, high, low)] if robust else [(0, 1, *v)]
    best = np.inf
    for left, right, a, b in pieces:
        A, B = kb * (a + g), ka * (b + g)
        G = g * np.sqrt(ka * kb)
        eta = np.sqrt(ka * kb * (a * b + g * (a + b)))
        denom = (np.sqrt(A) - np.sqrt(B)) ** 2 + 2 * G**2 / (np.sqrt(A * B) + eta)
        z = np.clip((B * (B - A) + G * G) / ((B + eta) * denom), left, right)
        H = A * z + B * (1 - z)
        val = (H + np.sqrt((A * z - B * (1 - z)) ** 2 + 4 * eta**2 * z * (1 - z))) / 2
        if val < best:
            best = val
            cos = -G * np.sqrt(z * (1 - z)) / val
            W = np.array([[1, 0], [cos, np.sqrt(1 - cos * cos)]])
            W *= np.sqrt([kb * z, ka * (1 - z)])[:, None]
    return _finish(W, kappa, "two", best)


def sorted_bound(v, kappa, g):
    """Known variance vector. Return the scalar variance floor and a witness if tight."""
    p = 1 / kappa
    # Keep numerical ties (e.g. sqrt(2)**2 and 2) together. Round their
    # variance/price ratios DOWN for the bound, leaving the actual risks intact.
    ratios = v / kappa
    order = np.argsort(ratios)
    ranks = np.cumsum(np.r_[0, np.diff(ratios[order]) > 1e-13 * ratios[order][:-1]])
    group = np.empty_like(order)
    group[order] = ranks
    rho = ratios[order[np.r_[True, np.diff(ranks) > 0]]]
    mass = np.bincount(group, weights=p)
    d1 = np.cumsum(mass)
    D1 = np.cumsum(mass / rho)
    P = d1[-1]
    j = np.argmax(P - d1 <= rho * D1 * (1 + g * D1))  # first nonpositive left derivative
    d0, D0 = (d1[j - 1], D1[j - 1]) if j else (0.0, 0.0)
    h = D0 + (P - d0) / rho[j]
    u = np.clip(rho[j] * (h / (1 + np.sqrt(1 + g * h)) - D0), 0, mass[j])
    D = D0 + u / rho[j]
    floor = (g + 1 / D) / (P - d0 - u)
    pi = np.zeros((len(v), 2))
    pi[group < j, 0] = 1
    tie = group == j
    if u >= mass[j] * (1 - 1e-13):
        pi[tie, 0] = 1
    elif np.ptp(p[tie]) == 0 and abs(u / p[tie][0] - round(u / p[tie][0])) < 1e-12:
        pi[np.flatnonzero(tie)[: round(u / p[tie][0])], 0] = 1
    elif u > 1e-13 * mass[j]:
        chain = _chain(p[tie], 2 * u - mass[j])
        if chain is None:
            return floor, None
        pi[tie] = ([1.0, 0.0] + chain / p[tie, None]) / 2
    return floor, _finish(pi / (rho[group] * kappa)[:, None], kappa, "sorted", floor)


def _in_hull(mix, v):
    """Sorted partial sums characterize the convex hull of permutations."""
    diff = np.cumsum(np.sort(mix)[::-1] - np.sort(v)[::-1])
    return max(diff.max(), abs(diff[-1])) <= 1e-12 * v.sum()


def balance(v, kappa, g, steps=55):
    """Candidate with equal readout powers. Return direction cosines and bracket."""
    M, K, P = v.sum(), kappa.sum(), (1 / kappa).sum()
    t = np.sqrt(P / ((1 + np.sqrt(1 + g * P * K / M)) * K))
    if t * kappa.max() <= 1:
        return t * kappa, (t, t)
    lo, hi = 1 / kappa.max(), 1 / kappa.min()
    for _ in range(steps):
        t = (lo + hi) / 2
        a = np.minimum(t * kappa, 1)
        A = a.sum()
        if (a * a / kappa).sum() + t * A * (1 + g * A * A / M) < P:
            lo = t
        else:
            hi = t
    return np.minimum(kappa * ((lo + hi) / 2), 1), (lo, hi)


def _balanced(v, kappa, g):
    a, _ = balance(v, kappa, g)
    if not _in_hull(v.sum() * a / a.sum(), v):
        return None
    y = _transverse(np.sqrt(np.maximum(0, 1 - a * a)))
    if y is None:
        return None
    val = (g + v.sum() / a.sum() ** 2) / np.sum((1 - a * a) / kappa)
    return _finish(np.column_stack((a, y)), kappa, "balanced", val)


def design(sd, price=None, n=1, mode="robust"):
    """Unit budget. Choose 'known' for given labels or 'mean' for uniform permutations."""
    sd = np.asarray(sd, float)
    kappa = np.ones_like(sd) if price is None else np.asarray(price, float)
    if (
        sd.ndim != 1
        or sd.size < 2
        or sd.shape != kappa.shape
        or not np.all(np.isfinite(sd) & (sd > 0) & np.isfinite(kappa) & (kappa > 0))
        or not np.isfinite(n)
        or n < 1
        or n != int(n)
    ):
        raise ValueError("Use k>=2 positive finite sd and prices and n>=1 references")
    v, g = sd**2, 1 / n
    if mode == "mean":
        v[:] = v.mean()
    if mode not in ("known", "mean", "robust"):
        raise ValueError("mode must be known, mean or robust")
    robust = mode == "robust" and np.ptp(v) > 0
    if len(sd) == 2:
        return _two(v, kappa, g, robust)
    if robust or (mode == "mean" and np.ptp(kappa) == 0):
        plan = _balanced(v, kappa, g)
        if plan is None and robust:
            # A single adverse assignment sometimes supplies a matching bound.
            caps = np.empty_like(v)
            caps[np.argsort(kappa)] = np.sort(v)
            lower, fixed = sorted_bound(caps, kappa, g)
            if fixed is not None and risk(fixed.W, sd, n) <= lower * (1 + 1e-11):
                plan = fixed._replace(method="adverse")
    else:
        _, plan = sorted_bound(v, kappa, g)
    if plan is None:
        if robust and len(v) >= 8:
            # A sorted cone needs only O(k) constraints for a many-level list.
            from allocation import Experiment, optimize

            return optimize(Experiment(kappa, v, int(n)))[0]
        from conic import recover  # optional dependency, general instances only

        plan = recover(v, kappa, g, robust)
    return plan


def protect(sd, price, radius, n=1):
    """Minimize (1-radius)*mean + radius*worst, with both decisions fixed."""
    if not 0 <= radius <= 1:
        raise ValueError("radius must be in [0, 1]")
    if radius == 0:
        return design(sd, price, n, "mean")
    sd = np.asarray(sd, float)
    if np.any(sd <= 0):
        raise ValueError("Use positive standard deviations")
    v = sd**2
    return design(np.sqrt((1 - radius) * v.mean() + radius * v), price, n)


def early(sd, n=1, price=None):
    """Convenience interface for known labels."""
    U, W, _, _ = design(sd, price, n, "known")
    return U, W, risk(W, sd, n, "known")


if __name__ == "__main__":
    for sd, price in [([1, 3], [2, 1]), ([1, 1, 3, 3], [2, 2, 1, 1])]:
        print(f"sd={sd}, price={price}  (unit cost)")
        for rule in ("known", "mean", "robust"):
            U, W, method, lower = design(sd, price, mode=rule)
            print(f"{rule:7} {method:9} T={U.shape[1]}  V={lower:.8f}", end="")
            if rule != "known":
                print(f"  mean={risk(W, sd, mode='mean'):.8f}  worst={risk(W, sd):.8f}", end="")
            print()
