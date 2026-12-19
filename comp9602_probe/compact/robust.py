"""Shared-line probing. Run 'python robust.py' with NumPy only.

sd lists standard-deviation caps relative to a reference meter. n counts references.
early uses the actual assignment before probing. solve sees just the unordered
list. For late labels, weights uses the actual assignment only after probing.
"""

import numpy as np


def _variances(sd, n):
    s = np.asarray(sd, dtype=float)
    if s.ndim != 1 or s.size < 2 or not np.all(np.isfinite(s) & (s > 0)):
        raise ValueError("Supply at least two positive, finite standard deviations.")
    if not isinstance(n, (int, np.integer)) or n < 1:
        raise ValueError("n must count at least one reference meter.")
    with np.errstate(over="ignore", under="ignore"):
        v = s**2
    if not np.all(np.isfinite(v) & (v > 0)):
        raise ValueError("Variance caps must be representable as positive floats.")
    return v


def _two(v, n):
    """Two laterals. Minimize the squared nuclear norm over one cross-weight."""
    order = np.argsort(v)
    a, b = v[order] + 1 / n
    if b - a >= 1 / (n**2 * a):  # the less precise row receives zero weight
        U = np.array([[0.0], [1.0]])
        return U[order], U[::-1][order], a
    c = np.sqrt(a * b - 1 / n**2)
    # Rationalize a-c and b-c to handle nearly equal inputs.
    p = (1 / n**2 - a * (b - a)) / (a + c)
    q = (1 / n**2 + b * (b - a)) / (b + c)
    Z = np.array([[0, q], [p, 0]]) / (p + q)
    L = np.linalg.cholesky([[a, 1 / n], [1 / n, b]]).T
    H, s, Kt = np.linalg.svd(L @ Z)
    U = Kt.T * np.sqrt(s / s.sum())
    W = np.linalg.solve(L, H) * np.sqrt(s * s.sum())
    return U[order], W[order], s.sum() ** 2


def _project(P, rows, mass):
    """Sum to (mass, 0) with each row p satisfying p[0] = ||p||^2."""
    # Keep a mathematical integer endpoint from generating a spurious trial.
    if abs(mass - round(mass)) <= 4 * np.spacing(mass):
        mass = round(mass)
    if mass == int(mass):
        P[rows[: int(mass)], 0] = 1
        return
    full = max(0, int(mass) - 1)
    P[rows[:full], 0] = 1
    r = (mass - full) / 2
    s = np.sqrt(r * (1 - r))
    P[rows[full : full + 2]] = [[r, -s], [r, s]]


def early(sd, n=1):
    """Return unit-energy probes U, coefficients W on differences, and variance.

    One or two trials suffice for two precision levels with sd >= 1. Additional
    levels are allowed when enough best meters attain the all-best lower bound.
    """
    v = _variances(sd, n)
    k, a = len(v), v.min()
    if k == 2:
        return _two(v, n)
    good, other = np.flatnonzero(v == a), np.flatnonzero(v != a)
    m = len(good)

    def root(h):
        return h / (1 + np.sqrt(1 + h / (n * a)))

    target = root(k)
    P = np.zeros((k, 2))
    if m == 1 and target < 1:
        raise ValueError("A unique best meter with target < 1 needs the full SDP.")
    _project(P, good, min(m, target))
    if m < target:
        if not np.all(v[other] == v[other[0]]):
            raise ValueError("More than two active precision levels need the full SDP.")
        ratio = v[other[0]] / a
        extra = ratio * max(0.0, root(m + (k - m) / ratio) - m)
        _project(P, other, extra)

    if not P[:, 1].any():
        P = P[:, :1]
    U = -P
    U[:, 0] += 1  # e - p_i is perpendicular to p_i within each row.
    U /= np.linalg.norm(U)
    W = P / v[:, None]
    W /= W.sum(axis=0) @ U.sum(axis=0)
    variance = np.sum(v[:, None] * W**2) + np.sum(W.sum(axis=0) ** 2) / n
    return U, W, variance


def _weights(x, v, n, rule):
    """Minimize the variance at a fixed common-mode energy share x."""
    k = len(v)
    if rule == "fixed":
        Z = np.ones((k, k))
    elif rule == "meter":
        r = 1 / (v + k * x / (n * (k - 1)))
        Z = np.outer(r, np.ones(k))
    elif rule == "pair":
        # rho is the correlation between two probe rows. Our iterates have rho >= 0.
        rho = (k * x - 1) / (k - 1)
        w = 1 / v
        u = w / (n + w.sum() - (1 - rho) * w)
        Z = w[:, None] * ((1 - rho * u)[:, None] + u[None, :])
    else:
        raise ValueError("rule must be 'fixed', 'meter' or 'pair'.")
    np.fill_diagonal(Z, 0.0)
    return Z / Z.sum()


def solve(sd, rule="pair", n=1, tol=1e-12):
    """Return the optimal share and [lower, upper] variance bounds per iterate.

    Bounds use unit probe energy and unit reference noise variance.
    Row zero of the trace is the initial split. Each later row is one update.
    """
    v = np.sort(_variances(sd, n))  # no meter identities at design time
    k = len(v)
    x, trace = 0.5, []
    if not 0 < tol < 1:
        raise ValueError("tol must lie between zero and one.")
    for _ in range(200):
        Z = _weights(x, v, n, rule)
        r = Z.sum(axis=1)
        centered = Z - r[:, None] / k
        # Subtracting the same reference couples the rows.
        p = np.sqrt((v @ (r**2) + 1 / n) / k)
        contrast = (
            v @ np.sum(centered**2, axis=1) + np.sum(centered.sum(axis=0) ** 2) / n
        )
        q = np.sqrt((k - 1) * contrast)

        upper = p**2 / x + q**2 / (1 - x)
        # The reference term 1/(k*n*x) gives curvature at least 2/(k*n).
        slope = (q / (1 - x)) ** 2 - (p / x) ** 2
        error = k * n * slope**2 / 4
        lower = max(1 / (k * n), upper - error)
        trace.append((lower, upper))
        if error <= tol * lower:
            return x, np.array(trace)
        x = p / (p + q)
    raise ArithmeticError("Relative variance gap did not close in 200 iterations.")


def probes(k, x, energy=1.0):
    """One column per trial. The sum of all squared entries is energy."""
    if k < 2 or not 0 < x < 1 or not 0 < energy < np.inf:
        raise ValueError("Need k >= 2, 0 < x < 1 and positive finite energy.")
    Q = np.ones((k, k)) / k
    return np.sqrt(energy * x) * Q + np.sqrt(energy * (1 - x) / (k - 1)) * (
        np.eye(k) - Q
    )


def weights(sd, x, rule="pair", n=1):
    """Cross-response weights Z. Row i listens, column j supplies the input."""
    v = _variances(sd, n)
    if not 1 / len(v) <= x < 1:
        raise ValueError("The closed form uses nonnegative correlation, 1/k <= x < 1.")
    return _weights(x, v, n, rule)


def estimate(Y, x, Z, energy=1.0):
    """Estimate h from the k trials in probes(). Reference rows come last."""
    k = len(Z)
    if np.shape(Z) != (k, k) or not 0 < x < 1 or not 0 < energy < np.inf:
        raise ValueError("Use square weights, 0 < x < 1 and positive finite energy.")
    Y = np.asarray(Y, dtype=float)
    if Y.ndim != 2 or Y.shape[0] <= k or Y.shape[1] != k:
        raise ValueError("Use one column per trial and include the reference rows.")
    diff = Y[:k] - Y[k:].mean(axis=0)
    mean = diff.mean(axis=1, keepdims=True)
    # Apply the inverse probe matrix along the mean and contrast directions.
    response = mean / np.sqrt(x) + (diff - mean) / np.sqrt((1 - x) / (k - 1))
    return float(np.sum(Z * response) / np.sqrt(energy))


if __name__ == "__main__":
    print("homes  information    variance     energy   trials   updates")
    for homes, sd in [(6, [1, 3]), (10, [1, 1, 3, 3])]:
        for name, rule in [("none", "fixed"), ("late", "pair")]:
            _, bounds = solve(sd, rule)
            variance = bounds[-1, 1]
            # At unit reference noise, target standard error 1/4 needs 16 V.
            print(
                f"{homes:5}  {name:11}  {variance:10.6f}  "
                f"{16 * variance:9.4f}  {len(sd):7}  {len(bounds) - 1:8}"
            )
        U, W, value = early(sd)
        print(
            f"{homes:5}  early        {value:10.6f}  {16 * value:9.4f}  {U.shape[1]:7}  direct"
        )
