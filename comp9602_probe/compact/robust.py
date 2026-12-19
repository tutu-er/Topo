"""Shared-line probing. Run 'python robust.py' with NumPy only.

sd lists standard-deviation caps relative to a reference meter. n counts references.
solve uses their unordered profile. weights uses their actual order after probing.
"""

import numpy as np


def _variances(sd, n):
    s = np.asarray(sd, dtype=float)
    if s.ndim != 1 or s.size < 2 or not np.all(np.isfinite(s) & (s > 0)):
        raise ValueError("Supply at least two positive, finite standard deviations.")
    if not isinstance(n, (int, np.integer)) or n < 1:
        raise ValueError("n must count at least one reference meter.")
    return s**2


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
    print("homes  rule       share    variance   energy   updates")
    for homes, sd in [(6, [1, 3]), (10, [1, 1, 3, 3])]:
        for rule in ("fixed", "meter", "pair"):
            x, bounds = solve(sd, rule)
            variance = bounds[-1, 1]
            # At unit reference noise, target standard error 1/4 needs 16 V.
            print(
                f"{homes:5}  {rule:6}  {x:9.6f}  {variance:10.6f}  "
                f"{16 * variance:7.3f}  {len(bounds) - 1:8}"
            )
