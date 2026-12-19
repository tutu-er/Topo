"""Small, independent checks. Run 'python checks.py' in this folder."""

from itertools import permutations

import numpy as np
from numpy.testing import assert_allclose

from robust import estimate, probes, solve, weights


def raw_variance(U, sd, n):
    """Least squares on raw meter readings with k local slopes and k offsets."""
    k = len(sd)
    zeros = np.zeros((n, k))
    signal = np.vstack([np.ones((k, k)) @ U, zeros])
    local = [np.vstack([e[:, None] * U, zeros]) for e in np.eye(k)]
    offset = [np.tile(e, (k + n, 1)) for e in np.eye(k)]
    scale = np.r_[sd, np.ones(n)][:, None]
    B = np.stack([(m / scale).ravel() for m in [signal, *local, *offset]], axis=1)
    return np.linalg.inv(B.T @ B)[0, 0]


def check(profile, n=1):
    k = len(profile)
    v = np.mean(np.square(profile))
    exact = (np.sqrt(v) + np.sqrt(v + k / n)) ** 2 / k**2
    values = []
    for rule in ("fixed", "meter", "pair"):
        x, trace = solve(profile, rule, n)
        lo, hi = trace[-1]
        assert -1e-14 < hi / lo - 1 < 1.01e-12
        assert np.all(np.diff(trace[:, 1]) < 1e-13)
        U = probes(k, x)
        assert_allclose(np.sum(U**2), 1)
        assert x >= 0.5
        values.append(hi)
        for sd in set(permutations(profile)):
            assert x == solve(sd, rule, n)[0]
            Z = weights(sd, x, rule, n)
            assert_allclose(Z.sum(), 1)
            assert Z.min() >= 0
            assert_allclose(Z.diagonal(), 0, atol=1e-14)
            # Use raw coefficients on both the inside and reference rows.
            W = np.linalg.solve(U, Z.T).T
            noise = np.sum((np.array(sd)[:, None] * W) ** 2)
            noise += np.sum(W.sum(axis=0) ** 2) / n
            assert_allclose(noise, hi, rtol=2e-12)
            if rule == "pair":
                assert_allclose(raw_variance(U, sd, n), hi, rtol=2e-12)
            for h in (0, 1, 3.5):
                Y = np.tile(np.arange(k, dtype=float), (k + n, 1))
                Y[:k] += (h + np.diag(np.arange(1, k + 1))) @ probes(k, x, 7)
                assert_allclose(estimate(Y, x, Z, energy=7), h, atol=2e-14)

    fixed, meter, pair = values
    assert_allclose(fixed, exact, rtol=1e-12)
    if min(profile) == max(profile):
        assert_allclose(values, fixed, rtol=1e-12)
    else:
        assert meter < fixed
        if k == 2:
            assert_allclose(pair, meter, rtol=1e-12)
        else:
            assert pair < meter


if __name__ == "__main__":
    for k in (2, 4):
        for tau in (1, 1.5, 2, 3, 4):
            check([1, tau] * (k // 2))
    check([1, 1.7, 2.3], n=2)
    check([1, 1, 1, 3])
    check([1, 3, 3, 3])
    for sd in ([1, 3], [1, 1, 3, 3]):
        x, trace = solve(sd, tol=1e-4)
        assert len(trace) == 2  # the initial point and one update
        assert trace[-1, 1] / solve(sd)[1][-1, 1] <= 1 + 1e-4
        for x in (1 / len(sd), 0.5, 0.8):
            Z = weights(sd, x)
            U = probes(len(sd), x)
            W = np.linalg.solve(U, Z.T).T
            C = np.diag(np.square(sd)) + 1
            assert_allclose(np.sum(W * (C @ W)), raw_variance(U, sd, 1), rtol=2e-12)
    print("13 profiles passed, including all distinct meter permutations.")
