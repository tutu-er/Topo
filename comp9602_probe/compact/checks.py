"""Small, independent checks. Run 'python checks.py' in this folder."""

from itertools import permutations

import numpy as np
from numpy.testing import assert_allclose

from robust import early, estimate, probes, solve, weights


def raw_variance(U, sd, n):
    """Whiten raw readings, then remove the space of private gains and trial offsets."""
    k, trials = U.shape
    zeros = np.zeros((n, trials))
    signal = np.vstack([np.ones((k, k)) @ U, zeros])
    local = [np.vstack([e[:, None] * U, zeros]) for e in np.eye(k)]
    offset = [np.tile(e, (k + n, 1)) for e in np.eye(trials)]
    scale = np.r_[sd, np.ones(n)][:, None]
    B = np.stack([(m / scale).ravel() for m in [signal, *local, *offset]], axis=1)
    # A lateral that never moves has a zero column. Only h must be identifiable.
    fit = np.linalg.lstsq(B[:, 1:], B[:, 0], rcond=None)[0]
    residual = B[:, 0] - B[:, 1:] @ fit
    return 1 / (residual @ residual)


def check_early(sd, n=1):
    U, W, V = early(sd, n)
    assert U.shape == W.shape and U.shape[1] in (1, 2)
    assert_allclose(np.sum(U**2), 1, atol=1e-14)
    assert_allclose(np.sum(W * U, axis=1), 0, atol=2e-14)
    assert_allclose(W.sum(axis=0) @ U.sum(axis=0), 1, atol=1e-14)
    assert_allclose(V, raw_variance(U, sd, n), rtol=3e-12)
    noise = np.sum((np.asarray(sd)[:, None] * W) ** 2) + np.sum(W.sum(axis=0) ** 2) / n
    assert_allclose(V, noise, rtol=1e-13)
    for h in (0, 1, 3.5):
        Y = (h + np.diag(np.arange(1, len(sd) + 1))) @ U
        assert_allclose(np.sum(W * Y), h, atol=5e-14)
    return V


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
                # Knowing the labels early permits row scaling before the trials.
                c = Z.sum(axis=0)
                gain = np.sqrt(k) * np.linalg.norm(c)
                A = U * (k * c[:, None] / gain)
                new_Z = W @ A.T / gain
                assert_allclose(np.sum(A**2), 1, atol=1e-14)
                assert_allclose(np.diag(new_Z), 0, atol=1e-14)
                assert_allclose(new_Z.sum(), 1, atol=1e-14)
                if min(sd) < max(sd):
                    assert gain > 1
                if len(set(profile)) <= 2:
                    assert check_early(sd, n) <= hi / gain**2 + 1e-11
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
    assert_allclose(check_early([1, 3]), 2)
    assert_allclose(16 * check_early([1, 1, 3, 3]), 6 + 2 * np.sqrt(5))
    # Same early labels and one trial. Move the homes whose meters are unused.
    for d, cost in [(1, 32 / 3), (2, 12), (3, 16 * (1 + 9 / 19))]:
        U = np.r_[np.zeros(d), np.ones(4 - d)][:, None] / np.sqrt(4 - d)
        assert_allclose(16 * raw_variance(U, [1, 1, 3, 3], 1), cost, rtol=1e-13)
    r = (np.sqrt(5) - 1) / 2
    probes10 = np.array([[r, np.sqrt(r)], [r, -np.sqrt(r)], [1 + r, 0], [1 + r, 0]])
    U, W, _ = early([1, 1, 3, 3])
    assert_allclose(U * np.sqrt(5 + np.sqrt(5)), probes10, atol=1e-14)
    assert_allclose(W[2:], 0, atol=1e-15)
    assert early([1, 1] + [3] * 6)[0].shape[1] == 1
    with np.testing.assert_raises(ValueError):
        early([1, 1.2, 2, 3])  # more than two levels below the coverage threshold
    with np.testing.assert_raises(ValueError):
        early([0.5, 2, 2])  # singleton fractional group
    with np.testing.assert_raises(ValueError):
        early([1, 1e200])
    check_early([1.1, 1], n=1)  # two active readers in the two-lateral case
    check_early([4, 1, 1, 2, 3])  # threshold still works with unequal worse meters
    for n in (1, 2, 5):
        for k in range(3, 13):
            clean = ((np.sqrt(1 + k / n) + 1) / k) ** 2
            for m in range(1, k + 1):
                for tau in (1.1, 3):
                    sd = [tau] * (k - m) + [1] * m
                    value = check_early(sd, n)
                    assert np.isclose(value, clean, rtol=1e-11, atol=1e-13) == (
                        k * n <= 2 * m * n + m**2
                    )
                    # Exhaust all possible counts of listeners in a single trial.
                    d = np.arange(1, k)
                    D = np.cumsum(np.sort(1 / np.square(sd))[::-1])[:-1]
                    best_one = np.min((1 / D + 1 / n) / (k - d))
                    assert value <= best_one + 1e-12
    print("450 two-level cases passed the threshold, GLS and one-trial checks.")
