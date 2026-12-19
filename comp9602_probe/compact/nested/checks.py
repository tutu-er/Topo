"""Check the measurement model without calling the conic reference. Run python checks.py."""

from itertools import combinations, product

import numpy as np
from numpy.testing import assert_allclose

from cases import benchmark
from design import Feeder, _basis, _hessian, _state, lower_bound, solve


def responses(net, U):
    """Raw whitened voltage changes from a unit gain on each line."""
    L = np.linalg.cholesky(net.C)
    return np.column_stack([np.linalg.solve(L, np.outer(a, a @ U)).ravel() for a in net.A.T])


def physical_check(net, result):
    U = net.inputs(result.X)
    R = responses(net, U)
    F = R.T @ R
    E = net.E
    Z = np.linalg.solve(F, E)
    W = R @ Z
    v = np.sum(W**2, axis=0)
    assert_allclose(F, net.info(result.X), atol=3e-13)
    assert_allclose(net.price @ (U**2).sum(axis=1), 1, atol=1e-12)
    assert_allclose(W.T @ R, E.T, atol=1e-7)
    assert_allclose(v, net.variances(result.X), rtol=2e-7)
    # Build two actual gain vectors that differ in membership on just one line.
    j = np.argmax(v)
    diff = Z[:, j] / v[j]
    assert np.max(np.abs(diff[: net.m])) <= 1 + 1e-7
    left, right = 1 + np.maximum(diff, 0), 1 - np.minimum(diff, 0)
    left[j], right[j] = 1.0, 0.0
    signal = R @ (left - right)
    assert_allclose(signal @ signal, 1 / v[j], rtol=2e-7)
    assert_allclose(W[:, j] @ (R @ (left + right) / 2), 0.5, atol=1e-7)
    return v, np.max(np.abs(W.T @ R - E.T))


def pair_distance(net, U, width=3.0):
    """Exhaust the actual topology pairs and all faces of each difference box (m <= 3)."""
    if net.m > 3:
        raise ValueError("Small-instance enumeration only")
    A, B = np.split(responses(net, U), [net.m], axis=1)
    H = A - B @ np.linalg.lstsq(B, A, rcond=None)[0]
    best = np.inf
    for s, t in combinations(product((0, 1), repeat=net.m), 2):
        s, t = np.array(s, float), np.array(t, float)
        lo, hi = s - (1 + width) * t, (1 + width) * s - t
        for face in product((-1, 0, 1), repeat=net.m):
            free = np.array(face) == 0
            d = np.where(free, 0, np.where(np.array(face) < 0, lo, hi))
            if free.any():
                d[free] = np.linalg.lstsq(H[:, free], -H @ d, rcond=None)[0]
            if np.all(d >= lo - 1e-10) and np.all(d <= hi + 1e-10):
                best = min(best, np.linalg.norm(H @ d) ** 2)
    return best


def derivatives(net, average):
    """Directional checks of gradient and Hessian of the actual barrier."""
    basis = _basis(net.k, False)
    mu = 0.23
    X = 2 * net.variances(np.eye(net.k)).max() * np.eye(net.k)
    flat = basis.reshape(len(basis), -1)

    def evaluate(Y):
        obj, F, Z, _, w = _state(net, Y, mu, average)
        invY = np.linalg.inv(Y)
        g = flat @ (np.eye(net.k) - mu * invY - net.adjoint((Z * w) @ Z.T)).ravel()
        h = _hessian(invY, F, Z, w, mu, basis, net.info(basis), average)
        return obj, g, h

    f, g, H = evaluate(X)
    h = 1e-5
    assert np.isfinite(f) and np.linalg.eigvalsh(H)[0] > 0
    for j, D in enumerate(basis):
        a, b, _ = evaluate(X + h * D)
        c, d, _ = evaluate(X - h * D)
        assert_allclose((a - c) / (2 * h), g[j], atol=2e-8)
        assert_allclose((b - d) / (2 * h), H[:, j], atol=2e-8)


def main():
    six, ten = benchmark("six"), benchmark("ten")
    for avg in (True, False):
        derivatives(ten, avg)
    assert_allclose(solve(six, tol=1e-7).upper, 2.0, rtol=1e-7)
    assert_allclose(solve(ten, solo=True, tol=1e-7).upper, 17 / 4, rtol=1e-7)
    assert not solve(ten, limit=0).converged
    # The two rows with identical stimuli provide a zero-distance control.
    assert pair_distance(six, np.ones((2, 1))) < 1e-20
    toy = Feeder([range(3), range(2)], np.ones(3), np.eye(3))
    for width, value in [(0, 2), (1, 4 / 3), (3, 4 / 3)]:
        assert_allclose(pair_distance(toy, np.eye(3), width), value)
    rng = np.random.default_rng(1712)
    tests = 0
    for net in [six, ten, toy]:
        result = solve(net)
        assert result.converged
        physical_check(net, result)
        for X in [result.X] + [rng.normal(size=(net.k, net.k)) for _ in range(4)]:
            U = net.inputs(X) if X is result.X else X
            P = np.sqrt(net.price[:, None]) * U
            pred = 1 / net.variances(P @ P.T).max()
            for width in (1.0, 3.0):
                assert_allclose(pair_distance(net, U, width), pred, rtol=1e-7)
                tests += 1
        for _ in range(20):
            Z = rng.normal(size=net.E.shape)
            assert lower_bound(net, Z, rng.random(net.m)) <= result.upper
    for bad in ([[0]], [[0, 1], [1, 2]], [[1, 2], [1, 2]]):
        with np.testing.assert_raises(ValueError):
            Feeder(bad, [1, 1, 1], np.eye(3))
    print(f"{tests} full pair enumerations, raw voltage reconstruction, derivatives,")
    print("bounds, censored run, width counterexample and invalid trees passed.")


if __name__ == "__main__":
    main()
