"""Small deterministically repeatable challenges to the two-probe result."""

from dataclasses import replace
from itertools import product

import numpy as np
import pytest

from .design import mode, planar, solve
from .proof import certify, enclose, feasible
from .reference import nuclear, refit
from .single import compare, ten_bound


def check(b, n, tol=1e-9):
    run = solve(b, n, tol)
    k = len(b)
    u, v = run.probe, run.decoder
    assert 1 <= u.shape[1] <= 2
    assert v.shape == (k + n, u.shape[1])
    for a in (u, v):
        assert np.linalg.norm(a) == pytest.approx(1.0, abs=2e-13)
    np.testing.assert_allclose(v.sum(axis=0), 0, atol=2e-13)
    np.testing.assert_allclose(u.sum(axis=0)[1:], 0, atol=2e-13)
    for row in run.trace:
        assert -1e-12 <= row["upper"] - row["lower"] <= row["width"] + 1e-12
    lo, hi, _ = enclose(b, n, run)
    assert 0 < lo <= hi and hi - lo < tol + 1e-12
    actual = refit(b, n, u)
    assert float(lo) - 1e-9 <= actual["value"] <= float(hi) + 1e-9
    return run


@pytest.mark.parametrize("k,n", [(2, 1), (3, 1), (4, 1), (5, 3), (8, 2)])
def test_symmetric(k, n):
    a = np.sqrt(n / (k + n))
    t0 = k * a / (1 + a)
    one = np.ones((k, 1)) / np.sqrt(k)
    for b in (0.0, t0 / 2, t0, 1.05 * t0, k, 30):
        x = check([b] * k, n)
        assert x.lower == pytest.approx(max(t0, a * (k - b)), abs=1e-9)
        assert refit([b] * k, n, one)["value"] == pytest.approx(
            a * max(k - b, 0), abs=1e-11
        )
        if b > t0:
            assert len(x.trace) == 1 and x.reason == "closed form"
            dot = (x.probe * x.decoder[:k]).sum(axis=1)
            np.testing.assert_allclose(dot, 0, atol=1e-12)
            assert refit([b] * k, n, x.probe[:, 1:])["value"] < 1e-12
            if k % 2 == 0:
                assert np.sum(x.probe[:, 0] ** 2) == pytest.approx(1 / (1 + a))


@pytest.mark.parametrize(
    "b,n",
    [
        ([0, 0, 0, 0], 3),
        ([0.3, 5], 2),
        ([0, 0, 2, 3, 4], 4),
        ([0.4, 4, 5, 6], 1),
        ([0.8, 1.1, 1.7, 9], 1),
        ([3] * 5, 1),
    ],
)
def test_sdp_and_permutation(b, n):
    x = check(b, n)
    y = check(b[::-1], n)
    assert x.lower == pytest.approx(y.lower, abs=2e-9)
    assert nuclear(b, n)["value"] == pytest.approx(x.lower, abs=3e-7)


def test_coincident_singular_values():
    # One ulp apart. LAPACK can return a top vector with a zero on the
    # largest cap and a large positive subgradient elsewhere.
    t = np.sqrt(8) - 2
    for b in product([t, np.nextafter(t, 0), np.nextafter(t, np.inf)], repeat=2):
        assert check(b, 2).lower == pytest.approx(t, abs=2e-9)


def test_regular_mode_can_be_below_the_level():
    m = mode(np.array([0.5, 1.0]), n=1, t=7 / 8)
    assert m.value == pytest.approx(np.sqrt(5 / 8))
    assert m.value < m.t
    x = check([0.5, 1.0], 1)
    assert x.lower == pytest.approx(m.value)
    assert x.fit == pytest.approx([0.5, 7 / 8])


def test_unit_polygon_even_and_odd():
    for q, x in product([2, 3, 5, 7, 12], (-1, -0.2, 0, 0.9, 1)):
        z = planar(q, x)
        np.testing.assert_allclose(z.mean(axis=0), [x, 0], atol=3e-15)
        np.testing.assert_allclose((z**2).sum(axis=1), 1, atol=3e-15)


def test_wide_one_probe_and_drifting_parameters():
    for k, n in [(2, 1), (3, 1), (4, 1), (5, 3)]:
        t = np.sqrt(n * (n + k)) - n
        best = max(n * s * (k - s) / (n + s) for s in range(1, k))
        assert t**2 - best == pytest.approx(
            min(n * (s - t) ** 2 / (n + s) for s in range(1, k)), abs=1e-13
        )
        for s in range(1, k):
            u = np.r_[np.ones(k - s), np.zeros(s)][:, None] / np.sqrt(k - s)
            assert refit([k] * k, n, u)["value"] ** 2 == pytest.approx(
                n * s * (k - s) / (n + s), abs=1e-10
            )
        u = check([k] * k, n).probe
        drift = sum(refit([k] * k, n, t[:, None])["value"] ** 2 for t in u.T)
        assert drift <= best + 1e-10
        if k % 2 == 0:
            assert drift < 1e-20


def test_noise_threshold_and_midpoint():
    b = np.array([1.538, 0.688, 2.166, 1.565])
    run = check(b, 1)
    u, v = run.probe, run.decoder
    common_signal = np.broadcast_to(u.sum(axis=0), u.shape)
    for z in product([-1, 1], repeat=4):
        local = (b * z / 2)[:, None] * u
        for h in (0, 1, 4):
            y = np.vstack((h * common_signal + local, [0, 0])) + [3.0, -7.0]
            value = (v * y).sum()
            margin = (value - run.threshold) * (1 if h else -1)
            assert margin >= run.lower / 2 - 2e-13
    # Explicit closest pair. Center it by selecting the two common offsets.
    y0 = np.vstack((run.fit[:, None] * u / 2, [0, 0]))
    y1 = np.vstack((common_signal - run.fit[:, None] * u / 2, [0, 0]))
    y1 -= (y1 - y0).mean(axis=0)
    mid = (y0 + y1) / 2
    for y in (y0, y1):
        assert np.linalg.norm(y - mid) == pytest.approx(run.upper / 2, abs=1e-9)
    assert (mid * v).sum() == pytest.approx(run.threshold)


def test_certificate_does_not_trust_a_reported_objective():
    x = check([2, 2], 1)
    y = replace(x, upper=0.1, lower=100.0, decoder=x.decoder * 1.01 + 0.7)
    interval = certify([2, 2], 1, y)["distance"]
    assert float(interval[0]) <= np.sqrt(3) - 1 <= float(interval[1])
    u, v = feasible(y)
    assert not any(v.sum(axis=0)) and not sum(u[:, 1])
    with pytest.raises(ArithmeticError):
        certify([2, 2], 1, replace(x, fit=[2.1, 2]))


@pytest.mark.parametrize(
    "b,n,tol",
    [
        ([1], 1, 1),
        ([-1, 2], 1, 1),
        ([1, np.inf], 1, 1),
        ([1, 2], 0, 1),
        ([1, 2], 1.5, 1),
        ([1, 2], 1, 0),
        ([1, 2], 1, np.nan),
    ],
)
def test_reject_invalid_inputs(b, n, tol):
    with pytest.raises(ValueError):
        solve(b, n, tol)


@pytest.mark.parametrize(
    "b,cost",
    [
        ([1.065, 0.621], 27.98080866286),
        ([2.130, 1.242], 32),
        ([1.282, 0.573, 1.805, 1.304], 9.068895309338),
        ([1.922, 0.86, 2.707, 1.956], 9.911443154337),
        ([30, 30, 30, 30], 32 / 3),
    ],
)
def test_best_single_trial(b, cost):
    for caps in (b, b[::-1]):
        run = solve(caps, 1, 1e-10)
        one = compare(caps, 1, run)
        lo, hi = map(float, one["energy"])
        assert lo <= cost <= hi and hi - lo < 2e-10
        assert refit(caps, 1, one["probe"])["value"] ** 2 == pytest.approx(
            16 / cost, abs=1e-10
        )


def test_unequal_single_trial_bound():
    from fractions import Fraction

    x, z = ten_bound(Fraction(43, 50))
    assert abs(2451 * x * x - 11302 * x + 3200) < 1e-10
    assert z == pytest.approx((7199 + np.sqrt(24090601)) / 7500, abs=1e-13)
    # The single-trial certification must fail closed outside its proven cases.
    with pytest.raises(ValueError):
        ten_bound(Fraction(6, 5))
    b = [1.21, 1.21, 2.7, 2.7]
    with pytest.raises(ArithmeticError, match="No matching"):
        compare(b, 1, solve(b, 1))
