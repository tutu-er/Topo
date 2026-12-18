"""Test the optional sorted-price criterion against the multiplier equations."""

from fractions import Fraction as Q
from itertools import combinations, permutations

import numpy as np
import pytest
from scipy.linalg import helmert
from scipy.optimize import linprog

from cutprobe.equal_test import first_failure
from cutprobe.range_check import reference
from cutprobe.rangegame import uniform_test


def cone(c, width):
    # Solve P C P = sum lambda_ij v_ij v_ij^T in an orthonormal basis
    # for 1-perp. No price sorting, symmetry or prefix test here.
    m = len(c)
    h = helmert(m)
    u = min(float(width), 0.5)
    i, j = np.where(~np.eye(m, dtype=bool))
    v = (1 - u) * h[:, i] - u * h[:, j]
    a, b = np.triu_indices(m - 1)
    lhs = v[a] * v[b]
    rhs = ((h * c) @ h.T)[a, b]
    sol = linprog(np.zeros(len(i)), A_eq=lhs, b_eq=rhs, method="highs")
    assert sol.status in (0, 2)
    if sol.success:
        np.testing.assert_allclose(lhs @ sol.x, rhs, atol=1e-8)
        assert np.all(sol.x >= -1e-8)
    return sol.success


@pytest.mark.parametrize(
    "width", [Q(0), Q(1, 8), Q(1, 4), Q(1, 3), Q(2, 5), Q(1, 2), Q(3)]
)
@pytest.mark.parametrize(
    "c",
    [
        (1, 16),
        (1, 1, 4),
        (1, 1, 1, 5),
        (1, 1, 1, 16),
        (1, 2, 2, 22),
        (1, 2, 3, 16),
        (1, 1, 16, 16),
        (1, 2, 4, 8, 16, 32),
        (2, 5, 7, 19, 22, 30, 37, 51),
    ],
)
def test_multipliers(c, width):
    fair = first_failure(c, width) is None
    assert fair == cone(c, width)
    if width >= Q(1, 2):
        assert fair == (uniform_test(c) >= 0)
    assert first_failure(c, width) == first_failure(reversed(c), width)


@pytest.mark.parametrize(
    "c,width",
    [
        ((1, 2, 2, 22), Q(1, 3)),
        ((1, 2, 2, 22), Q(1, 4)),
        ((1, 2, 3, 16), Q(2, 5)),
        ((1, 1, 16, 16), Q(1, 5)),
    ],
)
def test_narrow_game_sdp(c, width):
    f = 1 + (len(c) - 2) * (width**2 + (1 - width) ** 2)
    price = (len(c) - 1) * sum(c) / f
    val = reference(np.asarray(c), float(width))["value"]
    if first_failure(c, width) is None:
        assert abs(val / float(price) - 1) < 1e-6
    else:
        assert val < float(price) * (1 - 1e-6)


def test_two_cheap_members_may_not_suffice_at_small_width():
    # k = 1 passes (11/19 >= 8/19), k = 2 fails (22/19 < 24/19).
    assert first_failure([1, 2, 2, 22], Q(1, 3)) == 2
    assert first_failure(np.array([1, 2, 2, 22], dtype=np.int64) * 10**17, Q(1, 3)) == 2
    assert (
        first_failure(np.array([1, 1, 1, 5], dtype=np.float32), np.float32(0.5)) is None
    )
    assert first_failure([1, 2, 2, 22], Q(1, 4)) is None
    assert first_failure([1, 1, 1, 16], Q(1, 3)) is None
    assert first_failure([1, 1, 1, 16], Q(1, 3) + Q(1, 10**30)) == 1
    for prices, width in (([1], 1), ([2, 0], 1), ([1, 2], -1)):
        with pytest.raises(ValueError):
            first_failure(prices, width)


def test_strictly_improving_direction_for_the_three_player_obstruction():
    prices = [1, 2, 2, 22]
    pairs = list(combinations(range(4), 2))
    d = [Q(k) + Q(1, 27) for k in [60, 60, -16, -35, 3, 3]]
    assert (
        sum(v * (prices[i] + prices[j]) for v, (i, j) in zip(d, pairs, strict=True))
        == -1
    )
    tight = set(permutations([Q(0), Q(1), Q(1, 3), Q(1, 3)]))
    assert len(tight) == 12
    assert min(
        sum(v * (f[i] - f[j]) ** 2 for v, (i, j) in zip(d, pairs, strict=True))
        for f in tight
    ) == Q(19, 243)
