"""Independent enumeration, limits, algebra and primal-dual checks."""

from fractions import Fraction as Q
from itertools import combinations

import numpy as np
import pytest

from cutprobe.design import (
    Menu,
    Cut,
    global_cut,
    worst,
    narrow,
    upper,
    solve,
    simplex,
    path,
)
from cutprobe.reference import all_pairs, conic


def test_contraction_including_isolates():
    rng = np.random.default_rng(7512)
    for n in range(2, 10):
        for _ in range(7):
            a = np.triu(rng.integers(0, 4, size=(n, n)), 1)
            a = (a + a.T).tolist()
            w, S = global_cut(a)

            def value(mask):
                return sum(
                    a[i][j]
                    for i, j in combinations(range(n), 2)
                    if ((mask >> i) ^ (mask >> j)) & 1
                )

            assert w == value(S) == min(value(s) for s in range(1, 2**n - 1))


@pytest.mark.parametrize("width", [0, Q(1, 7), Q(1, 3), Q(1, 2), Q(3, 5), 1, 15])
def test_matches_complete_bounded_refits(width):
    rng = np.random.default_rng(682)
    for m in (
        path(2),
        path(4),
        Menu(5, (1, 3), ((0, 1), (1, 2), (3, 4))),
        path(4, solos=()),
    ):
        for _ in range(3):
            x = simplex(rng.integers(0, 6, size=m.size) + rng.random(m.size))
            y, h = worst(m, x, width)
            assert y == h.value(m, x) == narrow(m, x, width)[0]
            assert float(y) == pytest.approx(
                all_pairs(m, x, float(width))["value"], abs=1.0e-11
            )


def test_unobservable_cases():
    m = Menu(4, (), ((0, 1), (2, 3)))
    assert solve(m).upper == 0
    m = path(4)
    x = simplex(np.ones(m.size))
    assert all_pairs(m, x, floor=0)["value"] < 1.0e-18
    assert solve(Menu(4, (0, 1, 2), ())).upper == 0


def test_common_nuisance_not_separate_shifts():
    m = Menu(2, (0, 1), ())
    assert worst(m, simplex([1, 1]))[0] == Q(1, 4)
    for policy in [[1, 0], [0, 1]]:
        assert worst(m, simplex(policy))[0] == 0


def test_singletons_can_miss_a_whole_region():
    m = Menu(4, (), ((0, 1), (2, 3)))
    x = (Q(1, 2),) * 2
    assert min(Cut(1 << i, Q(0)).value(m, x) for i in range(m.n)) == Q(1, 4)
    assert worst(m, x)[0] == 0


def test_clipping_at_half():
    m = Menu(2, (0, 1), ())
    x = (Q(1, 2),) * 2
    assert worst(m, x, 0)[0] == Q(1, 2)
    assert worst(m, x, Q(1, 4))[0] == Q(5, 16)
    assert worst(m, x, 10)[0] == Q(1, 4)


@pytest.mark.parametrize("n", [2, 3, 4, 5, 7, 9])
def test_price_cap(n):
    m = path(n, close=True)
    s = solve(m)
    assert s.lower == worst(m, s.x)[0] and s.upper == upper(m, s.active)
    assert s.upper >= Q(1, n) >= s.lower
    assert float(s.upper - s.lower) <= 1.0e-7
    assert worst(Menu(n, tuple(range(n)), ()), tuple(Q(1, n) for _ in range(n)))[
        0
    ] == Q(n - 1, n * n)


@pytest.mark.parametrize("width", [0, Q(1, 4), Q(1, 2), 15])
def test_all_pair_conic_reference(width):
    m = path(4)
    r = solve(m, width=width)
    v = conic(m, float(width))["value"]
    assert float(r.lower) - 2.0e-8 <= v <= float(r.upper) + 2.0e-8
    if width >= Q(1, 2):
        assert float(r.lower) < (np.sqrt(2) - 1) / 2 < float(r.upper)


def test_invalid_menus_and_corrupt_bounds():
    with pytest.raises(ValueError):
        Menu(3, (4,), ())
    with pytest.raises(ValueError):
        Cut(7, Q(1, 2)).row(path(3))
    with pytest.raises(ValueError):
        worst(path(3), [0] * 5)
    with pytest.raises(ValueError):
        upper(path(3), [(Cut(1, Q(0)), Q(1, 3))])
    with pytest.raises(ArithmeticError):
        solve(path(5), limit=1)
