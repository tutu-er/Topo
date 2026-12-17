"""Small independent checks for the optional analysis in REVIEW.md."""

from fractions import Fraction as Q
from itertools import product

import numpy as np
import pytest

from .alternatives import (
    all_cuts,
    centered,
    controller_groups,
    cut_label,
    grouped_plan,
    uniform_profile,
)
from .design import Menu, path, simplex, solve, worst
from .feeder import decide, K
from .reference import groups


@pytest.mark.parametrize(
    "menu",
    [
        path(2),
        path(4),
        path(4, close=True),
        path(4, solos=()),
        Menu(5, (1, 4), ((0, 1), (2, 3), (3, 4))),
        Menu(4, (0, 1, 2, 3), ()),
        Menu(4, (), ((0, 1), (2, 3))),
    ],
)
def test_direct_design(menu):
    expected = solve(menu)
    value, x = all_cuts(menu)
    assert abs(value - float(worst(menu, simplex(x))[0])) <= 2e-8
    assert float(expected.lower) - 1e-8 <= value <= float(expected.upper) + 1e-8


def test_three_controls_without_a_connected_graph():
    menu = Menu(3, (0, 1, 2), ((0, 1),))
    x = tuple(Q(v, 53) for v in (14, 14, 21, 4))
    assert worst(menu, x)[0] == Q(12, 53) > Q(2, 9)
    assert solve(Menu(3, (), menu.edges)).upper == 0


@pytest.mark.parametrize(
    "edges,spending,separator",
    [
        (((0, 1), (0, 2), (1, 2), (2, 3)), (1, 1, 1, 2), (2,)),
        (((0, 1), (0, 2), (1, 2), (2, 3), (2, 4), (3, 4)), (1,) * 6, (2,)),
        (tuple((i, j) for i in (0, 1) for j in (2, 3, 4)), (1,) * 6, (0, 1)),
    ],
)
def test_transfer_bottleneck_without_tree(edges, spending, separator):
    m = 1 + max(j for _, j in edges)
    menu = Menu(m, tuple(range(m)), edges)
    pure = Menu(m, (), edges)
    x = simplex(spending)
    t = worst(pure, x)[0]
    # In these graphs the bound from the separator is tight.
    assert t == Q(1, m + 1) == solve(pure).upper
    # One vertex of the separator is already served above the worst level.
    v = separator[0]
    cost = sum(q for q, e in zip(x, edges, strict=True) if v in e)
    assert cost / 2 >= (1 + Q(1, len(separator))) * t
    fraction = Q(1, 2 * (len(separator) + 1))
    p = tuple(0 if i == v else fraction / (m - 1) for i in range(m))
    change = p + tuple((1 - fraction) * q for q in x)
    assert worst(menu, change)[0] > t > Q(m - 1, m**2)


def check_plan(sizes):
    n = np.asarray(sizes)
    t, a, b = grouped_plan(sizes)
    P = n @ a
    assert np.all(a >= 0) and np.all(b >= 0) and np.all(b[n == 1] == 0)
    assert P + sum(b) == pytest.approx(1, abs=1e-12)
    if n.size > 1:
        mass = n * a
        assert min(mass - mass**2 / P) == pytest.approx(t, abs=1e-12)
    diag = a - a**2 / P if P else 0
    np.testing.assert_allclose(diag + b / n, t, atol=1e-13, rtol=1e-12)
    assert (n.sum() - 1) / n.sum() ** 2 <= t + 1e-15 <= 1 / n.sum() + 1e-14
    return t, a, b


@pytest.mark.parametrize(
    "sizes",
    [
        (2,),
        (4,),
        (1, 1),
        (1, 1, 1, 1),
        (1, 3),
        (1, 2),
        (2, 2),
        (3, 2),
        (2, 2, 3),
        (1, 2, 5),
        (1, 50, 50),
        (20, 26, 71),
        (2, 3, 8, 10),
    ],
)
def test_group_plan(sizes):
    t, a, b = check_plan(sizes)
    assert t == pytest.approx(controller_groups(sizes)[0], abs=2e-8)
    m = sum(sizes)
    if m > 10:
        return
    # A spanning cycle per group is sufficient, even without other chords.
    start = 0
    edges, costs = [], []
    for n, budget in zip(sizes, b, strict=True):
        internal = [(j, j + 1) for j in range(start, start + n - 1)]
        if n > 2:
            internal.append((start, start + n - 1))
        edges.extend(internal)
        costs.extend(budget / len(internal) for _ in internal)
        start += n
    menu = Menu(m, tuple(range(m)), tuple(edges))
    x = simplex(np.r_[np.repeat(a, sizes), costs])
    assert float(worst(menu, x)[0]) == pytest.approx(t, abs=1e-11)
    assert all_cuts(menu)[0] == pytest.approx(t, abs=2e-8)


def test_group_plan_large_and_invalid():
    check_plan((1, 2, 3, 4) * 250)
    for bad in ([], [1], [0, 2], [1.5, 2], [[1], [2]]):
        with pytest.raises(ValueError):
            grouped_plan(bad)


def test_uniform_profile_matches_fitted_decoder():
    rng = np.random.default_rng(9302)
    for m in (2, 3, 4, 7, 10):
        y = rng.normal(size=(60, m)) + rng.normal(size=(60, 1))
        # Repeated values exercise ties both across sizes and within one size.
        if m <= 4:
            y = np.vstack((y, list(product([-1, 0, 1], repeat=m))))
        raw = decide(y, K * np.eye(m) / np.sqrt(m))
        pred = [uniform_profile(row) for row in y]
        actual = [
            -1 if s is None else sum((1 << i) for i in np.flatnonzero(s)) for s in pred
        ]
        np.testing.assert_array_equal(raw, actual)
    assert uniform_profile([1 / np.sqrt(2), 0, 0, 0]) is not None
    # {1} and {1,3,4} share gain 1/16. A second tie hits the flat map.
    assert uniform_profile([0.25, -0.25, 0, 0]) is None
    assert uniform_profile([1 / (2 * np.sqrt(2)), 0]) is None


def test_uniform_profile_large():
    # No explicit matrices or subsets. The signal contains a known group.
    m = 100_000
    subset = np.arange(m) % 3 == 0
    y = (9.73 + 1.8 * subset) / np.sqrt(m)
    y += np.sin(np.arange(m)) / (10 * m)
    np.testing.assert_array_equal(uniform_profile(y), subset)
    assert not uniform_profile(np.full(m, 3.0)).any()


@pytest.mark.parametrize(
    "menu",
    [
        path(2),
        path(4),
        path(5, close=True, solos=()),
        Menu(5, (0, 1, 4), ((0, 1), (2, 3), (3, 4))),
        Menu(4, (0, 1, 2, 3), ()),
        Menu(4, (), ((0, 1), (2, 3))),
    ],
)
def test_decoder_score_and_radius(menu):
    rng = np.random.default_rng(7843)
    x = simplex(rng.uniform(0.1, 1, menu.size))
    phi = float(worst(menu, x)[0])
    U = np.sqrt(np.asarray(x, float))[:, None] * menu.profiles()
    A = centered(U)
    np.testing.assert_allclose(A @ np.ones(menu.n), 0, atol=1e-15)
    targets = groups(menu.n)
    means = targets @ A.T
    for y in rng.normal(size=(30, len(A))):
        err = np.sum((means - y) ** 2, axis=1)
        assert err[cut_label(A, y)] <= err.min() + 1e-10
    if phi:
        for mask, s in enumerate(targets):
            for r in (1.0, 1.125, 2.0, 4.0):
                d = rng.normal(size=len(A))
                eps = 0.4999 * np.sqrt(phi) * d / np.linalg.norm(d)
                y = U @ (rng.uniform(0, 15) + r * s) + eps
                assert cut_label(A, y) == mask


def test_graph_decision_on_64_controls_and_inadmissible_gram():
    m = 64
    eye = np.eye(m)
    cycle = (eye - np.roll(eye, 1, axis=1)) / np.sqrt(2 * m)
    s = np.arange(m) % 7 <= 2
    truth = sum(1 << i for i in range(m) if s[i])
    for p in (0.0, 0.3):
        u = np.vstack((np.sqrt(p / m) * eye, np.sqrt(1 - p) * cycle))
        a = centered(u)
        y = u @ (4.25 + 2 * s) + 0.0001 * np.sin(np.arange(2 * m))
        assert cut_label(a, y) == truth
    with pytest.raises(ValueError):
        cut_label(np.array([[1, 1, -2]]), [0])
