"""Small independent checks for the optional analysis in REVIEW.md."""

from csv import DictReader
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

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
from .dispatch import ReusedSlots, command_value, limits, six_fixed, split_slots
from .feeder import decide, K
from .reference import all_pairs, groups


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


@pytest.mark.parametrize(
    "a,c", [(0.10, 0.75), (0.20, 0.50), (0.246762301294, 0.7299443154), (0.25, 0.25)]
)
def test_six_fixed_caps(a, c):
    menu = path(2)
    headroom = K * np.sqrt([a, c])
    x = six_fixed(headroom)
    cap = limits(menu, headroom)
    optimum = 2 * a - a * a / (1 - 2 * a)
    np.testing.assert_allclose(cap, [a, c, 2 * a], atol=1e-13, rtol=0)
    assert max(x - cap) < 1e-12
    assert sum(x) == pytest.approx(1.0, abs=1e-13)
    assert all_cuts(menu, cap)[0] == pytest.approx(optimum, abs=2e-8)
    assert command_value(K * menu.profiles() * np.sqrt(x)[:, None]) == pytest.approx(
        optimum, abs=1e-13
    )
    # A single transfer may leave part of the budget unspent.
    assert all_cuts(path(2, solos=()), [2 * a])[0] == pytest.approx(a, abs=2e-8)


def test_reusing_idle_slots_and_infeasible_splits():
    menu = path(2)
    headroom = np.array([1.49025525, 2.56310336])
    cap = limits(menu, headroom)
    required, (bank, cost) = split_slots(menu, [0, 0, 1], cap)
    assert required == 3
    q = K * bank.profiles() * np.sqrt(cost)[:, None]
    assert (abs(q) < headroom).all()
    assert command_value(q) == pytest.approx(0.5, abs=1e-14)
    assert split_slots(menu, [1 / 3] * 3, cap) == (4, None)
    assert split_slots(menu, [0, 0, 1], [1, 1, 0]) == (np.inf, None)
    assert split_slots(menu, [1, 0, 0], [1, 0, 0])[0] == 1
    with pytest.raises(ValueError):
        limits(menu, [-0.1, 0.2])
    with pytest.raises(ValueError):
        all_cuts(menu, [0.1, 0.2])
    with pytest.raises(ValueError):
        six_fixed([2, 2])


def test_reassignment_keeps_matrix_and_budget():
    menu = path(4, close=True)
    x = np.array([0.2, 0.2, 0.2, 0.2, 0.1, 0, 0.1, 0])
    headroom = np.array([1.6592, 1.2215, 2.2177, 1.5314])
    required, (bank, cost) = split_slots(menu, x, limits(menu, headroom))
    old = K * menu.profiles() * np.sqrt(x)[:, None]
    new = K * bank.profiles() * np.sqrt(cost)[:, None]
    assert required == 7 and len(new) == len(old) == 8
    assert np.any(abs(old) > headroom) and np.all(abs(new) <= headroom)
    np.testing.assert_allclose(old.T @ old, new.T @ new, atol=1e-14, rtol=0)
    assert command_value(new) == pytest.approx(0.2, abs=1e-14)


def test_saved_commands_against_direct_bounded_refits():
    path_to_csv = Path(__file__).with_name("results") / "noexport.csv"
    with path_to_csv.open(encoding="utf8") as f:
        rows = list(DictReader(f))
    assert len(rows) == 21
    pairs = 0
    for row in rows:
        q = np.array(
            [
                [float(v) for v in slot.split()]
                for slot in row["commands_kw"].split(" | ")
            ]
        )
        m = int(row["controls"])
        assert q.shape == (int(row["slots"]), m)
        assert (q * q).sum() <= K**2 and abs((q * q).sum() - float(row["kw2"])) < 1e-12
        base = np.array([float(row[f"base_{i + 1}_kw"]) for i in range(m)])
        minimum = np.min(base - abs(q).max(axis=0))
        assert minimum == pytest.approx(float(row["min_net_kw"]), abs=1e-13)
        assert (minimum >= 0) == bool(int(row["no_export"]))
        if row["plan"].endswith(("_capped", "_split")):
            assert minimum >= 0 and int(row["required_slots"]) <= len(q)
        # Rows already include their amplitudes. Use unit multipliers and refit
        # both rival resistances plus a single trunk difference across slots.
        fit = all_pairs(ReusedSlots(q / K), np.ones(len(q)))
        pairs += fit["count"]
        assert abs(float(row["phi"]) - fit["value"]) < 1e-11
    assert pairs == 1389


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
