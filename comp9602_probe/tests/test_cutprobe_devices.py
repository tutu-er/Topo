"""Checks of the device threshold, budget certificates and report numbers."""

from csv import DictReader
from fractions import Fraction as Q
from math import sqrt
from pathlib import Path

import numpy as np
import pytest

from cutprobe.design import Cut
from cutprobe.device_study import geometry
from cutprobe.limited import (
    complete,
    cost_limits,
    equal,
    transfers,
    value,
    solve,
    upper,
    benchmark,
)
from cutprobe.reference import all_pairs
from cutprobe.alternatives import centered

HERE = Path(__file__).resolve().parents[1] / "cutprobe" / "results"


def test_equal_cost_saturation():
    assert equal((Q(1, 10), Q(2, 10), Q(1), Q(1))) == (
        Q(1, 10),
        Q(1, 5),
        Q(7, 20),
        Q(7, 20),
    )
    small = (Q(1, 20), Q(1, 4), Q(3, 20))
    assert equal(small) == small
    assert sum(equal(cost_limits(complete(4), [1, 2, 2, 1]))) == 1
    with pytest.raises(ValueError):
        cost_limits(complete(3), [1, 2, -1])
    with pytest.raises(ValueError):
        value(complete(2), [1, 0, 1])


@pytest.mark.parametrize("m", [2, 3, 4, 5, 8, 16])
def test_two_uniform_benchmarks(m):
    menu = complete(m)
    cap = cost_limits(menu, [3] * m)
    transfers_plan = transfers(menu, cap)
    assert value(menu, transfers_plan)[0] == Q(1, m)
    assert value(menu, equal(cap))[0] * m == 1 - Q(2, m * (m + 1))
    solos = (Q(1, m),) * m + (Q(0),) * len(menu.edges)
    assert value(menu, solos)[0] == Q(m - 1, m * m)


@pytest.mark.parametrize("m", [2, 3, 4, 5])
def test_mixing_without_a_transfer_tree(m):
    menu = complete(m)
    cap = cost_limits(menu, [Q(1, 2)] + [2] * (m - 1))
    x = transfers(menu, cap)
    a = min(cap[:m])
    assert value(menu, x)[0] == (m - 1) * a
    addition = min(a, (1 - sum(x)) / m)
    more = (addition,) * m + x[m:]
    assert value(menu, more)[0] > value(menu, x)[0]
    sol = solve(menu, cap)
    assert 0 < sum(sol.x[:m]) < sum(sol.x) <= 1
    assert all(0 <= u <= b for u, b in zip(sol.x, cap, strict=True))
    assert sol.lower <= sol.upper <= sol.lower + Q(1, 10**7)
    assert upper(menu, cap, sol.proof) == sol.upper
    assert sol.lower > value(menu, x)[0] >= sol.lower * Q(m - 1, m)
    assert abs(all_pairs(menu, sol.x)["value"] - float(sol.lower)) < 1.0e-10


def test_exact_switch_and_zero_cap():
    m = 4
    menu = complete(m)
    a = Q(1, m * (m - 1))
    cap = (a,) * m + (2 * a,) * len(menu.edges)
    assert solve(menu, cap).lower == Q(1, m)
    limited = cost_limits(menu, [1, 2, 0, 3])
    assert value(menu, equal(limited))[0] == 0
    assert solve(menu, limited).upper < Q(1, 10**7)
    with pytest.raises(ValueError):
        upper(menu, cap, [(Cut(1, Q(3, 4)), Q(1))])


@pytest.mark.parametrize(
    "d",
    [
        [1.49025525, 2.56310336],
        [0.6, 1.1, 0.85],
        [0.995535, 0.732892, 1.33059, 0.918861],
    ],
)
def test_independent_minimax_reference(d):
    m = len(d)
    menu = complete(m)
    cap = cost_limits(menu, d)
    sol = solve(menu, cap)
    ref = benchmark(menu, cap)
    assert float(sol.lower) - 2.0e-8 <= ref <= float(sol.upper) + 2.0e-8
    if m == 2:
        a = float(cap[0])
        assert float(sol.lower) == pytest.approx(
            2 * a - a * a / (1 - 2 * a), abs=2.0e-8
        )


def test_prior_seven_action_geometry():
    results = geometry()
    assert [results[k]["tight"] for k in ("equal", "robust")] == [16, 38]
    assert [results[k]["near_flat"] for k in ("equal", "robust")] == [4, 10]
    assert results["equal"]["mean"] > results["robust"]["mean"]
    assert results["equal"]["minimum"] < results["robust"]["minimum"]


def read_csv(name):
    with (HERE / f"device_{name}.csv").open(encoding="utf8") as f:
        return list(DictReader(f))


def test_ten_home_analytic_balance_and_thresholds():
    designs = read_csv("designs")
    assert len(designs) == 12
    rows = {int(r["percent"]): r for r in designs if r["m"] == "4"}
    r = rows[60]
    a = (float(r["weak_kw"]) / 3) ** 2
    P = (3 - 46 * a + sqrt((3 - 46 * a) ** 2 + 32 * a * a)) / 2
    assert P >= 4 * a
    y = (P - a) / 3
    w = (1 - P - 6 * a) / 6
    x = np.array([y, a, y, y, 2 * a, 2 * w, 2 * w, 2 * a, 2 * a, 2 * w])
    opts = [
        s
        for s in read_csv("actions")
        if s["m"] == "4" and s["percent"] == "60" and s["plan"] == "robust"
    ]
    assert all(v <= float(s["cap"]) + 1e-13 for v, s in zip(x, opts, strict=True))
    assert abs(sum(x) - 1) < 1.0e-12
    menu = complete(4)
    A = centered(menu.profiles() * np.sqrt(x)[:, None])
    t = 4 * a - a * a / P
    assert abs((1 - (a * a + (P - a) ** 2 / 3) / P) / 4 - t) < 1.0e-12
    np.testing.assert_allclose(
        A.T @ A, (4 * np.eye(4) - np.ones((4, 4))) * t / 3, rtol=0, atol=1e-13
    )
    assert float(r["phi"]) <= t + 1e-13 <= float(r["ub"]) + 2e-13
    assert float(rows[50]["phi"]) == float(rows[50]["equal"])
    assert float(rows[100]["transfers"]) == float(rows[100]["phi"]) == 0.25
    assert int(rows[60]["equal_pair_slots"]) == 9
    assert float(rows[100]["equal"]) == pytest.approx(0.225)
    # Concavity is in squared flexibility.
    xvalues = [(k / 100) ** 2 for k in sorted(rows)]
    yvalues = [float(rows[k]["phi"]) for k in sorted(rows)]
    slopes = np.diff(yvalues) / np.diff(xvalues)
    assert min(slopes) >= -1e-10 and max(np.diff(slopes)) < 1e-7


def test_ac_denominators_and_policies():
    records = read_csv("errors")
    assert len(records) == 44
    for row in records:
        assert int(row["draws"]) == int(row["right"]) + int(row["wrong"]) + int(
            row["ties"]
        )
        assert int(row["draws"]) == (2 ** int(row["m"]) - 1) * 2000
        assert (
            abs(1 - float(row["rate"]) - int(row["right"]) / int(row["draws"]))
            < 1.0e-13
        )

    def get(m, pct, name):
        return next(
            row
            for row in records
            if row["plan"] == name
            and row["m"] == str(m)
            and row["percent"] == str(pct)
            and float(row["sigma"]) == 0.0005
        )

    for name, wrong in (("robust", 232), ("transfers", 516), ("reuse", 103)):
        assert int(get(2, 100, name)["wrong"]) == wrong
    assert get(4, 50, "equal")["wrong"] == get(4, 50, "robust")["wrong"]
    assert get(4, 100, "transfers")["wrong"] == get(4, 100, "robust")["wrong"]
    assert int(get(4, 60, "equal")["wrong"]) - int(get(4, 60, "robust")["wrong"]) == 116
