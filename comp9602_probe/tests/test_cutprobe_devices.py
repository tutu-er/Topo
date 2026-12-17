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


@pytest.mark.parametrize("m", [2, 3, 4, 5, 8, 16])
def test_weakest_singleton_prices_capped_equal(m):
    # Both sides of any cut contain at least q solo effort and each crossing
    # has weight >= t. The weakest singleton attains both bounds together.
    menu = complete(m)
    for low in (0, 1, 3, 7, 10, 22, 30):
        kw = [Q(min(30, low + 3 * i), 10) for i in reversed(range(m))]
        cap = cost_limits(menu, kw)
        x = equal(cap)
        P, a, level = sum(x[:m]), min(cap[:m]), max(x)
        q, t = min(level, a), min(level / 2, a)
        phi = (m - 1) * t + (q * (1 - q / P) if P else 0)
        assert value(menu, x)[0] == phi
        assert phi == Cut(1 << (m - 1), q / P if P else Q(0)).value(menu, x)
        if sum(cap) <= 1:
            assert x == cap
        if sum(cap) > 1:
            assert level >= Q(2, m * (m + 1))
            assert phi >= Q(m - 1, m) * min(m * a, Q(1, m))
        if level >= 2 * a:
            assert phi >= (1 - Q(1, m * m)) * min(m * a, Q(1, m))


def test_equal_distance_different_neighbours():
    from cutprobe.reference import groups

    for plan, active, near in [("fitted", 44, 12), ("robust", 32, 8)]:
        x = np.array(
            [
                float(row["cost"])
                for row in read_csv("actions")
                if (row["m"], row["percent"], row["plan"]) == ("4", "100", plan)
            ]
        )
        A = centered(complete(4).profiles() * np.sqrt(x)[:, None])
        Y = groups(4) @ A.T
        D = ((Y[:, None] - Y[None, :]) ** 2).sum(-1)[np.triu_indices(15, k=1)]
        assert D.min() == pytest.approx(0.25)
        assert sum(D < 0.25 + 1e-10) == active
        assert sum((Y[1:] ** 2).sum(axis=1) < 0.25 + 1e-10) == near
        assert D.mean() == pytest.approx(4 / 7)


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


@pytest.mark.parametrize("m,pct,missed,slots", [(2, 100, 4, 3), (4, 60, 6, 9)])
def test_samplewise_headroom_and_reusable_patterns(m, pct, missed, slots):
    from cutprobe.feeder import setup

    # Reconstruct demand caps directly from the locked simulation and
    # compare them with the independent sensitivity table.
    case, players, _ = setup(m)
    ids = [case.inputs.laterals[j][0] for j in players]
    room = case.inputs.history["P"][12::24, ids] * 200 * (pct / 100)
    assert room.shape == (8, m)
    x0 = np.array(
        [
            float(row["cost"])
            for row in read_csv("actions")
            if (row["m"], row["percent"], row["plan"]) == (str(m), str(pct), "robust")
        ]
    )
    r = next(r for r in read_csv("headroom") if int(r["m"]) == m)
    menu = complete(m)

    def failures(x):
        cmd = 3 * np.sqrt(np.asarray(x)[:, None]) * menu.profiles()
        return np.flatnonzero(np.any(abs(cmd).max(axis=0) > room + 1e-10, axis=1)) + 1

    assert list(failures(x0)) == [int(v) for v in r["day_ids"].split()]
    assert len(failures(x0)) == missed == int(r["violations"])
    x = [float(v) for v in r["guard_costs"].split()]
    assert sum(x) <= 1 + 1e-10 and len(failures(x)) == 0
    assert all_pairs(menu, x)["value"] == pytest.approx(float(r["guard"]), abs=1e-9)
    assert 0 <= float(r["upper"]) - float(r["guard"]) < 1e-7
    cap = cost_limits(menu, room.min(axis=0))
    assert float(value(menu, equal(cap))[0]) == pytest.approx(
        float(r["guard_equal"]), abs=1.0e-9
    )
    assert abs(float(r["reference"]) - float(r["guard"])) < 2.0e-8
    copies = np.array([int(v) for v in r["fixed_pair_copies"].split()])
    w = np.array([float(Q(v)) for v in r["aggregate_pair_w"].split()])
    assert sum(copies) == slots and sum(w) == pytest.approx(0.5)
    assert len(failures(np.r_[np.zeros(m), 2 * w / copies])) == 0
    assert all_pairs(menu, np.r_[np.zeros(m), 2 * w])["value"] == pytest.approx(1 / m)


def test_expected_rivals_at_two_noise_levels():
    # Independent evaluation of E[number of closer rivals], not a decoder error.
    from scipy.special import ndtr
    from cutprobe.reference import groups
    from cutprobe.design import path

    h = (sqrt(2) - 1) / 2
    P = 1 - 2 * h
    plans = {
        "equal": np.ones(7) / 7,
        "robust": np.array([h, P / 2 - h, P / 2 - h, h, P / 4, 2 * h - P / 2, P / 4]),
    }
    old = {}
    for r in read_csv("geometry"):
        m = r["menu"]
        if m == "seven":
            menu = path(4)
            x = plans[r["plan"]]
            old[r["plan"]] = r
        else:
            menu = complete(4)
            x = np.array(
                [
                    float(s["cost"])
                    for s in read_csv("actions")
                    if (s["m"], s["percent"], s["plan"])
                    == ("4", r["percent"], r["plan"])
                ]
            )
        assert sum(x) == pytest.approx(1)
        obs = groups(4) @ centered(menu.profiles() * np.sqrt(x)[:, None]).T
        delta = np.linalg.norm(obs[:, None] - obs[None, :], axis=-1)
        for key, noise in [("base", 0.0005), ("half", 0.00025)]:
            sigma = 2 * 1.02**2 * noise / (0.00015 * sqrt(1800))
            pr = ndtr(-delta / (2 * sigma))
            np.fill_diagonal(pr, 0)
            assert pr.sum() / 15 == pytest.approx(float(r[key]), abs=1e-13)
    assert float(old["equal"]["base"]) < float(old["robust"]["base"])
    assert float(old["equal"]["half"]) > float(old["robust"]["half"])


def test_flexible_slot_ceiling_at_half_demand():
    from math import ceil

    slots = [
        s
        for s in read_csv("actions")
        if s["m"] == "4"
        and s["percent"] == "50"
        and s["plan"] == "robust"
        and "-" in s["slot"]
    ]
    caps = [Q(s["cap"]) / 2 for s in slots]
    # At the ceiling, each singleton has degree 1/4. Half of the total
    # weight must be incident to 2 and half must avoid it.
    counts = [
        ceil(
            Q(1, 4)
            / max(
                c for s, c in zip(slots, caps, strict=True) if ("2" in s["slot"]) == hit
            )
        )
        for hit in [True, False]
    ]
    assert counts == [7, 4]
    # 11 suffices with unequal transfers, without changing time in the AC replay.
    weights = [Q(120 if s["slot"] in ("1-3", "2-4") else 65, 1000) for s in slots]
    assert sum(ceil(v / c) for v, c in zip(weights, caps, strict=True)) == 11
    assert value(complete(4), (Q(0),) * 4 + tuple(2 * w for w in weights))[0] == Q(1, 4)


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
