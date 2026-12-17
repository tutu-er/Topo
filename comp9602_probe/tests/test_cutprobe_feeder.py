"""Check the physical restrictions separately from optimization and the AC sample."""

from copy import deepcopy
from fractions import Fraction as Q

import numpy as np
import pytest

from cutprobe import feeder
from cutprobe.design import path, worst
from cutprobe.reference import groups, all_pairs
from cutprobe.study import make_plan, check_solution, policies


@pytest.fixture(scope="module")
def source():
    return feeder.history(4)


def test_supports_and_meters(source):
    ctx, h = source
    assert (
        h["historical_hours"] == 192 and len(h["records"]) == 15 and h["min_slack"] > 0
    )
    assert len(h["records"][0]["witnesses"]) == 2
    assert h["records"][0]["witnesses"][1]["trunk"] - h["base"] == 2.0
    assert all(t["score"] <= h["cap"] for t in h["records"])
    assert all(row["witnesses"][0]["trunk"] == h["base"] for row in h["records"])
    assert len(feeder.screen(ctx, path(4, close=True))["rows"]) == 240


def test_invisible_without_the_reporting_lateral():
    ctx, h = feeder.history(2)
    assert h["controls"] == [0, 4] and h["meter"] == 2
    miss = feeder.hidden_line(ctx)
    assert miss["group"] == (0, 1, 4, 5) and miss["response_error"] == 0.0
    assert max(s["score"] for s in miss["matches"]) < miss["cap"]


def test_profiles_frozen_before_replay(source):
    ctx, h = source
    records = {k: make_plan(4, k == "ring4", Q(15), {}) for k in ("path4", "ring4")}
    plans, pred = policies(4, records, h)
    m = path(4, close=True)
    assert float(worst(m, plans["fitted"])[0]) < pred
    assert all(x[-1] == 0 for key, x in plans.items() if key != "ring")
    labels = groups(4)
    for x in plans.values():
        u, full = feeder.currents(m, x, ctx[-2], 10)
        assert not full[:, ctx[-1]].any()
        assert np.isclose(np.sum(u**2), 9.0) and np.sum(u**2) <= 9.0
        for r0 in [1.0, 2.0, 4.0]:
            y = (r0 * labels + np.arange(len(labels))[:, None]) @ (u.T / 3.0)
            np.testing.assert_array_equal(feeder.decide(y, u), np.arange(15))
        assert abs(float(worst(m, x)[0]) - all_pairs(m, x)["value"]) < 1.0e-12


def test_ties_are_not_claimed_as_success():
    assert feeder.decide(np.zeros((4, 3)), np.zeros((3, 2))).tolist() == [-1] * 4


def test_upper_bound_must_be_valid():
    r = make_plan(4, False, Q(15), {})
    check_solution(r)
    for key in ("lower", "upper"):
        bad = deepcopy(r)
        bad[key] = "1/999"
        with pytest.raises(ArithmeticError):
            check_solution(bad)
    bad = deepcopy(r)
    bad["dual"][0][1] = "3/4"
    with pytest.raises(ArithmeticError):
        check_solution(bad)


def test_radical_solution_and_five_prices():
    t = (np.sqrt(2) - 1) / 2
    q = 1 / np.sqrt(8)
    P = 1 - 2 * t
    a, b, c, d = P * q, P * (0.5 - q), 2 * P * q * q, 2 * P * (q - 0.25)
    x = np.array([a, b, b, a, c, d, c])
    assert min(x) > 0 and abs(sum(x) - 1) < 1e-14
    direct = all_pairs(path(4), x)
    assert abs(direct["value"] - t) < 1.0e-14
    # The five affine witnesses pay exactly t for every expenditure.
    sel = groups(4)[[1, 2, 4, 8, 3]]
    shift = np.array([q, 0.5 - q, 0.5 - q, q, 0.5])
    M = ((sel - shift[:, None]) @ path(4).profiles().T) ** 2
    weights = np.array([0.5 - t, 3 * t - 0.5, 3 * t - 0.5, 0.5 - t, 1 - 4 * t])
    assert min(weights) > 0 and abs(sum(weights) - 1) < 1.0e-14
    np.testing.assert_allclose(weights @ M, t, rtol=0.0, atol=1.0e-14)
    np.testing.assert_allclose(M @ x, t, rtol=0.0, atol=1.0e-14)
