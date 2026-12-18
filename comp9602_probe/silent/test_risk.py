"""Verify the game, scaled signals, and historical input assumptions."""

from fractions import Fraction as Q
from itertools import product

import numpy as np
import pytest

from .decision_check import adversarial_pair, benchmarks, check_rules
from .design import solve
from .history import audit, data, local_centers, widths
from .risk import (
    least_favorable,
    energy_bounds,
    policy,
    ramp,
    required,
    risk,
    one_trial,
)


def test_scalar_adversary():
    q = check_rules()
    assert q["gaussian"]["hard"] < q["gaussian"]["private"] < 0.1
    assert all(x["error"] == pytest.approx(0.1) for x in q["private"])


@pytest.mark.parametrize("a,sigma", [(2, 1), (0.1, 2.3), (11, 0.2), (0.6, 0.4)])
def test_moment_sandwich(a, sigma):
    s, p = least_favorable(a, sigma)
    np.testing.assert_allclose(p.sum(axis=1), 1)
    np.testing.assert_allclose(p @ s, [-a, a])
    np.testing.assert_allclose(p @ s**2 - a**2, [sigma**2] * 2)
    for random in [False, True]:
        width = s[-1] if random else 0
        prob = ramp(s, width)
        err = [p[0] @ prob, p[1] @ (1 - prob)]
        assert max(err) == pytest.approx(risk(2 * a, sigma, random))
    x = np.linspace(-4, 4, 401)
    assert np.all(ramp(x, 1) <= (1 + x) ** 2 / 2 + 1e-14)
    assert np.all(1 - ramp(x, 1) <= (1 - x) ** 2 / 2 + 1e-14)
    assert risk(0.0, sigma) == 0.5
    assert risk(0.0, sigma, False) == 1.0


def test_alpha_and_noise_scaling():
    b = np.array([0.2, 1.4, 2.0])
    x = solve(b)
    for randomized, alpha, sigma in product(
        [True, False], [0.02, 0.1, 0.4], [0.25, 1.7]
    ):
        test = policy(b, 1, x, alpha, sigma, randomized)
        unit = np.linalg.norm(test.probe) / sigma
        interval = energy_bounds(b, 1, x, alpha, randomized)
        assert float(interval[0]) - 1e-10 <= unit**2 <= float(interval[1]) + 1e-10
        assert test.threshold / (unit * sigma) == pytest.approx(x.threshold)
        assert risk(x.lower * unit, random=randomized) == pytest.approx(
            alpha, abs=1e-12
        )
        assert np.isclose((test.decoder * test.decoder).sum(), 1)
        assert isinstance(
            test.decide(0 * test.decoder, np.random.default_rng(17)), bool
        )
    assert required(0.10, True) == Q(16)
    assert required(0.10, False) == Q(36)


@pytest.mark.parametrize("homes", [6, 10])
def test_calibrations_and_history(homes):
    case = data(homes)
    rec = audit(case)
    assert min(rec["minimum_slacks"]) > 13
    k = len(case["inside"])
    assert rec["corners_per_tree"] == 2**k
    assert rec["zero_floor_slack"] > 0
    for eta in (2.5, 5, 7.5, None):
        b = widths(case, eta)
        run = solve(b, tol=1e-10)
        test = policy(b, 1, run)
        base = np.zeros(k) if eta else np.array(local_centers(case)) / 4 - 15
        support = adversarial_pair(test, run.fit, base)
        np.testing.assert_allclose(
            support["conditional_errors"], 0.1, atol=1e-9, rtol=0
        )
        assert max(run.fit) < 4
        if eta is None:
            comp = benchmarks(k, 1)
            assert run.lower == pytest.approx(comp["distance"])
            assert (test.probe**2).sum() == pytest.approx(comp["optimal_energy"])
            assert 16 / one_trial(k, 1)[1] ** 2 == pytest.approx(comp["one_energy"])
    with pytest.raises(ValueError):
        widths(case, 40)


def test_bad_inputs():
    for a in [0.0, -0.3, 0.5, 1.0]:
        with pytest.raises(ValueError):
            required(a, False)
    with pytest.raises(ValueError):
        least_favorable(0)
    with pytest.raises(ValueError):
        risk(1, 0)
    with pytest.raises(ValueError):
        policy([1, 1], 1, solve([1, 1]), sigma=0)
