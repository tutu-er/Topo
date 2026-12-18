"""Check the optimal-width theorem without assuming interchangeable prices."""

from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pytest

from cutprobe.equal_test import first_failure
from cutprobe.range_check import reference
from cutprobe.rangegame import probes, solve
from cutprobe.saturation import enclose, example


@pytest.mark.parametrize(
    "c,threshold",
    [
        ([19, 1], Q(0)),
        ([1, 2, 3, 5], Q(1, 2)),
        ([5, 1, 1, 1], Q(1, 2)),
        ([1, 1, 1, 16], Q(1, 3)),
        ([1, 120, 1, 1], Q(1, 7)),
        ([1, 1, 16, 16], Q(1, 2)),
        ([92, 1, 12, 1], Q(1, 3)),
        ([12, 1, 1, 92], Q(1, 3)),
    ],
)
def test_certified_width(c, threshold):
    lo, hi = enclose(c, solve(c, rtol=1e-10))
    assert 0 <= lo <= threshold <= hi <= Q(1, 2)
    assert hi - lo < Q(1, 1000)


def test_exact_asymmetric_example():
    # Ground vertex 4. Z is the inverse of the leading principal block of X.
    # The price identity makes the three endpoint profiles a lower certificate.
    a, b = Q(5, 6), Q(2, 3)
    z = np.array([[1, a, b], [a, 1, b], [b, b, 1]], dtype=object)
    multipliers = np.diag([36, 36, 72])
    np.testing.assert_array_equal(z @ multipliers @ z, np.diag([1, 1, 12]) + 92)
    assert z[0, 0] > 0 and 1 - a**2 > 0 and (1 - a) * (1 + a - 2 * b**2) > 0
    # Spokes have resistance one and the leaf pairs have resistances 2(1-z_ij).
    assert max(1 - z[i, j] for i, j in combinations(range(3), 2)) == Q(1, 3)
    c = [1, 1, 12, 92]
    plan = solve(c, rtol=1e-10)
    assert plan.lower <= 144 + 1e-10 and abs(plan.upper - 144) < 1e-7
    assert reference(np.array(c), 0.30)["value"] < 144 - 0.01
    assert abs(reference(np.array(c), 1 / 3)["value"] - 144) < 1e-4


@pytest.mark.parametrize(
    "prices",
    [
        [1, 2, 3, 16],
        [1, 1, 16, 16],
        [1, 2, 4, 8, 16, 32],
        [2, 5, 7, 19, 22, 30, 37, 51],
    ],
)
def test_order_and_universal_star(prices):
    c = np.asarray(prices)
    m = len(c)
    plan = solve(c, rtol=1e-10)
    u = probes(m, plan.edges * plan.upper)
    x = u.T @ u
    z = np.linalg.pinv(x, hermitian=True)
    r = z.diagonal()[:, None] + z.diagonal() - 2 * z
    dual = -(x * c) @ x
    tol = 1e-6
    assert np.max(abs(r[-1, :-1] - 1)) < tol
    assert min(dual[-1, :-1]) > tol
    for j, i in combinations(range(m), 2):
        k = [v for v in range(m) if v not in (i, j)]
        assert min(r[i, k] - r[j, k]) >= -tol
        assert min(dual[i, k] - dual[j, k]) >= -tol
        if dual[i, j] > tol:
            assert abs(r[i, j] - 1) < tol
            a = z[:, i] - z[:, j]
            assert max(a[k] - a[j]) <= r[-3, -2] / 2 + tol


def test_tied_expensive_pair_at_half_width():
    c = np.array([1, 1, 16, 16])
    val = solve(c).upper
    assert abs(reference(c, 0.5)["value"] / val - 1) < 1e-6
    assert reference(c, 0.45)["value"] < val - 0.01


def test_first_iterate_retains_rigorous_enclosure():
    c = [1, 2, 3, 16]
    initial = solve(c, rtol=1e-13, max_steps=1)
    assert initial.status == "limit"
    low, high = enclose(c, initial)
    assert low <= Q("0.45702") < Q("0.45703") <= high


def test_saturation_record():
    path = Path(__file__).parents[1] / "cutprobe" / "results" / "range_saturation.json"
    offline = json.loads(path.read_text(encoding="utf8"))
    fresh = example()
    for result in (offline, fresh):
        lo, hi = map(Q, result["width_interval"])
        assert Q("0.45702") < lo <= hi < Q("0.45703")
        assert result["prices"] == [1, 2, 3, 16]
        values = result["all_label_references"]
        assert abs(values["0.45"]["value"] - 32.55103) < 1e-5
        assert abs(values["0.46"]["value"] - 32.56865) < 1e-5
        low, high = map(Q, result["cost_interval"])
        assert Q("32.56864") < low <= high < Q("32.56865")


def test_switch_away_from_equal_energy_before_saturation():
    # For these prices the first prefix is tight at width 3/8. At width
    # 0.45 the all-label minimum is below both equal and wide costs.
    c = [1, 2, 3, 16]
    t = Q(3, 8)
    for w in (t - Q(1, 1000), t, t + Q(1, 1000)):
        assert (first_failure(c, w) is None) == (w <= t)
    assert abs(reference(np.array(c), float(t))["value"] - 32) < 1e-5
    u = Q("0.45")
    eq = 66 / (1 + 2 * (u**2 + (1 - u) ** 2))
    assert eq == Q(2200, 67)
    path = Path(__file__).parents[1] / "cutprobe" / "results" / "range_saturation.json"
    values = json.loads(path.read_text(encoding="utf8"))
    full = values["all_label_references"]["0.45"]["value"]
    assert abs(float(eq) - full - 0.28479) < 1e-5
    assert full < float(Q(values["cost_interval"][0]))


def test_all_prefix_limits_increase_with_width():
    # Validate the endpoint identities and the derived monotonicity in
    # the Chinese supplement using exact arithmetic.
    for c in ([1, 7], [1, 3, 27], [1, 2, 3, 16], [1, 2, 2, 22], [1, 3, 7, 9, 31]):
        m = len(c)
        previous = [Q(0)] * (m - 1)
        for j in range(1, 51):
            u = Q(j, 100)
            f = 1 + (m - 2) * (u**2 + (1 - u) ** 2)
            h, d = 2 * u + (m - 4) * u**2, 1 - 2 * u
            t = sum(c) * u**2 / f
            limits = [2 * t + k * d / h * (t - c[0]) for k in range(m - 1)]
            assert (
                limits[-1]
                == u**2 / h * (1 - d**2 / f) * sum(c) - (m - 2) * d / h * c[0]
            )
            if j > 1:
                assert all(y > x for x, y in zip(previous, limits, strict=True))
            passed = all(
                c[0] + Q(sum(c[1 : k + 1]), k) >= limit
                for k, limit in enumerate(limits, 1)
            )
            assert passed == (first_failure(c, u) is None)
            previous = limits
