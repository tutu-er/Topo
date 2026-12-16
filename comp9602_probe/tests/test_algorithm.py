from dataclasses import replace

import numpy as np
import pytest

from probe.certificates import Checker, check_counts
from probe.domain import toy
from probe.geometry import lower_formula, matching_witness, scale
from probe.model import actions, build, make_case, make_design, roles
from probe.oracle import Separator
from probe.replay import draw_factors, physical, replay, truth_audit
from probe.solve import cutting, point, reference, round_plan, toy_check


def test_toy_convergence_and_budget_dual():
    separated, overlap = toy_check()
    assert separated["lo"] <= .25 <= separated["hi"]
    np.testing.assert_allclose(separated["w"], [.5, .5], atol=1e-3)
    assert overlap["lo"] == 0 and overlap["hi"] < 1e-7
    d = replace(toy(), costs=np.array([2., 0.]), budget=.5)
    res = cutting(d)
    # For w_1 <= 1/4 the worst value w_1(1-w_1) peaks at the boundary.
    assert res.lo-1e-12 <= .1875 <= res.hi+1e-12
    assert abs(reference(d)["value"] - .1875) < 1e-8
    assert res.w[0] <= .25
    assert np.all(np.diff([t["upper"] for t in res.trace]) <= 0)
    assert np.all(np.diff([t["lower"] for t in res.trace]) >= 0)
    stopped = cutting(toy(), limit=1)
    assert stopped.reason == "iteration_limit" and stopped.hi-stopped.lo > 1e-6


@pytest.fixture(scope="module")
def data():
    case = make_case("small", 21, 6)
    h = build(case.inputs, 4)
    ds = h.gate("broad")[1]
    menu = actions(h.inputs)
    return case, h, ds, menu


@pytest.mark.parametrize("layout,budget", [("B", 1.8), ("B", 3.6), ("B", 8.),
                                             ("B", 15.6), ("BC", 3.6), ("ABC", 5.)])
def test_geometry_reference_and_rounding(data, layout, budget):
    case, h, ds, menu = data
    ids = roles(case.inputs)
    assert matching_witness(h, ds, menu, 60)["compatible"]
    sensors = tuple(ids["ABC".index(x)] for x in layout)
    d = make_design(h.trees, ds, menu, sensors, budget, 60)
    exact = lower_formula(layout, scale(4, 60), budget)
    sol = cutting(d)
    ref = reference(d)
    assert sol.lo-1e-11 <= exact <= sol.hi+1e-11
    assert sol.hi-sol.lo <= 1e-6
    assert abs(ref["value"] - exact) < 1e-7
    assert abs(ref["upper"] - exact) < 1e-7
    assert np.all(sol.counts == sol.trace[sol.best_iteration-1]["counts"])
    steps = round_plan(d, sol.counts, 48)
    assert steps.sum() == 48 and steps @ d.costs <= 48*budget+1e-10
    if layout == "B" and budget == 3.6:
        assert list(steps) == [0, 24, 24, 0]
        assert list(round_plan(d, point(d)[0], 48)) == [0, 48, 0, 0]
    # The tangent bound remains valid when stationarity is destroyed.
    z = Separator(d)(steps)
    bad = [np.ones_like(v) * 30. for v in z.vectors]
    lo, hi, _ = Checker(d).interval(steps, z.x, bad)
    assert lo <= z.hi and hi >= z.lo


def test_counterexamples_and_determinism(data):
    case, h, ds, menu = data
    ids = roles(case.inputs)
    assert truth_audit(case, h, h.gate("broad")[0])["truth_in_set"]
    hz = build(case.inputs, 0, model=h.model)
    dz = make_design(hz.trees, hz.gate("broad")[1], menu, ids, 3.6, 60)
    result = cutting(dz)
    assert result.lo == result.hi == 0.
    assert all(t["oracle_status"] == "coincident_witness" for t in result.trace)
    assert result.w[0] == 1.
    d = make_design(h.trees, ds, menu, ids[1:2], 3.6, 60)
    with pytest.raises(ValueError):
        check_counts(np.array([0, 0, 0, 48]), d.costs, 3.6)
    steps = np.array([0, 24, 24, 0])
    ac = physical(case, h, menu)
    assert all(check["ok"] for check in ac.checks)
    before = draw_factors(case, ids, 60, repeats=300)
    after = draw_factors(case, ids, 60, repeats=300)
    assert np.array_equal(before, after)
    assert not np.array_equal(before[0], before[1])
    z = Separator(d)(steps)
    row, scores = replay(h, ac, menu, ids, ids[1:2], steps, 60, before, z, 1)
    assert row["right"] + row["wrong"] + row["abstain"] == 300
    assert np.isfinite(scores).all()
    assert row["h1"] == (scores > 4.6).sum()
    assert row["h0"] == (scores < -4.6).sum()
    assert abs(row["distance"] - z.hi*48) < 1e-10
    # Changing only the truth label cannot change the signal or decision.
    rev, other = replay(h, ac, menu, ids, ids[1:2], steps, 60, before, z, -1)
    assert rev["right"] is None and rev["wrong"] is None
    assert np.array_equal(scores, other)
