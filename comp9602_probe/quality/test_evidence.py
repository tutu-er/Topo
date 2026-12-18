"""Check baselines, lower bounds, history cones and paired simulation accounting."""

from fractions import Fraction as Q
import json

import numpy as np
import pytest

from silent.history import audit, data
from silent.decision_check import check_rules
from .comparisons import controls, balanced, best_balanced
from .evidence import certify, unequal, common_atom
from .model import Game, solve
from .policy import Plan
from .reference import masks, pairs, full_sdp, worst, history_refit
from .replay import SOURCE, simulate, RUNS


@pytest.mark.parametrize("k,cap", [(2, 1), (2, 3), (4, 2), (4, 3), (4, 4), (6, 2)])
def test_base_controls_and_pair_upper_bound(k, cap):
    g = Game.with_cap(k, cap)
    options = controls(g)
    for name, line in options.items():
        gap = worst(line["probe"], masks(g), g.n, k)
        np.testing.assert_allclose(line["gain"], gap, atol=2e-12, rtol=0)
    r, lo, hi = best_balanced(g)
    assert lo == balanced(g, r)[0] and hi - lo <= Q(1, 10**12)
    assert all(balanced(g, Q(i, 200))[0] <= hi for i in range(201))
    if k == 2:
        s = solve(g)
        assert s.last.lower <= hi and lo <= s.last.upper


@pytest.mark.parametrize("k,n,cap", [(2, 1, 3), (4, 1, 3), (6, 3, 2), (8, 2, 4)])
def test_harmonic_lower_bound_for_arbitrary_input(k, n, cap):
    g = Game.with_cap(k, cap, n)
    flags = masks(g)
    t = Plan.tagged(solve(g), alpha=0.2, sigma=0.37)
    b = Plan.untagged(g, alpha=0.2, sigma=0.37)
    w0, w1 = flags[0], flags[-1]
    certify(t, w0, w0, alpha=0.2)
    certify(b, w0, w1, alpha=0.2)
    both = unequal(g, b, w0)
    assert abs(both["common_masses"][0] - both["common_masses"][1]) > 1e-5
    rng = np.random.default_rng(209)
    for columns in (1, 2, k + 2):
        u = rng.normal(size=(k, columns))
        u *= np.sqrt(b.energy) / np.linalg.norm(u)
        bound = common_atom(u, b.decode().fit, w0, w1, n, b.sigma)
        np.testing.assert_allclose(bound["risk"], 0.2, atol=1e-12, rtol=0)


@pytest.mark.parametrize("h", [6, 10])
def test_primal_reference_and_historical_domains(h):
    case = data(h)
    a = audit(case)
    assert min(a["minimum_slacks"]) > 0 and a["zero_floor_slack"] > 0
    g = Game.with_cap(len(case["inside"]), 3)
    flags = masks(g)
    for plan in (Plan.tagged(solve(g)), Plan.untagged(g)):
        patterns = pairs(flags) if plan.blind else flags
        bound = full_sdp(patterns, g.n)
        assert abs(bound["value"] - 16 / plan.energy) < 2e-7
        assert bound["trace_error"] < 1e-7 and bound["min_eigenvalue"] > -1e-7
        unit = plan.inputs / np.sqrt(plan.energy)
        w = np.full(g.k, 1 / float(g.variance())) if plan.blind else flags[0]
        raw = history_refit(case, unit, w)
        assert abs(raw["value"] - 16 / plan.energy) < 2e-7


def test_decisions_and_pair_counts():
    check_rules()
    raw = json.loads(SOURCE.read_text(encoding="utf8"))
    rows = simulate(raw)
    assert len(rows) == 24
    lookup = {(r["homes"], r["label"]): r for r in rows if r["method"] == "tagged"}
    for r in rows:
        tag = lookup[(r["homes"], r["label"])]
        assert r["n"] == RUNS * r["masks"] == r["right"] + r["wrong"]
        assert r["wrong"] - tag["wrong"] == r["method_only"] - r["tagged_only"]
        assert 0 <= float(r["paired_count_variance"]) <= r["n"]
        assert r["realized_energy"] == tag["realized_energy"]
        assert r["history_truth"] and r["passed"] == r["checks"]
    assert sum(r["passed"] for r in rows) == 144
