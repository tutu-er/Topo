"""Regression and falsification examples for the multi-candidate game."""
from fractions import Fraction
from itertools import combinations_with_replacement, product
import math

import numpy as np
import pytest

from multi.algebra import (Action, G, IDLE, construct, mask, menu, precision,
                           proper, symmetric_coefficients, symmetric_value)
from multi.reference import reference
from multi.schedules import (balanced, cat, impossible_by_count, nearest,
                             schedule61, schedule96, signature_check)
from multi.solve import EPS, WEIGHT, compact, design_grid, expand, solve, upper


def test_minimax_needs_mixed_rival():
    g = construct(proper(3), menu(3, range(3), max_read=1, transfers=False))
    z = solve(g, 36, 1)
    assert z["lower"] <= 2/9 <= z["upper"] and z["gap"] <= EPS
    assert abs(reference(g, 36, 1)["value"]-2/9) < EPS
    # Each of the three binary flat vs edge games instead reaches 1/4.
    rival = [solve(construct([0, s], g.actions), 36, 1) for s in g.groups[1:]]
    assert all(x["lower"] <= .25 <= x["upper"] for x in rival)
    assert min(x["lower"] for x in rival) > z["upper"]
    assert len({p for p, _, _ in z["witness"]["mix"]}) >= 3


def test_missing_pair_and_no_pulses():
    g = construct(proper(5), menu(5, [0, 1, 2]))
    z = solve(g, 156, 2)
    assert z["upper"] == z["lower"] == 0
    # The no-pulse face includes all-transfer schedules, not just idle.
    h = construct([0, mask([0, 2])], [IDLE, Action(0, 1, (2,))])
    assert h.minimum(np.array([0, 1]))[0] == 1
    assert abs(solve(h, 156, 1)["lower"]-1.) < EPS
    assert abs(reference(h, 156, 1)["value"]-1.) < EPS


def test_separation_compared_with_direct_responses():
    from scipy.optimize import lsq_linear
    rng = np.random.default_rng(9602)
    g = construct(proper(5), menu(5, range(5)))
    for _ in range(3):
        n = rng.integers(3, size=len(g.actions))
        target, delta = g.distance(n)
        for ix in rng.choice(len(g.pairs), 24, replace=False):
            s, t = g.pairs[ix]
            blocks = []
            for i in np.flatnonzero(n):
                a = g.actions[i]
                m = len(a.read)
                if not m:
                    continue
                H = np.column_stack([g.bits[s, i, :m], -g.bits[t, i, :m],
                                     np.full(m, a.single)])
                L = np.linalg.cholesky(precision(m)/3)
                blocks.append(math.sqrt(n[i]/sum(n))*L.T@H)
            J = np.vstack(blocks)
            x = lsq_linear(J, np.zeros(len(J)), ([1, 1, -4], [4, 4, 4]), method="bvls")
            assert x.success
            assert abs(2*x.cost-target[ix]) < 2e-10
            assert abs(np.linalg.norm(J@[1, 1, delta[ix]])**2-target[ix]) < 2e-10


def test_exact_trace_and_bad_mass():
    g = construct(proper(3), menu(3, [0, 2]))
    z = solve(g, 36, 1)
    assert z["reason"] == "absolute_gap" and z["iterations"] > 1
    assert z["lower"] <= 53/138 <= z["upper"]
    prev = math.inf
    for row in z["trace"]:
        x = expand(g, row["design"])
        g.feasible(x, 36, 1)
        assert Fraction(row["lp_upper"]) >= upper(g, 36, 1, row["witness"]) >= Fraction(53, 138)
        assert g.minimum(x)[0] >= Fraction(row["candidate"])
        assert prev >= row["gap"]
        prev = row["gap"]
    z["witness"]["mix"][0][2] += 1
    with pytest.raises(ValueError):
        upper(g, 36, 1, z["witness"])
    assert solve(g, 36, 1, limit=1)["reason"] == "iteration_limit"
    assert abs(G()-0.15589891564) < 1e-9


@pytest.mark.parametrize("b,k", [(18, 1), (36, 1), (80, 2), (156, 2)])
def test_closed_form(b, k):
    d = 5
    game = construct(proper(d), menu(d, range(d)))
    theory, pulse, transfer = symmetric_value(d, b, k)
    z = solve(game, b, k)
    assert z["gap"] <= EPS and z["lower"] <= float(theory) <= z["upper"]
    assert 36*pulse+156*transfer <= b and 2*(pulse+transfer) <= k
    assert abs(reference(game, b, k)["value"]-float(theory)) < EPS


def test_dimension_assumption_is_necessary():
    g = construct(proper(4), menu(4, range(4)))
    n = np.zeros(len(g.actions), np.int64)
    n[cat(g)[-1]] = 1
    assert g.minimum(n)[0] == Fraction(2, 3) < Fraction(16, 3*6)
    with pytest.raises(ValueError):
        symmetric_coefficients(4, 2, True)


def test_rounding_and_budget_repair():
    g = construct(proper(3), menu(3, [0, 2]))
    for b, k in product([18, 36, 80], [1, 2]):
        n = expand(g, solve(g, b, k)["design"])
        for x in [n, balanced(g, b, k)]:
            assert np.array_equal(expand(g, compact(x)), x)
            counts = nearest(g, x, b, k, N=5)
            def error(c):
                return sum((int(a)*WEIGHT-5*int(v))**2 for a, v in zip(c, x))
            scores = []
            for ids in combinations_with_replacement(range(len(n)), 5):
                y = np.bincount(ids, minlength=len(n))
                if y@g.price <= b*5 and y@g.meters <= k*5:
                    scores.append(error(y))
            assert error(counts) == min(scores)
    x = np.ones(len(g.price))/len(g.price)
    g.feasible(design_grid(g, x, 1, 1), 1, 1)


@pytest.mark.parametrize("plan,slots,cost,dist",
                         [(schedule61, 61, 1716, "25/1236"), (schedule96, 96, 1728, "191/6912")])
def test_all_proper_groups(plan, slots, cost, dist):
    assert impossible_by_count(12, 60, 1728) and not impossible_by_count(12, 61, 1728)
    for i in range(13):
        active = sorted(set(range(12))-{i})
        script = plan(active)
        assert len(script) == 48 and sum(s.price for s in script) == cost
        assert sum(len(s.read) for s in script) == slots
        assert set(script) <= set(menu(12, active))
    result = signature_check(12, script)
    assert result["positive"] == result["pairs"] == 8333403
    assert result["distinct"] == result["groups"] == 4083
    assert result["fraction"] == dist
