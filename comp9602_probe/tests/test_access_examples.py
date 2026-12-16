"""Worked examples for the constrained-reader study."""
from dataclasses import replace
from fractions import Fraction
from itertools import combinations
from math import ceil

import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.special import ndtr

from access.examples import factors, schedule, six
from access.lp import solve
from access.problem import design, aliases
from joint.proof import E, exact_values

ARGS = (12, 3595, [0, 1, 2, 3, 7, 8, 10])


def test_matched_six_home_controls():
    rows = six()
    assert rows["risks"]["flat_lower"] > .0875 and rows["risks"]["other"] < .031
    for key, plain, retuned in (("distance", 175.50, 138.67), ("midpoint", 167.06, 136.21),
                                ("joint", 168.31, 134.56)):
        assert round(rows[key]["mid"]["k_high"], 2) == plain
        assert round(rows[key]["k"]["k_high"], 2) == retuned


def test_limit_and_whole_schedules():
    lim = factors()
    assert abs(lim["reduction"]-.15029246764) < 1.e-9
    for r in (1, 2):
        cap = tuple(range(4, 4+r))
        task = design(*ARGS, limited=cap, cap=r, compress=False)
        p = task.panel
        # The universal rare-action score bounds give the same integer lower bound.
        floor = (lim["single"] if r == 1 else lim["double"])*48/r
        plan = schedule(ARGS, cap, floor)
        assert plan["k"] == ceil(floor) == (1562 if r == 1 else 1885)
        read = [p.actions[o] for o in plan["order"]]
        assert len(read) == 48 and sum(len(set(a.read) & set(cap)) for a in read) == r
        assert not aliases(task.groups, read)
        n = np.bincount(plan["order"], minlength=p.m)
        assert np.max(task.resources@n) <= 0
        cost = np.array([len(set(a.read) & set(cap)) for a in p.actions])
        group = [1]+[task.groups.index(3595 ^ (1 << j)) for j in cap]
        for i, j in combinations(group, 2):
            e = np.flatnonzero((p.graph.left == i) & (p.graph.right == j))[0]
            assert np.all(p.sa[e] <= (4 if i == 1 else 6)*cost)
        bias = np.array([float(Fraction(x)) for x in plan["offset"]])
        d = np.sqrt(float(E)*plan["k"]*np.array(exact_values(p, n), dtype=float))
        delta = bias[p.graph.left]-bias[p.graph.right]
        a = np.r_[d/2+delta/d, d/2-delta/d]
        risks = np.bincount(p.graph.arcs()[0], weights=ndtr(-a))
        assert max(risks) < .05
        np.testing.assert_allclose(risks, plan["risk_upper"], atol=2.e-10)


@pytest.mark.parametrize("k", [Fraction(1, 2), Fraction(1), Fraction(29, 17),
                                Fraction(7, 4), Fraction(2)])
def test_third_actuator_removes_transfer_reversal(k):
    # Counterfactual menu, not a claim about B's actual headroom.
    task = design(3, 3, range(3), 160, 1, compress=False)
    p = task.panel
    R = np.vstack((p.price-160, p.meters*k.denominator-k.numerator))
    task = replace(task, resources=R)
    kind = [(p.price == 36) & (p.meters == m) for m in (1, 2)]+[p.price == 156]
    unit = [Fraction(2, 9), Fraction(20, 27), Fraction(2, 3)]
    mix = [0, max(k-1, 0), min(k, 2-k)]
    n = np.zeros(p.m, np.int64)
    for flag, f, prob in zip(kind, unit, mix):
        assert exact_values(p, flag.astype(int)) == [f]*3+[3*f]*3
        n[flag] = 6*k.denominator*prob/sum(flag)
    n[0] = 6*k.denominator-n.sum()
    v = sum(a*b for a, b in zip(unit, mix))
    assert exact_values(p, n) == [v]*3+[3*v]*3 and max(R@n) == 0
    # The optimal center has three identical comparisons and the tips
    # each have one close comparison plus two at sqrt(3) times its length.
    from scipy.special import ndtri
    d = brentq(lambda z: ndtr(-ndtri(.05/3)-z)+2*ndtr(-np.sqrt(3)*z/2)-.05, 3, 5)
    truth = d*d/float(E*v)
    bnd = solve(task)["bounds"]
    assert bnd["lower"] <= truth <= bnd["upper"]
    assert bnd["gap"] < 3.e-6
