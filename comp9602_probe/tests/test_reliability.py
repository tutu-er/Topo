"""Finite Gaussian discrimination checks. These use no simulator or true-label data."""
from collections import Counter
from fractions import Fraction as F
from math import comb

import numpy as np
from scipy.special import ndtr

from multi.algebra import Action, G, proper
from multi.frontier import plan
from multi.schedules import schedule96
from multi.reliability import (array, ceiling, edge_distance, features, mean_scores, necessary,
                               occupancy, universal)
from multi.reliability_check import Q, S, UNIT, cdf, prove, size_terms


def test_two_gaussian_laws_recover_binary_limit():
    dist = array([(1, F(0)), (1, F(5, 3))])
    for k in (1, 60, 600):
        assert abs(ceiling(k, dist)-ndtr(np.sqrt(G(k)*5/6))) < 1.e-13
    assert abs(occupancy(.25, 60, array([(4, F(0))]))-1) < 1.e-14


def test_average_by_group_size_in_original_coordinates():
    actions = [Action(0, l, tuple(range(2, 2+m))) for l in (-1, 1) for m in (1, 2)]
    for r in range(2, 12):
        out = []
        a = F(comb(r, 2), 66)
        for op in actions:
            rows = Counter(op.code(s) for s in proper(12) if s.bit_count() == r)
            value = F(0)
            for sig, n in rows.items():
                h = [x-a*op.single for x in sig]
                value += n*2*(sum(x*x for x in h)-sum(h)**2/(len(h)+1))
            out.append(value/comb(12, r))
        assert tuple(out) == mean_scores(r)
    assert universal(True) == size_terms(True)
    assert universal(False) == size_terms(False)


def test_integral_improvement_and_attainment_on_two_lateral_family():
    for x in range(49):
        for y in range(49-x):
            diff = edge_distance(x+2*y)-(F(4*(x+y), 3)-F(x*x, 144))
            assert diff == F(y*(48-x-y), 36) >= 0
    for a in range(49):
        for b in range(49-a):
            if 36*a+156*b <= 1728:
                assert 2*a+8*b <= 96
    # The original endpoint construction balances pair hits exactly.
    # A different plan in the sweep attains the same worst distance.
    z, w, b, c = features(schedule96(range(11)))
    counts = Counter(F(int(v), 3*c) for v, s in zip((z*z)@w*c-b*b, proper(12)) if s.bit_count() == 2)
    assert counts == {edge_distance(1): 36, edge_distance(2): 30}
    z, w, b, c = features(plan(96))
    sweep = Counter(F(int(v), 3*c) for v, s in zip((z*z)@w*c-b*b, proper(12)) if s.bit_count() == 2)
    assert sweep == {edge_distance(1): 42, edge_distance(2): 20,
                     edge_distance(3): 2, edge_distance(4): 2}
    assert min(sweep) == min(counts)


def test_analytic_uniform_relaxation():
    # The x-axis is total normalized score. Every type lies below P2 per CNY.
    for r in range(2, 12):
        p1, p2, t1, t2 = mean_scores(r)
        assert p1 < p2 and max(t1, t2)*36 < p2*156
    for discrete, k in [(False, 2320), (True, 3119)]:
        info = necessary(array(universal(discrete)))
        assert info["necessary_K95"] == k
        assert info["previous_mass"] > 1 > info["current_mass"]
    assert occupancy(.0452, 60, array(universal(False))) > 1.002
    assert occupancy(.0439, 60, array(universal(True))) > 1.0001


def test_normal_cdf_enclosure_and_symmetric_inputs():
    assert abs(float(UNIT)*60-G()) < 1.e-15
    assert cdf(0) == (S//2, S//2)
    for z in [1, Q//10, Q, 2*Q, 8*Q-1, 8*Q, 10*Q]:
        a, b = cdf(z)
        assert 0 < a <= b <= S and cdf(-z) == (S-b, S-a)
        assert abs(ndtr(z/Q)-a/S) < 2.e-15
    assert prove(".0439", 60, size_terms(True))["minimum"] > 1.00013
    assert prove(".95", 3118, size_terms(True))["minimum"] > 1.00005


def test_joint_reference_is_feasible_for_every_positive_plan():
    for s in range(61, 97):
        z, w, b, c = features(plan(s))
        assert c > 0 and b.min() == 0 and b.max() <= c
        assert np.count_nonzero((z*z)@w*c == b*b) == 1
