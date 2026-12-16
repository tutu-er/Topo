"""Unit checks of meter pairing away from the original two additions."""
from fractions import Fraction
from itertools import combinations
from math import ceil

import numpy as np
import pytest
from scipy.special import ndtr

from access.examples import factors
from access.pairing import SETTINGS, edit_bound, limit, whole
from access.problem import design
from joint.panel import explicit
from joint.proof import E, exact_values, Q
from multi.algebra import Action, IDLE

ARGS = (12, 3595, [0, 1, 2, 3, 7, 8, 10])


@pytest.mark.parametrize("r", [2, 3, 4, 5, 8])
def test_same_sign_rule_improves_all_tip_distances(r):
    # General constructions. 0 and 2 are actuators, 1 is an ordinary observer.
    arms = tuple(range(3, r+3))
    for s in (3, 3+sum(1 << j for j in arms)):
        labels = [s]+[s ^ (1 << j) for j in arms]
        pairs = list(combinations(arms, 2))
        a = [Action(0, 2, t) for t in pairs]
        panel = explicit(labels, [IDLE, *a])
        f = exact_values(panel, [0]+[1]*len(pairs))
        assert f[:r] == [Fraction(8, 3*r)]*r
        assert f[r:] == [f[0]*(2+Fraction(1, r-1))]*len(pairs)
        # Per reading, no action buys larger average center or tip scores.
        for obs in [(arms[0],), (1, arms[0]), *pairs]:
            paid = len(set(arms).intersection(obs))
            assert sum(edit_bound(s, j, None, obs) for j in arms) <= 4*paid
            assert sum(edit_bound(s, j, k, obs) for j, k in pairs) <= (4*r-2)*paid
    v = limit(r)
    assert abs(ndtr(v["v"]-v["d"])+(r-1)*ndtr(-v["d"]*v["ratio"]/2)-.05) < 1.e-11
    assert 0 < v["joint"] < v["mid"]
    if r == 2:
        np.testing.assert_allclose(v["joint"], factors()["double"], atol=1.e-9)


def test_opposite_sign_changes_pairing_direction():
    s = ARGS[1]
    for i, j, paired in [(4, 5, 12), (4, 9, 4)]:
        assert edit_bound(s, i, j, (i, j)) == paired
        assert sum(edit_bound(s, i, j, read) for read in [(i, 6), (j, 6)]) == 8
    assert limit(2, True)["joint"] > limit(2)["joint"]
    with pytest.raises(ValueError):
        limit(3, True)


@pytest.mark.parametrize("arms,forced,k", [((4, 9), False, 1928), ((4, 9), True, 2218),
                                           ((4, 5, 6), False, 2109)])
def test_integer_pairing_on_original_labels(arms, forced, k):
    pairs = (arms,) if forced else SETTINGS[arms]
    w = whole(ARGS, arms, pairs)
    assert ceil(w["ideal"]["k_low"]) == ceil(w["full"]["k_high"]) == w["k"] == k
    task = design(*ARGS, limited=arms, cap=len(arms), compress=False)
    p = task.panel
    n = np.bincount(w["order"], minlength=p.m)
    a = np.array(w["margins"])/Q
    d = np.sqrt(float(E)*k*np.asarray(exact_values(p, n), float))
    assert len(w["order"]) == 48 and max(task.resources@n) <= 0
    assert max(np.bincount(p.graph.arcs()[0], weights=ndtr(-a))) <= .05
    assert min(d-a.reshape(2, -1).sum(0)) >= 0
    if len(arms) == 3:
        assert ceil(48*limit(3)["joint"]/3) == 2084 < k
