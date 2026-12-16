"""Visibility, symmetry and primal/dual checks using three to twelve laterals."""
from copy import deepcopy
from itertools import combinations
import math

import numpy as np
import pytest
from scipy.special import ndtri

from access.bounds import verify
from access.lp import E, solve
from access.problem import Design, aliases, check_expansion, design
from joint.panel import explicit
from joint.proof import exact_values
from multi.algebra import IDLE, Action, members, menu, proper


def test_all_unrestricted_actuator_subsets():
    checks = 0
    for d in range(3, 7):
        groups = proper(d)
        for bits in range(1 << d):
            classes = aliases(groups, menu(d, members(bits, d)))
            blind = [s for s in groups if s & bits == 0]
            # With no active lateral the all-lateral mask is also passive,
            # but it is a trunk change and excluded from the candidate list.
            r = d-bits.bit_count()
            assert len(blind) == 2**r-r-int(bits == 0)
            assert classes == ([blind] if len(blind) > 1 else [])
            checks += 1
    assert checks == 120


def test_anchor_shift_and_sparse_menu():
    # Every pulse yields one under AC, exactly absorbed by a different trunk.
    p = design(3, 3, (0, 2), limited=[1], cap=0)
    assert aliases(p.groups, p.panel.actions) == [[0, 3, 5, 6]]
    with pytest.raises(ValueError, match="indistinguishable"):
        solve(p)
    groups = proper(4)
    for seed in range(6):
        rng = np.random.default_rng(seed)
        act = [a for a in menu(4, [0, 2, 3]) if a == IDLE or rng.random() < .15]
        collided = {tuple(q) for group in aliases(groups, act) for q in combinations(group, 2)}
        tab = explicit(groups, act)
        actual = {tuple(pair) for pair, f in zip(tab.edge_masks, exact_values(tab, [1]*tab.m)) if not f}
        assert actual == collided


@pytest.mark.parametrize("eps", [.01, .05, .10])
def test_binary_control(eps):
    p = explicit([0, 3], [IDLE, Action(0, 2, (1,))])
    task = Design(p, np.array([p.price-156, p.meters-1]), (0, 3),
                  np.zeros(1, int), np.zeros(1, int), ())
    true = 4*ndtri(eps)**2/E
    for mid in [False, True]:
        r = solve(task, eps, mid)
        assert r["bounds"]["lower"] <= true <= r["bounds"]["upper"]
        assert r["bounds"]["gap"] < 3.e-6


def test_price_and_retained_risk_comparisons():
    task = design(3, 3, [0, 2])
    r = solve(task)
    ref = 134.55873235508
    assert r["bounds"]["lower"] <= ref <= r["bounds"]["upper"]
    assert verify(task, r["proof"]) == r["bounds"]
    plain = solve(task, midpoint=True)
    assert plain["bounds"]["lower"] <= 167.0569121965 <= plain["bounds"]["upper"]
    bad = deepcopy(r["proof"])
    bad["plan"]["margins"][0] = 1
    with pytest.raises(ValueError, match="risk"):
        verify(task, bad)
    bad = deepcopy(r["proof"])
    bad["weights"]["pairs"][0][-1] *= -1
    with pytest.raises(ValueError, match="cut"):
        verify(task, bad)
    # A single round is not a proof of convergence.
    short = solve(task, limit=1)
    assert short["reason"] == "round limit"
    assert short["bounds"]["lower"] <= ref <= short["bounds"]["upper"]


def test_asymmetric_meter_access_with_and_without_compression():
    # Four actuators, five laterals. Restrict one passive reporter separately.
    args = (5, 7, (0, 1, 2, 3), 80, 1, (4,), 6)
    tasks = [design(*args, compress=t) for t in [True, False]]
    assert tasks[0].panel.m < tasks[1].panel.m
    for task in tasks:
        check_expansion(task)
    for mid in (False, True):
        bounds = [solve(s, midpoint=mid)["bounds"] for s in tasks]
        assert max(b["lower"] for b in bounds) <= min(b["upper"] for b in bounds)
        assert max(b["gap"] for b in bounds) <= 3.e-6


def test_two_lost_reporters():
    args = (12, 3595, [0, 1, 2, 3, 7, 8, 10])
    for j in range(1, 3):
        p = design(*args, limited=range(4, 4+j), cap=0)
        assert aliases(p.groups, p.panel.actions) == [[3595, 3611, 3627][:1+j]]
        t = design(*args, limited=range(4, 4+j), cap=j)
        g = check_expansion(t)
        assert len(g.actions) == 1618 and t.panel.m == 95
        x = solve(t)
        a = t.margins(x["proof"]["plan"]["margins"])
        assert len(a) == 182 and x["bounds"]["risk"] <= .05
        assert math.ceil(x["bounds"]["lower"]) == (1562 if j == 1 else 1885)
