"""Symmetry, lifted conic bounds and a controlled failure of projection."""
from fractions import Fraction

import numpy as np
import pytest

from multi.algebra import construct, family, mask, menu
from multi.orbits import conic_dual, exchange, reduce_design
from multi.perspective import challenge
from multi.solve import EPS, expand, solve
from stress import stress_case


@pytest.mark.parametrize("d,lead,active", [
    (3, 3, [0, 1]), (3, 6, [0, 1, 2]), (5, 3, [0, 2, 4]), (6, 7, range(6)),
    (6, 31, range(1, 6)), (8, 110, [1, 3, 4, 5, 7]), (12, 3595, [0, 1, 2, 3, 7, 8, 10])])
def test_reduced_game(d, lead, active):
    game = construct(family(d, lead), menu(d, active))
    table = reduce_design(d, lead, active)
    ids = table.verify(game)
    # Constant integer counts inside each orbit must give identical minima.
    for shift in (0, 1, 7):
        n = np.arange(len(table.actions), dtype=np.int64)+shift
        total = n*np.bincount(ids)
        assert game.minimum(n[ids])[0] == table.lower(total)[0]
    for b, k in [(36, 1), (80, 2)]:
        z = solve(game, b, k)
        red = exchange(table, b, k)
        dual = conic_dual(table, b, k)
        assert max(x["lower"] for x in [z, red, dual]) <= min(x["upper"] for x in [z, red, dual])
        assert max(z["gap"], red["gap"], dual["gap"]) <= EPS
        n = expand(table, dual["design"])
        table.feasible(n, b, k)
        assert table.lower(n)[0] >= Fraction(dual["lower"])
        assert table.upper(b, k, dual["witness"]) <= Fraction(dual["upper"])


def test_orbit_counts_do_not_grow_with_cardinality():
    for d in (16, 32, 64):
        lead = mask(range(d//2))
        r = reduce_design(d, lead, range(0, d, 2))
        assert r.A.shape == (19, 71)


def test_projection_requires_coverage():
    short = challenge(stress_case(192, 0, True), True)
    long = challenge(stress_case(3072, 0, True), True)
    for job in (short, long):
        assert job["truth"]["truth_in_set"]
        assert job["projection"]["lower"] <= 1/4 <= job["projection"]["upper"]
        assert job["full"]["gap"] < EPS
    assert short["full"]["lower"] <= .25 <= short["full"]["upper"]
    assert long["full"]["lower"] > .46 and long["trunk"]["lo_mohm"] > -2
