from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import comb

import numpy as np
import pytest

from contrast.design import counts, price, six, twelve, separation, CP, CT, integer_bound, lossless
from contrast.proof import (alias, check_alias, check_lift, direct_lp, menu, proper,
                            signatures, distinct_after_deletion)
from contrast.risk import FAST, SLOW, assess, neighbours, scales, tail, no_loss


def test_units_and_six_homes():
    rows = six()
    g = signatures(3, rows)
    np.testing.assert_array_equal(g[:, :2], [[0, 0], [1, 0], [-1, 1], [0, -1]])
    assert counts(rows) == (4, 0, F(72, 5))
    assert distinct_after_deletion(g) == [4]*4
    assert distinct_after_deletion(signatures(3, six(range(3)))) == [4]*3
    assert len(list(menu(3, [0, 2]))) == 2
    with pytest.raises(ValueError):
        six([1])
    assert scales()["binary_floor"] == 2083
    assert tail(SLOW)[0] > F(1, 20) > tail(FAST)[1]


def test_tariff_and_inverse():
    assert price(12, 38) is None
    assert price(12, 39) == (12, 27, F("464.4"))
    assert price(12, 48) == (30, 18, F("388.8"))
    assert price(12, 49) == (32, 17, F("380.4"))
    assert price(12, 85) == (66, 0, F("237.6"))
    assert price(12, 48, 3) is None
    assert separation(12, 48, 384) == F(328, 165)
    assert separation(12, 48, 2000) == F(32, 13)
    for d in range(4, 18):
        for h in (F(1, 3), 1, 2, 3):
            for n in (1, 7, 48, 64, 150, 417):
                ans = price(d, n, h)
                if ans is None:
                    assert separation(d, n, CT*n) < h
                else:
                    p, t, c = ans
                    assert p+t <= n and p*CP+t*CT == c and separation(d, n, c) == h
                    assert separation(d, n, c-F(1, 10000)) < h
    with pytest.raises(ValueError):
        price(3, 4)


@pytest.mark.parametrize("d", range(4, 9))
def test_uniform_mix_lower_bounds(d):
    groups = proper(d)
    rows = list(menu(d, range(d)))
    g = signatures(d, rows)
    m, n = comb(d, 2), d*comb(d-1, 2)
    for i, s in enumerate(groups):
        # Every pulse or transfer is counted once per commanded orientation.
        x = g[i+1:] != g[i]
        p, t = x[:, :n].sum(1), x[:, n:].sum(1)
        union = np.asarray([(s | u).bit_count() for u in groups[i+1:]], dtype=int)
        assert np.all(m*p >= union*n)
        assert np.all((union >= d-1) | (m*t >= 4*(len(rows)-n)))
        assert np.all((t == 0) | (m*t >= 4*(len(rows)-n)))
        # The two binding populations give equality for this allocation.
        if s == 0:
            assert np.all(m*p[union == 2] == 2*n)
            assert np.all(m*t[union == 2] == 4*(len(rows)-n))
            assert np.all(d*p[union == d-1] == 2*n)
            assert np.all(t[union == d-1] == 0)


def test_signed_not_absolute():
    g = signatures(3, six())
    assert g[1, 0]-g[2, 0] == 2
    for v, w in combinations(range(-1, 2), 2):
        for a in (1., 1.1, 3.):
            for b in (1., 2., 4.):
                assert abs(a*v-b*w) >= abs(v-w)
                assert v*(v-w) >= 0 and w*(w-v) >= 0


@pytest.mark.parametrize("metric", ["hit", "sq"])
def test_full_lp(metric):
    for d, n in [(4, 4), (4, 5), (5, 9), (6, 11)]:
        r = direct_lp(d, n, 2, metric)
        x = price(d, n)
        if x is None:
            assert r["status"] == 2
        else:
            assert abs(r["cost"]-float(x[2])) < 1.e-8 and r["violation"] < 1.e-8


def test_integer_plans():
    for active in (range(12), range(1, 12)):
        for n in range(39, 69):
            rows = twelve(n, active)
            assert counts(rows) == price(12, n)
            assert set(rows) <= set(menu(12, active))
        for n in (39, 48, 66):
            check_lift(12, twelve(n, active), active)
        a = assess(signatures(12, twelve(39, active)))
        assert a["max_near"] == 8 and a["upper"] < .04 and a["first_pass"] == 7017
    for k in range(12):
        active = [j for j in range(12) if j != k]
        assert set(twelve(39, active)) <= set(menu(12, active))
    for n in (39, 48):
        assert check_alias(n)["distinct"] < 4083
        with pytest.raises(ValueError):
            neighbours(signatures(12, alias(n)))
    with pytest.raises(ValueError):
        twelve(38)
    with pytest.raises(ValueError):
        twelve(48, range(10))
    g = signatures(12, list(menu(12, range(10))), [0, (1 << 10)+(1 << 11)])
    assert not np.any(g)


def test_neighbour_counter():
    for a in (range(3), [0, 2]):
        g = signatures(3, six(a))
        hist = neighbours(g)
        for i, k in np.ndindex(hist.shape):
            d = np.count_nonzero(np.delete(g != g[i], k, axis=1), axis=1)
            assert hist[i, k] == sum(d == 1)


def test_cut_by_exhaustion():
    # Every four-lateral multiset of <=4 actions, including repeated rows.
    rows = list(menu(4, range(4)))
    g = signatures(4, rows)
    small = [i for i, s in enumerate(proper(4)) if s.bit_count() == 2]
    best = F(100)
    for k in range(1, 5):
        for cols in combinations_with_replacement(range(len(rows)), k):
            words = g[:, cols]
            key = (words+1)@(3**np.arange(k))
            if len(set(key)) != len(key):
                continue
            p, t, cost = counts([rows[j] for j in cols])
            exposures = words[small] != 0
            assert max(exposures[exposures.sum(1) == 1].sum(0)) <= 1
            assert 3*p+5*t >= 12
            best = min(best, cost)
    assert best == integer_bound(4, 4, 0)[-1] == F("14.4")


def test_strengthened_plan_and_risk():
    assert counts(six(losses=0)) == (2, 0, F("7.2"))
    assert price(12, 48, 1) == (33, 0, F("118.8"))
    assert integer_bound(12, 48, 0) == (44, 0, F("158.4"))
    assert integer_bound(12, 48, 1)[2]-integer_bound(12, 48, 0)[2] == F("230.4")
    for a in (range(12), range(1, 12)):
        rows = lossless(a)
        assert set(rows) <= set(menu(12, a)) and counts(rows) == integer_bound(12, 48, 0)
        r = no_loss(signatures(12, rows))
        assert r["max_one"] == 44 and r["max_two"] == 55 and .0496 < r["upper"] < .04961
    with pytest.raises(ValueError):
        lossless(range(10))
    assert integer_bound(4, 3, 0) is None
    assert abs(direct_lp(6, 9, 1, cut=True)["cost"]-float(integer_bound(6, 9, 0)[2])) < 1e-7
