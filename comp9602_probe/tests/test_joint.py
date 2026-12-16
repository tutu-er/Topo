"""Independent small instances, solver witnesses, and two adverse cases."""
from fractions import Fraction as F
from math import comb, exp, lcm, pi, sqrt

import numpy as np
import pytest
from scipy.special import ndtri

from multi.algebra import G, construct, menu, proper
from joint.balance import Decisions, SCALE, units
from joint.design import optimize
from joint.face import bound
from joint.panel import Graph, full, independent_check, local
from joint.proof import E, Q, S, exact_values, fixed, normal, primal, quantile, verify, witness
from joint.reference import lifted


@pytest.mark.parametrize("d,lead,active", [(3, 3, [0, 2]), (6, 7, [0, 1, 4]),
                                           (12, 3595, [0, 1, 2, 3, 7, 8, 10])])
def test_multiplicities_and_path_coefficients(d, lead, active):
    p = local(d, lead, active)
    independent_check(p, d, lead, active)
    g = local(d, lead, active, False)
    independent_check(g, d, lead, active)
    w = np.random.default_rng(700+d).dirichlet(np.ones(p.m))
    np.testing.assert_allclose(p.aggregate(p.expand(w)), w, atol=1.e-14)
    f, rows, delta = p.project(w)
    full_f = g.project(p.expand(w))[0]
    np.testing.assert_allclose(np.sort(full_f), np.sort(np.repeat(f, p.graph.count)), atol=1.e-13)
    for mode in ("plain", "joint", "stars"):
        r = Decisions(p.graph).optimize(f, mode)
        q = Decisions(g.graph).optimize(full_f, mode)
        assert abs(r.rate/q.rate-1) < 1e-8


@pytest.mark.parametrize("d,active", [(5, range(4)), (6, range(6)), (6, [1, 3, 4, 5])])
def test_full_count_without_full_matrix(d, active):
    p = full(d, active)
    h = proper(d)
    assert p.graph.H == 2**d-d-1 and sum(p.graph.count) == comb(len(h), 2)
    original = construct(h, menu(d, active))
    # Game.distance expects exact integer counts. Clear every action
    # class denominator before invoking this independent implementation.
    n = np.random.default_rng(2*d).integers(1, 50, p.m)*lcm(*map(int, p.mult))
    f = p.project(n/n.sum())[0]
    direct = original.distance((n//p.mult)[p.cols])[0]
    np.testing.assert_allclose(np.sort(direct), np.sort(np.repeat(f, p.graph.count)), atol=1e-12)
    if len(active) == d-2:
        assert min(f) == 0.


def test_binary_closed_form_and_collinear_thresholds():
    # Two hypotheses and one Gaussian coordinate have exact optimum
    # sqrt(K SCALE F) = 2u. No approximation gap on a single edge.
    u, v = -ndtri(.05), -ndtri(.025)
    g = Graph(np.ones(2, int), np.array([0]), np.array([1]), np.ones(1, int)).check()
    for mode in ("plain", "joint", "stars"):
        r = Decisions(g).optimize([.375], mode)
        assert abs(units(.05)/r.rate - 4*u**2/(.375*SCALE)) < 1.e-8
    # Three means -1,0,1 with two adjacent comparisons. These two
    # errors are disjoint for the middle hypothesis.
    path = Graph(np.ones(3, int), np.array([0, 1]), np.array([1, 2]), np.ones(2, int)).check(False)
    q = Decisions(path).optimize([1., 1.])
    assert abs(q.s-1/(u+v)) < 1.e-10
    np.testing.assert_allclose(q.margin, [u, v, v, u], atol=1.e-9)


def test_projection_common_representatives():
    p = local(6, 7, [0, 1, 3, 5], False)
    game = construct([0, 7]+[7 ^ (1 << i) for i in range(6)], p.actions)
    w = np.random.default_rng(721).dirichlet(np.ones(p.m))
    f = p.project(w)[0]
    trunk = p.C @ w
    factor = np.array([2*a.single/(1+len(a.read)) for a in p.actions])
    lev = (game.bits.sum(2)*factor) @ w/trunk
    assert 0 <= min(lev) and max(lev) <= 1
    fit = np.column_stack((4.5-lev, np.ones(len(lev))))
    np.testing.assert_allclose(game.fit_scores(fit) @ w, f, atol=1.e-13)
    # All transfers, no trunk denominator.
    w = (p.price == 156).astype(float)
    w /= w.sum()
    np.testing.assert_allclose(p.project(w)[0], p.A @ w)


def test_supporting_prices_are_global_and_tight():
    p = local(7, 7, [0, 1, 3, 4, 5])
    gen = np.random.default_rng(717)
    for mode in ("joint", "plain", "stars"):
        d = Decisions(p.graph)
        f, rows, _ = p.project(gen.dirichlet(np.ones(p.m)))
        test = d.optimize(f, mode)
        assert abs(test.support@f/test.rate-1) < 2e-8
        assert min(test.support) >= 0. and sum(test.support) <= 1+1e-8
        if mode == "joint":
            np.testing.assert_allclose(test.risk, .05, atol=2e-8)
            a = test.margin
            i, j = p.graph.left, p.graph.right
            logratio = np.log(test.mass[i]/test.mass[j])
            np.testing.assert_allclose(.5*(a[:len(i)]**2-a[len(i):]**2), logratio, atol=1e-9)
        for _ in range(5):
            x = gen.dirichlet(np.ones(p.m))
            q = d.optimize(p.project(x)[0], mode)
            assert q.rate <= test.support @ rows @ x+1e-10


def test_interval_oracles():
    assert abs(float(E)-96*G(1)) < 1.e-15
    for eps in (.05, .1, .01):
        a, b = quantile(eps)
        assert float(a) < -ndtri(eps) < float(b)
    for z in (0, Q, 3*Q, 76789, 7*Q, 8*Q, 13*Q):
        lo, hi, a, b = normal(z)
        assert 0 <= lo <= hi <= S//2 and 0 <= a <= b <= S
        ref = exp(-.5*(z/Q)**2)/sqrt(2*pi)
        assert a/S-1e-16 <= ref <= b/S+1e-16


def test_small_certificate_and_independent_conic_reference():
    p = local(3, 3, [0, 2])
    baseline = optimize(p, 36, 2, mode="distance")
    assert min(exact_values(p, witness(baseline)["n"])) == F(7, 12)
    lower, middle, upper = [optimize(p, 36, 2, mode=x, initial=baseline)
                            for x in ("stars", "joint", "plain")]
    z = [verify(p, 36, 2, .05, t["mode"], witness(t)) for t in (lower, middle, upper)]
    assert z[0]["k_high"] < z[1]["k_low"] < z[1]["k_high"] < z[2]["k_low"]
    assert abs(z[1]["k_high"]-91.16403) < 1.e-4
    ref = lifted(p, 36, 2)
    assert abs(ref["nominal"]/z[1]["k_high"]-1) < 3.e-6
    saved = witness(middle)
    saved["dual"]["mixture"][0][0] += 1
    with pytest.raises(ValueError, match="dual"):
        verify(p, 36, 2, .05, middle["mode"], saved)
    reject = witness(middle)
    reject["z"][0] = 1
    with pytest.raises(ValueError, match="risk"):
        verify(p, 36, 2, .05, middle["mode"], reject)


def test_reoptimization_improves_on_the_entire_distance_face():
    p = local(12, 3595, [0, 1, 2, 3, 7, 8, 10])
    a = optimize(p, 36, 2, mode="distance", tol=2e-7)
    j = optimize(p, 36, 2, initial=a, tol=5e-5)
    z = verify(p, 36, 2, .05, "joint", witness(j))
    _, face, _ = bound(p, 36, 2, .05, a, j)
    same = fixed(p, witness(a)["n"])[0]
    assert z["k_high"] < 281.1 < 286.4 < face["k_low"] < same["k_high"]
    assert z["relative"] < 1.e-4
    assert min(p.project(j["w"])[0]) < .95*a["rate"]


def test_full_menu_weakly_connected_balance():
    p = full(12, range(11))
    assert (p.graph.H, p.graph.n, p.graph.p, p.m) == (4083, 21, 660, 9)
    a = optimize(p, 80, 1, mode="distance", tol=2e-7)
    j = optimize(p, 80, 1, initial=a)
    cert = verify(p, 80, 1, .05, "joint", witness(j))
    assert cert["relative"] < .0002
    assert 2546 < cert["k_low"] < cert["k_high"] < 2549
    assert .04999 < min(j["decision"].risk)


def test_budget_and_blind_controls():
    p = full(5, [0, 1, 2])
    assert min(p.project(np.ones(p.m)/p.m)[0]) == 0
    with pytest.raises(ValueError, match="Resource"):
        primal(p, [0]+[1]*(p.m-1), .05, "distance", b=0, k=1)
    with pytest.raises(ValueError, match="Missing"):
        Decisions(p.graph).optimize(p.project(np.ones(p.m)/p.m)[0])
