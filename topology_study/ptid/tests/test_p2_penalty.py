"""The P2 study's line prices (experiments/node_miqp/P2): model.line_price and model.information_ratio."""
import math

import numpy as np
import pytest

from ptid.method import model as M


def test_orig_and_bic():
    N = 8880
    assert M.line_price("orig", N, 2, 1.96) == pytest.approx(math.log(N)-1.96)
    assert M.line_price("bic", N, 2, 1.96) == pytest.approx(math.log(N))


@pytest.mark.parametrize("N", [2, 100, 7488, 10656])
def test_p2_ends_bounds_monotone(N):
    p2 = lambda e: M.line_price("p2", N, 2, 1.96, e)
    assert p2(0.) == pytest.approx(.5*math.log(N))
    assert p2(1.) == pytest.approx(math.log(N))
    etas = np.linspace(0., 1., 51)
    b = [p2(e) for e in etas]
    assert all(x < y for x, y in zip(b, b[1:]))
    assert all(.5*math.log(N)-1e-12 <= x <= math.log(N)+1e-12 for x in b)


def test_p2_lambda_eff():
    N, eta = 8880, .0139
    lam = math.log(N)-M.line_price("p2", N, 2, 0., eta)
    assert lam == pytest.approx(-.5*math.log(eta+(1-eta)/N))
    assert abs(lam+.5*math.log(eta)) < .01


def test_information_ratio_invariance():
    rng = np.random.default_rng(1)
    P = rng.normal(size=(120, 5))
    Q = .3*P+.05*rng.normal(size=(120, 5))+3.
    e = M.information_ratio(P, Q)
    assert 0. < e < 1.
    assert M.information_ratio(7*P, 7*Q) == pytest.approx(e)          # a common scale
    c, s = math.cos(.7), math.sin(.7)                                  # a rotation of the (P, Q) plane
    assert M.information_ratio(c*P-s*Q, s*P+c*Q) == pytest.approx(e)
    assert M.information_ratio(P, 3*Q) != pytest.approx(e)             # scaling P and Q apart changes it
    assert M.information_ratio(P, 2*P) == pytest.approx(0., abs=1e-12)  # collinear: one direction


def test_vlpe_is_vlp_with_reselection_every_pass():
    from dataclasses import asdict
    from ptid.runs.main_cases import arm_settings, limits
    arms = arm_settings(limits("mid"))
    a, b = asdict(arms["VLP"]), asdict(arms["VLPE"])
    assert {k for k in a if a[k] != b[k]} == {"reselect_every"} and arms["VLPE"].reselect_every is True


def test_default_penalty_is_the_method():
    assert M.PENALTY == "orig"
    rng = np.random.default_rng(2)
    P, Q = rng.normal(size=(48, 4))+2, rng.normal(size=(48, 4))+1
    Y, V0 = .01*rng.random((48, 4)), np.ones(48)
    m = M.Model(P, Q, Y, V0)
    assert m.alpha == (m.p_s*math.log(m.N)-2*1.96)/m.N and m.eta is None
