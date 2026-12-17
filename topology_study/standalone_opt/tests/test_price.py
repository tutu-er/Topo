"""The line price as an argument (DESIGN.md sections 7 and 10, test_price.py): no environment read, the p2 guard, eta
from the first h hours, orig's alpha bit for bit, options.price. Tiny arrays, no solver."""
from __future__ import annotations

import math

import numpy as np
import pytest

from opt import core, options
from opt.options import PRESETS

T, N_METERS = 48, 4


@pytest.fixture
def arrays():
    rng = np.random.default_rng(1)
    P = rng.normal(.5, .2, (T, N_METERS))
    Q = .3*P+rng.normal(0., .05, (T, N_METERS))
    Y = rng.normal(.01, .002, (T, N_METERS))
    V0sq = 1.+rng.normal(0., .001, T)
    return P, Q, Y, V0sq


def model(arrays, price):
    make = core.Model                       # an attribute call (check 2 (a) audits bare Model( calls for price=)
    return make(*arrays, price=price)


def test_model_needs_its_price(arrays):
    make = core.Model
    with pytest.raises(TypeError):
        make(*arrays)
    with pytest.raises(ValueError) as e:
        model(arrays, ("aic", None))
    assert "PTID_" not in str(e.value) and "aic" in str(e.value)


@pytest.mark.parametrize("kind", ["orig", "bic", "p2"])
def test_eta_hours_above_t(arrays, kind):
    if kind == "p2":
        with pytest.raises(ValueError):
            model(arrays, ("p2", T+1))
        assert model(arrays, ("p2", T)).eta == model(arrays, ("p2", None)).eta     # T hours = all hours
    else:
        m = model(arrays, (kind, T+72))      # must not raise: the guard and the eta are inside the p2 block
        assert m.eta is None and m.eta_hours == T+72 and m.penalty == kind


@pytest.mark.parametrize("h", [None, 12, 24, T])
def test_eta_from_the_first_h_hours(arrays, h):
    P, Q = arrays[0], arrays[1]
    m = model(arrays, ("p2", h))
    k = h or T
    assert m.eta == core.information_ratio(P[:k], Q[:k]) and m.eta_hours == h
    assert m.beta == core.line_price("p2", m.N, m.p_s, m.lam, m.eta) and m.alpha == 2*m.beta/m.N


def test_eta_hours_change_only_p2(arrays):
    assert model(arrays, ("p2", 12)).beta != model(arrays, ("p2", None)).beta
    for kind in ("orig", "bic"):
        a, b = model(arrays, (kind, 12)), model(arrays, (kind, None))
        assert (a.beta, a.alpha, a.eta) == (b.beta, b.alpha, b.eta)


def test_orig_alpha_bit_for_bit(arrays):
    m = model(arrays, ("orig", None))
    assert m.p_s == 2 and m.lam == 1.96 and m.N == T*N_METERS
    assert m.alpha == (m.p_s*math.log(m.N)-2*m.lam)/m.N
    assert m.beta == core.line_price("orig", m.N, m.p_s, m.lam)
    b = model(arrays, ("bic", None))
    assert b.alpha == 2*b.beta/b.N and b.beta > m.beta


def test_options_price_passes_eta_under_p2_only():
    assert options.price(PRESETS["OPT"], 120) == ("p2", 120)
    assert options.price(PRESETS["OPT-W0"], 48) == ("p2", 48)
    assert options.price(PRESETS["P2"], None) == ("p2", None)
    for name in ("D", "D3", "VAL0"):
        assert options.price(PRESETS[name], 120) == ("orig", None)
    from dataclasses import replace
    assert options.price(replace(PRESETS["OPT"], penalty="bic"), 120) == ("bic", None)


def test_environment_changes_nothing(arrays, monkeypatch):
    before = {k: model(arrays, (k, None)) for k in ("orig", "bic", "p2")}
    monkeypatch.setenv("PTID_PENALTY", "bic")
    monkeypatch.setenv("PTID_ETA_HOURS", "12")
    monkeypatch.setenv("PTID_P_S", "1")
    for k, m0 in before.items():
        m = model(arrays, (k, None))
        assert (m.penalty, m.eta, m.beta, m.alpha, m.p_s, m.eta_hours) == (m0.penalty, m0.eta, m0.beta, m0.alpha,
                                                                            m0.p_s, None)
