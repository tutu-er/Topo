"""One power factor per home, drawn once from 0.90-0.99 and fixed over time (main_cases.PF_RANGE; the user, 2026-12-06:
"0.90-0.99 power factors, instead of 0.95?"); every load at 0.95 when Case.pf is () (E15's feeders, rows made before
2026-12-06). A deferrable load's order draws Q at its home's factor, a battery's none (FLEX_MODEL.md section 5)."""
from dataclasses import replace

import numpy as np

from ptid.runs import households as hh, main_cases as mc


def case(layout="A2s2", draw=0):
    return replace(mc.make_main(layout, 81, draw, "dev"), hours=48)


def test_each_home_draws_its_factor_from_the_range():
    f = case()
    assert f.pf == mc.PF_RANGE
    pf = np.cos(np.arctan(f.tan()))
    assert pf.min() >= .90-1e-12 and pf.max() <= .99+1e-12
    assert np.ptp(pf) > .05
    assert np.array_equal(f.tan(), f.tan())                         # the same draw every time


def test_q_is_p_times_the_home_factor_and_p_is_unchanged():
    f = case()
    p, q, _ = f.loads(0)
    p0, q0, _ = replace(f, pf=()).loads(0)
    assert np.array_equal(p, p0)                                    # its own stream: the loads are not redrawn
    assert np.allclose(q, p*f.tan()[None, :])
    assert np.allclose(q0, p0*mc.TAN_PF)


def test_an_m_case_keeps_its_a_twin_factors():
    a, m = case("A2s2"), case("M2s")
    assert m.twin == a.label
    assert np.array_equal(a.tan(), m.tan())
    p, q, _ = m.loads(0)
    pa, qa, _ = a.loads(0)
    assert np.allclose(q, qa)                                       # Q stays the loads' (DERs at unity)


def test_draws_differ_between_cases():
    assert not np.allclose(case(draw=0).tan(), case(draw=1).tan())


def test_orders_at_the_home_factor(monkeypatch):
    monkeypatch.setattr(hh, "WORLD", "menus")
    f = case()
    kind, _ = hh.draw(f)
    t = hh.order_tan(f)
    load = kind == hh.LOAD
    assert load.any() and (~load).any()
    assert np.allclose(t[load], f.tan()[load])                      # a deferrable load: its home's factor
    assert (t[~load] == 0.).all()                                   # a battery (and the rest): P only
    assert hh.order_tan(case("M2s")) == 0.                          # the microgrids' batteries
    monkeypatch.setattr(hh, "WORLD", "flat")                        # the first freeze's world: the loads' factors
    assert np.allclose(hh.order_tan(f), f.tan())


def test_without_per_home_factors_the_one_number_stays():
    f = replace(case(), pf=())
    assert hh.load_tan(f) == hh.LOAD_TAN                            # a number, bit for bit the earlier day
    assert np.allclose(f.tan(), mc.TAN_PF)


def test_a_rung_names_its_data_factors():
    assert mc.pf_of({}) == () and mc.pf_of(None) == ()              # rungs before 2026-12-06: 0.95
    assert mc.pf_of({"pf": [.9, .99]}) == (.9, .99)
