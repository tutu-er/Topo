"""Each meter's power factor drawn per hour, uniform on 0.90-0.99, as E15's feeders draw theirs (main_cases.PF_RANGE;
the user, 2026-12-06: "0.90-0.99 power factors, instead of 0.95?"); every load at 0.95 when Case.pf is () (rows made
before 2026-12-06). A deferrable device's order draws Q at 0.95, a battery's none (FLEX_MODEL.md sections 5, 9)."""
from dataclasses import replace

import numpy as np

from ptid.runs import households as hh, main_cases as mc


def case(layout="A2s2", draw=0, hours=48):
    return replace(mc.make_main(layout, 81, draw, "dev"), hours=hours)


def test_each_meter_and_hour_draws_a_factor_in_the_range():
    f = case()
    assert f.pf == mc.PF_RANGE
    t = f.tan(0)
    assert t.shape == (4*f.hours, f.n)
    pf = np.cos(np.arctan(t))
    assert pf.min() >= .90-1e-12 and pf.max() <= .99+1e-12
    assert (t[0::4] == t[3::4]).all()                               # held over the hour's quarter-hours
    assert np.ptp(t[::4], axis=0).min() > .05                       # every meter's factor varies by the hour
    assert np.ptp(t[::4], axis=1).min() > .05                       # and differs between meters


def test_q_is_p_times_the_factor_and_p_is_unchanged():
    f = case()
    p, q, _ = f.loads(0)
    p0, q0, _ = replace(f, pf=()).loads(0)
    assert np.array_equal(p, p0)                                    # its own stream: the loads are not redrawn
    assert np.allclose(q, p*f.tan(0))
    assert np.array_equal(q0, p0*mc.TAN_PF)                         # () : bit for bit the earlier data


def test_the_same_data_at_any_length():
    short, long = case(hours=48), case(hours=24*12)
    assert np.array_equal(short.tan(0), long.tan(0)[:4*48])         # past DATA_HOURS: later days' own streams


def test_an_m_case_keeps_its_a_twin_factors():
    a, m = case("A2s2"), case("M2s")
    assert m.twin == a.label
    assert np.array_equal(a.tan(0), m.tan(0))
    assert np.allclose(m.loads(0)[1], a.loads(0)[1])                # Q stays the loads' (DERs at unity)


def test_draws_differ_between_cases():
    assert not np.allclose(case(draw=0).tan(0), case(draw=1).tan(0))


def test_orders_at_the_device_factor(monkeypatch):
    monkeypatch.setattr(hh, "WORLD", "menus")
    f = case()
    kind, _ = hh.draw(f)
    t = hh.order_tan(f)
    load = kind == hh.LOAD
    assert load.any() and (~load).any()
    assert (t[load] == hh.LOAD_TAN).all()                           # a deferrable device: 0.95
    assert (t[~load] == 0.).all()                                   # a battery (and the rest): P only
    assert hh.order_tan(case("M2s")) == 0.                          # the microgrids' batteries
    monkeypatch.setattr(hh, "WORLD", "flat")                        # the first freeze's world: 0.95, one number
    assert hh.order_tan(f) == hh.LOAD_TAN


def test_a_rung_names_its_data_factors():
    assert mc.pf_of({}) == () and mc.pf_of(None) == ()              # rungs before 2026-12-06: 0.95
    assert mc.pf_of({"pf": [.9, .99]}) == (.9, .99)
