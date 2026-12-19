"""The probing day's participants (ptid.runs.households; experiments/node_miqp/FLEX_MODEL.md, 2026-12-06): who takes
part, their hourly menus, delivery on the actual load, the states, the reactive power of an order, and the first
freeze's world kept for replays."""
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest

from ptid.runs import households as hh, main_cases as mc
from ptid.runs.node_study import BASE_KW, Simulator

START = 120                                     # a 5 + 1 case's probing day


def case(layout="A2s2", draw=1, seed=81):
    return replace(mc.make_main(layout, seed, draw, "dev"), hours=144)


@pytest.fixture(scope="module")
def a_case():
    f = case()
    return f, Simulator(f)


def world(a_case, **kw):
    f, sim = a_case
    return hh.Households(f, sim, START, **kw)


def full_order(w, h, sign):
    """Every participant's largest offer in one direction (pu), for the limit checks."""
    menu = w.menu(h)
    u = np.zeros(w.f.n)
    for i, opts in menu.items():
        same = [a for a, _ in opts if np.sign(a) == sign]
        if same:
            u[i] = max(same, key=abs)
    return u


def test_draws_differ_between_draws_and_repeat_per_case():
    """Finding 5: independent draws of a layout have their own participants; one case always has the same ones."""
    k0, _ = hh.draw(case(draw=0))
    k1, _ = hh.draw(case(draw=1))
    assert (k0 != hh.NONE).sum() > 0 and not np.array_equal(k0 != hh.NONE, k1 != hh.NONE)
    again, _ = hh.draw(case(draw=1))
    assert np.array_equal(k1, again)
    s82, _ = hh.draw(case(draw=1, seed=82))
    assert not np.array_equal(k1, s82)


def test_shares_and_equipment():
    kinds = np.concatenate([hh.draw(case(lay, d))[0] for lay in ("A1", "A2s2", "A2p") for d in (0, 1)])
    part = kinds != hh.NONE
    assert .3 < part.mean() < .5
    assert .1 < (kinds[part] == hh.BATTERY).mean() < .4
    f = case()
    up, down = hh.rating(f)
    kind, _ = hh.draw(f)
    assert np.allclose(up[kind == hh.BATTERY]*BASE_KW, hh.BAT_KW)
    assert np.allclose(up[kind == hh.LOAD]*BASE_KW, hh.LOAD_KW)
    assert np.all(up[kind == hh.NONE] == 0) and np.array_equal(up, down)


def test_constants_match_the_case_and_the_prices():
    from ptid.runs import node_probe
    assert abs(hh.LOAD_TAN-mc.TAN_PF) < 1e-15
    assert hh.prices() == (node_probe.PS.price_up, node_probe.PS.price_down)
    assert abs((1-hh.KQ*hh.DT)**4-(1-hh.REBOUND)) < 1e-12


def test_menu_sizes_and_downward_offers_within_the_load(a_case):
    """Finding 4: four sizes per direction; a deferrable load offers at most DEFER of its forecast demand down, an
    unauthorised battery at most the forecast demand."""
    w = world(a_case)
    for h in range(24):
        down, up, D = w.largest(h)
        menu = w.menu(h)
        for i, opts in menu.items():
            for sign, top in ((-1, down[i]), (1, up[i])):
                sizes = sorted(abs(a)*BASE_KW for a, _ in opts if np.sign(a) == sign)
                if top >= 4*hh.MIN_KW:
                    assert np.allclose(sizes, top*np.arange(1, 5)/4)
            if w.kind[i] == hh.LOAD:
                assert all(-a*BASE_KW <= hh.DEFER*D[i]+1e-12 for a, _ in opts if a < 0)
    assert any(w.kind[i] == hh.LOAD for i in menu) and any(w.kind[i] == hh.BATTERY for i in menu)


def test_no_export_without_authorisation(a_case, monkeypatch):
    monkeypatch.setattr(hh, "EXPORT_AUTH", 0.)
    w = world(a_case)
    bat = np.flatnonzero(w.kind == hh.BATTERY)
    assert len(bat) and not w.auth.any()
    for h in range(24):
        down, _, D = w.largest(h)
        assert np.all(down[bat] <= D[bat]+1e-12)
        dp, _, _ = w.deliver(h, full_order(w, h, -1))
        b = w.base[4*(START+h):4*(START+h)+4]
        assert np.all(b+dp*BASE_KW >= -1e-9)


def test_delivery_limits_on_the_actual_load(a_case):
    """Downward: a deferrable load cuts at most DEFER of the load that is there and never exports. Upward: no
    quarter-hour above the fuse; the energy cut there is logged."""
    for sign in (-1, 1):
        w = world(a_case)
        load = w.kind == hh.LOAD
        cut = 0.
        for h in range(24):
            dp, dq, log = w.deliver(h, full_order(w, h, sign))
            b = w.base[4*(START+h):4*(START+h)+4]
            net = b+dp*BASE_KW
            assert np.all(net <= w.fuse+1e-9)
            assert np.all(net[:, load] >= (1-hh.DEFER)*b[:, load]-1e-9)
            assert np.all(net >= -1e-9) or w.auth.any()
            assert np.allclose(dq, w.tan*dp)
            assert log["kwh_delivered"] <= log["kwh_accepted"]+1e-9 and log["settled"] >= 0
            cut += log["fuse_cut"]
        assert np.all(np.abs(w.e) <= hh.LOAD_KWH+1e-9)
        assert np.all((w.S >= -1e-9) & (w.S <= hh.BAT_KWH+1e-9))


def test_states_carry_and_the_load_rebounds(a_case):
    """An accepted order changes the state, and so the later menus; a deferred load comes back, half in an hour."""
    w = world(a_case)
    i = next(int(i) for i in np.flatnonzero(w.kind == hh.LOAD) if w.largest(0)[0][i] > .05)
    u = np.zeros(w.f.n)
    u[i] = min(a for a, _ in w.menu(0)[i])
    dp, _, log = w.deliver(0, u)
    e0 = w.e[i]
    assert e0 < 0 and log["delivered"][i] < 0
    dp, _, log = w.deliver(1, None)
    assert np.all(dp[:, i] > 0) and log["rebound_kwh"] > 0
    assert abs(w.e[i]-e0*(1-hh.REBOUND)) < 1e-9 or abs(w.e[i]) < abs(e0)*(1-hh.REBOUND)+1e-9
    j = int(np.flatnonzero(w.kind == hh.BATTERY)[0])
    before = w.largest(2)[1][j]
    u = np.zeros(w.f.n)
    u[j] = max(a for a, _ in w.menu(2)[j])
    w.deliver(2, u)
    assert w.S[j] > hh.BAT_KWH*hh.BAT_START and w.largest(3)[1][j] < before


def test_prices_rise_with_the_state_and_the_share(a_case):
    w = world(a_case)
    j = int(np.flatnonzero(w.kind == hh.BATTERY)[0])
    D = w.largest(0)[2]
    full, empty = w.price(j, -1., D), None
    w.S[j] = 1.
    empty = w.price(j, -1., D)
    assert empty > full                                 # discharging a nearly empty battery costs more
    assert w.price(j, 1., D) < hh.prices()[0]*2         # charging an empty one costs little
    i = int(np.flatnonzero((w.kind == hh.LOAD) & (D > .2))[0])
    assert w.price(i, -.2*D[i], D) > w.price(i, -.1*D[i], D)    # deferring a larger share costs more per kWh


def test_committed_and_settled(a_case):
    w = world(a_case)
    menu = w.menu(5)
    u = np.zeros(w.f.n)
    picks = list(menu)[:3]
    for i in picks:
        u[i] = menu[i][1][0]
    assert abs(w.committed(u)-sum(menu[i][1][1] for i in picks)) < 1e-9
    _, _, log = w.deliver(5, u)
    assert log["settled"] <= w.committed(u, menu)+1e-6
    bad = u.copy()
    bad[picks[0]] *= 1.37
    with pytest.raises(AssertionError):
        w.committed(bad, menu)


def test_snap_restores_logged_orders(a_case):
    w = world(a_case)
    menu = w.menu(7)
    i = next(iter(menu))
    a = menu[i][-1][0]
    u = np.zeros(w.f.n)
    u[i] = round(a*BASE_KW, 6)/BASE_KW
    assert w.snap(u)[i] == a


def test_flat_world_is_the_first_freeze():
    """WORLD = 'flat': the first freeze's participants (node_probe.participants until 2026-12-06), every order held
    over the hour at the loads' power factor (0.95, a number)."""
    f = case()
    rng = np.random.default_rng([20261128, 5, f.n, f.seed])
    old = np.where(rng.random(f.n) < .4, 3./BASE_KW, 0.)
    w = hh.world(f, None, START, "flat")
    up, down = w.rating()
    assert np.array_equal(up, old) and np.array_equal(down, old)
    u = np.where(old > 0, .5*old, 0.)
    dp, dq, log = w.deliver(0, u)
    assert dp is u and np.allclose(dq, mc.TAN_PF*u) and log == {}
    assert w.menu(0) is None and abs(w.committed(u)-hh.flat_cost(u)) < 1e-12
    assert hh.kind_of(None) == "flat" and hh.kind_of({"world": {"kind": "menus"}}) == "menus"


def test_m_set_at_unity_power_factor_within_the_import():
    """Finding 3: the M set's batteries change P alone; the contracted import holds per quarter-hour (the "menus"
    world's Rooms; the "battery" world's Microgrids: test_battery_world.py)."""
    f = case("M2s")
    sim = Simulator(f)
    w = hh.world(f, sim, START, "menus")
    assert isinstance(w, hh.Rooms) and w.tan == 0. and hh.order_tan(f) == 0.
    up, _ = w.rating()
    for h in range(24):
        dp, dq, log = w.deliver(h, up.copy())
        net = sim.p[4*(START+h):4*(START+h)+4]*BASE_KW
        assert np.all(net+dp*BASE_KW <= np.maximum(w.limit, net)+1e-9)
        assert np.all(dq == 0)


def test_vector_tan_prediction_equals_scalar_when_uniform():
    """probe.prediction with one Q per P per meter gives the scalar's prediction when every meter has the same."""
    from ptid.method import probe
    from ptid.runs import node_probe2
    from ptid.runs.node_study import model_of
    f = case()
    sim = Simulator(f)
    data = sim.hours(0, START)
    model, _ = model_of(data)
    tree = node_probe2.on_leaves([tuple(range(f.n))], model)
    fc = probe.forecast(data, data["P"], data["Q"], START)
    a = probe.prediction(model, tree, dict(fc, tan=mc.TAN_PF))
    b = probe.prediction(model, tree, dict(fc, tan=np.full(f.n, mc.TAN_PF)))
    for k in ("s", "ds", "y", "dy"):
        assert np.allclose(a[k], b[k], rtol=1e-12, atol=1e-15), k
    c = probe.prediction(model, tree, dict(fc, tan=np.where(np.arange(f.n) % 2, mc.TAN_PF, 0.)))
    z = probe.prediction(model, tree, dict(fc, tan=0.))
    odd = np.arange(f.n) % 2 == 1
    assert np.allclose(c["dy"][:, odd], a["dy"][:, odd]) and np.allclose(c["dy"][:, ~odd], z["dy"][:, ~odd])


def test_order_menu_keeps_offers_within_the_band_and_budget():
    """probe_order_exact.menu with the participants' offers: an offer outside the voltage band, the transformer or
    the budget is dropped, not resized."""
    from ptid.runs import probe_order_exact as X
    n = 3
    tree = dict(y=np.zeros(4), dy=np.zeros((4, n)))
    fc = dict(v0sq=1., pcc=0.)
    model = SimpleNamespace(sigma2=1e-12, n=n)
    offers = {0: [(.001, 5.), (.002, 50.)], 2: [(-.003, 1.)]}
    case_ = SimpleNamespace(model=model, lead=tree, rivals={}, forecast=fc, offers=offers)
    g = X.menu(case_, 10.)
    assert g[0] == [(0., 0.), (.001, 5.)] and g[2] == [(0., 0.), (-.003, 1.)] and 1 not in g
    tree_out = dict(y=np.zeros(4), dy=np.full((4, n), -1e3))       # any upward offer leaves the band
    case_ = SimpleNamespace(model=model, lead=tree_out, rivals={}, forecast=fc, offers=offers)
    g = X.menu(case_, 100.)
    assert 0 not in g or g[0] == [(0., 0.)]


@pytest.mark.parametrize("layout", ("M0", "M1", "M2s", "M2p", "A1", "A2s2", "A2p"))
@pytest.mark.parametrize("kind", ("menus", "flat", "battery"))
def test_the_day_and_its_end_climb_share_the_participants(layout, kind, monkeypatch):
    """P0 review (2026-12-17): the probing day asks and orders from the same participants as its end climb
    (probe_cert.probe_day: world.rating(); the end climb: node_probe.participants), in both worlds. The M set's are its
    microgrids, each with its battery's power (3-6 kW) each way, 0 at the plain homes. Until the fix the households
    world's Rooms took Flat.rating (40% of the meters at 3 kW, homes without a battery among them), as did the flat
    world, whose first freeze had used the microgrids. The "battery" world (D20, 2026-12-18) asks from the same
    participants (its orders take the microgrids' own menus of each hour, households.Microgrids.menu, OF)."""
    from ptid.runs import node_probe
    monkeypatch.setattr(hh, "WORLD", kind)
    f = case(layout)
    sim = Simulator(f)
    up, down = hh.world(f, sim, START).rating()
    for x in (hh.rating(f), node_probe.participants(f)):
        assert np.array_equal(x[0], up) and np.array_equal(x[1], down)
    if layout.startswith("M"):
        is_mg, _, _, bat, _, _ = f.mg()
        assert np.array_equal(up, f.mg_room()/BASE_KW) and np.array_equal(down, up)
        assert np.array_equal(up > 0, is_mg) and np.allclose(up[is_mg]*BASE_KW, bat[is_mg])
        assert np.all((bat[is_mg] >= 3.) & (bat[is_mg] <= 6.))
        assert type(hh.world(f, sim, START)) is dict(menus=hh.Rooms, flat=hh.Flat, battery=hh.Microgrids)[kind]


def test_m_set_delivers_within_each_battery():
    """The M set delivers an order within each microgrid's battery power and nothing at a plain home (room_cut, kWh);
    a logged day is replayed as it ran (probe_cert.rebuild_day: hold_room off). The "menus" world's Rooms."""
    f = case("M2s")
    sim = Simulator(f)
    w = hh.world(f, sim, START, "menus")
    room = w.rating()[0]
    plain, mg = int(np.flatnonzero(room == 0)[0]), int(np.flatnonzero(room > 0)[0])
    u = np.zeros(f.n)
    u[mg] = -room[mg]                                   # down orders: the contracted import does not bind
    dp, _, log = w.deliver(0, u)
    assert np.all(dp[:, mg] == u[mg]) and "room_cut" not in log
    u[mg] = -room[mg]*(1+1e-12)                         # a block's ulp beyond the room (probe.feasible_blocks)
    assert "room_cut" not in w.deliver(0, u)[2]
    u[mg], u[plain] = -room[mg], -3./BASE_KW
    dp, _, log = w.deliver(0, u)
    assert np.all(dp[:, plain] == 0.) and np.all(dp[:, mg] == u[mg]) and log["room_cut"] == 3.
    w.hold_room = False
    dp, _, log = w.deliver(0, u)
    assert np.all(dp[:, plain] == u[plain]) and "room_cut" not in log
