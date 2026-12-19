"""The corrected M-set world (D20, the user's correction of 2026-12-18; EXPERIMENTS.md "The corrected M-set world" and
"Validation before any large closed-loop run"): households.Microgrids, F1's state-of-charge world (arm "soc",
experiments/node_miqp/diagnostics/battery_replay.py, PHASE_F_MODEL.md) made live. The registration's checks on the
development M cases of seed 81 (layouts M1, M2s, M2p, M0, draws 0 and 1; 5 + 1: the probing day at hours 120-143),
M2p_1 s81 (F1's first case, meter 50) among them:
  V1 the passive charge trajectory and net power are mg_net's (asserted every day), and the port is F1's to the bit;
  V2 a day with no order reproduces the passive data;
  V3 random orders (inside and outside the hour's ranges, both signs) keep every battery within [-P, P] and [0, E],
     and the import within max(limit, counterfactual);
  V4 a meter without a battery offers and delivers nothing;
  V5 the offers use no future information;
  V6 the proposed, random and NOORD days go through the same world (probe_cert.probe_day), the orders choosing among
     the hour's menu (OF, 2026-12-19: each microgrid's own k/4 of its hour's ranges; until then the ranges themselves);
  V7 probe_cert.rebuild_day rebuilds a logged day of the new kind as it ran, and the old kinds as before.
The review of 4538c48 (2026-12-18) added: one probing day per passive history (F1: probe_cert.battery_days), the import
counter only for DER kinds with a contracted import (F4), the battery limits asserted (F5), order_rate's ranges (F6;
order_rate removed at OF, 2026-12-19, with its test), the replays' world change (F7), the world's own settings in the rows (F8) and the probe settings reset after the day's
tests (F9)."""
import copy
import importlib.util
import json
from dataclasses import replace
from functools import lru_cache
from pathlib import Path

import numpy as np
import pytest

from ptid.runs import households as hh, main_cases as mc, probe_cert as P
from ptid.runs.node_study import BASE_KW, Simulator, _plain, join

START = 120                                     # a 5 + 1 case's probing day
CASES = [(layout, draw) for layout in ("M1", "M2s", "M2p", "M0") for draw in (0, 1)]
IDS = [f"{layout}_{draw}" for layout, draw in CASES]
TOL = 1e-9                                      # kW, kWh: the limits' tolerance (households.LIMIT_TOL)
BATCH_TOL = 1e-11                               # pu: hour-by-hour against one-batch simulation (physics.power_flow's
                                                # stopping tolerance; measured up to 2e-12 on these cases, in every
                                                # world: the definition of NOORD's equivalence, households.Microgrids)


@lru_cache(maxsize=None)
def case(layout, draw):
    """(case, its simulator): the seed-81 development case at 5 + 1 (the simulator is stateless: shared)."""
    f = replace(mc.make_main(layout, 81, draw, "dev"), hours=START+24)
    return f, Simulator(f)


def world(layout="M2p", draw=1):
    f, sim = case(layout, draw)
    return hh.world(f, sim, START, "battery")


def most(a, b):
    return max(float(np.abs(np.asarray(a[k])-np.asarray(b[k])).max()) for k in b)


def hour_ranges(w):
    """(up, down) in pu: the current hour's ranges (kW in w.last), from which menu(h) formed the hour's offers (until
    OF, 2026-12-19, Microgrids.hour_ranges, which the order code took)."""
    assert w.last is not None and w.last[0] == w.hour, "the hour's ranges before its menu"
    return w.last[1]/BASE_KW, w.last[2]/BASE_KW


def random_order(w, rng, h):
    """A random order for hour h of the day (pu), or None (every fourth hour, so the rebound shows in hours without
    one): six microgrids, each up or down, inside its hour's range, at its edge, or beyond it (up to twice the battery's
    power), and one plain home at 3 kW (the world's physics, not its menu: offers or not)."""
    if h % 4 == 3:
        return None
    up, down = hour_ranges(w)
    room = w.room
    mg, plain = np.flatnonzero(w.B.is_mg), np.flatnonzero(~w.B.is_mg)
    u = np.zeros(w.f.n)
    for i in rng.choice(mg, min(6, len(mg)), replace=False):
        sign = rng.choice((-1., 1.))
        r = (up if sign > 0 else down)[i]
        how = rng.integers(3)
        u[i] = sign*(r*rng.uniform(.05, 1.) if how == 0 else r if how == 1 else r+room[i]*rng.uniform(.05, 1.))
    if len(plain):
        u[rng.choice(plain)] = rng.choice((-1., 1.))*3./BASE_KW
    u[np.abs(u) < 1e-9] = 0.
    return u if np.any(u) else None


def live_day(w, sim, rng, orders=None):
    """A probing day as probe_cert.probe_day runs the world (menu, then deliver, hour by hour) with random orders (or
    `orders`: {hour: u}); returns (data, the hourly log as probing_day writes it to a row, read back from JSON, and the
    per-hour (dp, u, log, trace))."""
    data, log, hours = sim.hours(0, START), [], []
    for h in range(24):
        assert w.menu(h) == hh.Microgrids.menu_of(w.last[1], w.last[2])     # the hour's own menu (OF)
        u = random_order(w, rng, h) if orders is None else orders.get(h)
        dp, dq, delivery = w.deliver(h, u)
        hours.append((dp, u, delivery, w.trace))
        log.append(dict(hour=h, order=None if u is None else {int(i): float(u[i]) for i in np.flatnonzero(u)},
                        cost=0. if u is None else hh.flat_cost(u), delivery=delivery))    # (not offers: flat CNY)
        data = join(data, sim.hours(START+h, 1, dp, dq))
    hourly = [dict(e, cost=round(e["cost"], 1), order={i: round(a*BASE_KW, 6) for i, a in (e["order"] or {}).items()})
              for e in log]
    return data, json.loads(json.dumps(hourly, default=_plain)), hours


def f1_module():
    """F1's replay (diagnostics/battery_replay.py), the model the live world ports."""
    path = Path(__file__).resolve().parents[2]/"experiments"/"node_miqp"/"diagnostics"/"battery_replay.py"
    spec = importlib.util.spec_from_file_location("battery_replay", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ------------------------------------------------------------------ V1
@pytest.mark.parametrize("layout,draw", CASES, ids=IDS)
def test_v1_passive_trajectory_is_mg_net(layout, draw):
    """The step-by-step batteries give the simulator's (mg_net's) net power at every quarter-hour of the data to
    1e-12 with the charge in [0, E]; the world starts the day from the passive history's charge and refuses a
    simulator whose passive series is not mg_net's (V1 is asserted every day)."""
    f, sim = case(layout, draw)
    B = hh.Batteries(f)
    nets, socs, last = B.run(0, B.T, B.kwh/2)
    assert B.T == len(sim.p) and float(np.abs(nets/BASE_KW-sim.p).max()) <= 1e-12
    assert socs.min() >= -TOL and np.all(socs <= B.kwh+TOL) and last.min() >= -TOL
    assert B.imp == mc.FUSE_KW and not B.no_surplus.any()          # mg_balanced: 14.5 kW import, no anti-export
    w = world(layout, draw)
    assert type(w) is hh.Microgrids and w.tan == 0. and np.array_equal(w.soc, socs[4*START])
    up, down = w.rating()
    assert np.array_equal(up, f.mg_room()/BASE_KW) and np.array_equal(down, up)
    bad = copy.copy(sim)
    bad.p = sim.p.copy()
    bad.p[4*START-1, int(np.flatnonzero(B.is_mg)[0])] += 1e-9
    with pytest.raises(AssertionError, match="check V1"):
        hh.Microgrids(f, bad, START)


@pytest.mark.parametrize("layout,draw", [("M2p", 1), ("M1", 0)], ids=["M2p_1", "M1_0"])
def test_v1_port_equals_f1_soc_arm(layout, draw):
    """The live world is F1's arm "soc" (StateSimulator) to the bit: the same ranges every hour, the same charges and
    delivered power after a day of random orders (M2p_1 s81 is F1's first case)."""
    f1 = f1_module()
    f, sim = case(layout, draw)
    w = world(layout, draw)
    ref = f1.StateSimulator(f, START, "soc")
    assert np.array_equal(ref.soc, w.soc)
    rng = np.random.default_rng(81)
    for h in range(24):
        w.menu(h)
        assert np.array_equal(ref.up_kw, w.last[1]) and np.array_equal(ref.down_kw, w.last[2]), h
        u = random_order(w, rng, h)
        ref.hours(START+h, 1, u, None)
        dp, _, log = w.deliver(h, u)
        assert np.array_equal(ref.soc, w.soc), h
        e = ref.log[-1]
        assert e["delivered"] == log["delivered"] and e["settled"] == round(log["settled"], 3)    # F1's to 0.001
        assert e["import_limit"] == log["import_limit"] and e["kwh_short"] == log["kwh_short"]
        assert e["soc"] == log["soc"] and e["offered_up"] == log["offered_up"]


# ------------------------------------------------------------------ V2
@pytest.mark.parametrize("layout,draw", CASES, ids=IDS)
def test_v2_a_day_without_orders_is_the_passive_day(layout, draw):
    """No order in any hour (NOORD's world): nothing differs from the passive simulator in any quarter-hour, so the
    day's data are the passive hours' (simulated hour by hour, as every probing day is) bit for bit. Against the 6 + 0
    case's sixth day (one 144-hour power flow) they differ by the simulator alone: physics.power_flow stops when the
    largest voltage step over all its rows is below 1e-11, so a batch's rows converge further than one hour's (up to
    2e-12 pu in the PCC's P on these cases, the A cases alike; BATCH_TOL)."""
    f, sim = case(layout, draw)
    w = world(layout, draw)
    data, hourly, hours = live_day(w, sim, None, orders={})
    passive = sim.hours(0, START)
    for h in range(24):
        passive = join(passive, sim.hours(START+h, 1))
        dp, u, log, _ = hours[h]
        assert u is None and np.all(dp == 0.), h
        assert log["kwh_accepted"] == log["kwh_delivered"] == log["settled"] == 0. and "committed" not in log
        assert log["at_limit"] == dict(battery_power=0, battery_charge=0)                   # no order: none counted
        assert log["violations"] == [0, 0, 0] and log["kwh_off_passive"] == [0., 0.] and log["fuse_cut"] == 0.
        assert log["import_limit"]["caused"][:2] == [0, 0] and log["import_limit"]["worsened"][0] == 0
    assert most(data, passive) == 0.
    assert most(data, sim.hours(0, START+24)) <= BATCH_TOL


# ------------------------------------------------------------------ V3
@pytest.mark.parametrize("layout,draw", CASES, ids=IDS)
def test_v3_random_orders_keep_every_battery_within_its_limits(layout, draw):
    """Random orders inside and outside the hour's ranges, both signs: in every quarter-hour each battery's power is
    within [-P, P] and its charge within [0, E], recomputed from what the meters see (executed net power minus the net
    power before the battery), and the import never above max(limit, the counterfactual) (correction 1); the log's
    counters agree (0). The orders' rebound shows at meters and hours without an order."""
    f, sim = case(layout, draw)
    w = world(layout, draw)
    B = w.B
    data, hourly, hours = live_day(w, sim, np.random.default_rng([81, draw, len(layout)]))
    beyond = short = rebound = 0
    for h, (dp, u, log, tr) in enumerate(hours):
        rows = slice(4*(START+h), 4*(START+h)+4)
        executed = (sim.p[rows]+dp)*BASE_KW
        assert float(np.abs(executed-tr["executed"]).max()) <= 1e-12
        b = executed-B.pre[rows]                                 # no anti-export device: the battery's power
        assert np.all(np.abs(b) <= B.bat+TOL), h
        soc = tr["soc0"]+.25*np.cumsum(b, axis=0)
        assert float(np.abs(soc-tr["soc"]).max()) <= 1e-9
        assert soc.min() >= -TOL and np.all(soc <= B.kwh+TOL), h
        cf, s = [], tr["soc0"].copy()                            # the counterfactual: the controller alone
        for k in range(4):
            x, s = B.step(4*(START+h)+k, s)
            cf.append(x)
        assert np.array_equal(np.array(cf), tr["counterfactual"])
        assert np.all(executed <= np.maximum(w.limit, np.array(cf))+TOL), h
        assert log["violations"] == [0, 0, 0]
        committed = 0. if u is None else hh.flat_cost(u)        # the order's at the flat prices (not offers here)
        assert log["kwh_delivered"] <= log["kwh_accepted"]+1e-4 and log["settled"] <= committed+1e-9
        if u is not None:
            up, down = log["offered_up"], log["offered_down"]
            beyond += sum(abs(u[i])*BASE_KW > (up if u[i] > 0 else down).get(int(i), 0.)+1e-3 for i in np.flatnonzero(u))
            short += log["kwh_short"] > 1e-6
        quiet = np.ones(f.n, bool) if u is None else u == 0
        rebound += int(np.any(dp[:, quiet] != 0.))
    assert beyond and short and rebound                          # the limits and the rebound were exercised


# ------------------------------------------------------------------ V4
@pytest.mark.parametrize("layout,draw", CASES, ids=IDS)
def test_v4_a_meter_without_a_battery_offers_and_delivers_nothing(layout, draw):
    f, sim = case(layout, draw)
    w = world(layout, draw)
    plain = np.flatnonzero(~w.B.is_mg)
    assert len(plain) and np.all(w.room[plain] == 0.)
    for h in range(24):
        menu = w.menu(h)
        up, down = hour_ranges(w)
        assert np.all(up[plain] == 0.) and np.all(down[plain] == 0.) and not set(menu) & set(plain.tolist())
        top = w.room*(1+1e-12)                                   # kW to pu and back: an ulp
        assert np.all(up >= 0.) and np.all(down >= 0.) and np.all(up <= top) and np.all(down <= top)
        u = np.zeros(f.n)
        u[plain] = (-1.)**h*3./BASE_KW
        dp, _, log = w.deliver(h, u)
        assert np.all(dp[:, plain] == 0.), h
        assert all(log["delivered"][int(i)] == [0., 0., 0., 0.] for i in plain)
        assert log["kwh_delivered"] == 0. and log["settled"] == 0. and log["kwh_short"] == log["kwh_accepted"]
        assert "committed" not in log and log["at_limit"] == dict(battery_power=0, battery_charge=0)


# ------------------------------------------------------------------ V5
@pytest.mark.parametrize("layout,draw", CASES, ids=IDS)
def test_v5_offers_use_no_future_information(layout, draw):
    """At hours 6, 13 and 19 of a day of random orders: the actual net power before the battery changed for the hour
    and every later quarter-hour leaves the hour's ranges as they were (the forecast reads earlier days, the charge the
    hours before), while the hour's delivery uses the actual net power."""
    f, sim = case(layout, draw)
    w = world(layout, draw)
    rng = np.random.default_rng([5, draw, len(layout)])
    noise = np.random.default_rng(55)
    for h in range(20):
        w.menu(h)
        if h in (6, 13, 19):
            up, down = hour_ranges(w)
            menu = w.offers
            other = copy.copy(w)                                 # the same charge and simulator, its own batteries
            other.B = copy.copy(w.B)
            t0 = 4*(START+h)
            other.B.pre = w.B.pre.copy()
            other.B.pre[t0:] += noise.normal(0., 2., other.B.pre[t0:].shape)
            other.last = None
            assert other.menu(h) == menu                         # the same offers (and the same ranges)
            assert all(np.array_equal(a, b) for a, b in zip(hour_ranges(other), (up, down))), h
            u = random_order(w, rng, h)
            u = np.where(w.room > 0, -w.room, 0.) if u is None else u
            assert not np.array_equal(other.deliver(h, u)[0], w.deliver(h, u)[0])
        else:
            w.deliver(h, random_order(w, rng, h))


# ------------------------------------------------------------------ V6: the day's own loop
SIGMA2 = {}                                     # the passive day's noise variance, computed once (day_setup)


@pytest.fixture
def day_setup(monkeypatch):
    """probe_cert.probe_day on M2p_1 s81 (5 + 1) with the registered budget, reduced so that the day's loop runs in
    seconds: one question (the start tree again: open every hour, no MIQP), and the noise variance of the saturated
    model computed once, on the passive days, and kept all day (each hour's least squares takes 10-60 s)."""
    from ptid.method import model as model_module
    mc.probe_settings((12, 2000, 30000, 20000))
    f, sim = case("M2p", 1)
    tree = [tuple(C) for C in f.truth()[0]]
    monkeypatch.setattr(P, "ask", lambda model, T, *a, **k: {"T": T, "R": list(T)})
    real = model_module.saturated_sigma2

    def once(*a, **k):
        if "s" not in SIGMA2:
            SIGMA2["s"] = real(*a, **k)
        return SIGMA2["s"]

    monkeypatch.setattr(model_module, "saturated_sigma2", once)
    yield f, sim, tree
    mc.probe_settings((12, 2000, 30000, 20000))                  # the registered budget again (NOORD set no CNY)


def test_v6_probe_day_orders_from_the_hours_menu(day_setup, monkeypatch):
    """The order code receives each hour's menu (OF, 2026-12-19: Microgrids' own offers, k/4 of the hour's ranges;
    until then the ranges, Microgrids.hour_ranges) with the battery power as up and down, which the questions keep;
    meter 50 (F1's first case) ordered at its largest offer each hour stays within its range and every limit, and
    the hour's cost is that offer's."""
    f, sim, tree = day_setup
    w = hh.world(f, sim, START)
    assert hh.WORLD == "battery" and type(w) is hh.Microgrids
    seen = []
    rated = w.rating()

    def order(model, pred, lead, delta, fc, up, down, cap, budget, weight=None, offers=None):
        seen.append(offers is w.offers and offers == hh.Microgrids.menu_of(w.last[1], w.last[2])
                    and np.array_equal(up, rated[0]) and np.array_equal(down, rated[1]))
        u = np.zeros(len(up))
        if 50 in offers:
            u[50] = max(offers[50], key=lambda o: abs(o[0]))[0]
        return (u if np.any(u) else None), dict(rule="test")

    monkeypatch.setattr(P, "order", order)
    data, log, _, _ = P.probe_day(f, sim, sim.hours(0, START), tree, START, world=w)
    assert len(seen) == 24 and all(seen)
    rated = w.rating()[0][50]*BASE_KW
    assert any(e["delivery"]["offered_up"][50] < rated-1e-3 or e["delivery"]["offered_down"][50] < rated-1e-3
               for e in log)                                     # the ranges are not the battery's power
    assert sum(1 for e in log if e["order"]) >= 6
    for e in log:
        dl = e["delivery"]
        assert dl["violations"] == [0, 0, 0]
        if e["order"]:
            kw = e["order"][50]*BASE_KW
            assert abs(kw) <= dl["offered_up" if kw > 0 else "offered_down"][50]+1e-3
            price = hh.prices()[0 if kw > 0 else 1]
            assert abs(e["cost"]-abs(dl["accepted"][50])*price) <= 1e-9*e["cost"]    # the offer's flat CNY


def test_v6_random_and_noord_days_go_through_the_world(day_setup, monkeypatch):
    """The random baseline (probe_cert.RANDOM) orders the hour's offers (within its ranges); NOORD (a daily budget of
    0) orders nothing, and its data are the passive day's."""
    f, sim, tree = day_setup
    w = hh.world(f, sim, START)
    got, deliver = [], w.deliver

    def record(h, u):
        got.append((hour_ranges(w), u, w.offers))
        return deliver(h, u)

    monkeypatch.setattr(w, "deliver", record)
    monkeypatch.setattr(P, "RANDOM", dict(plan={h: 400. for h in range(24)}, rep=0))
    data, log, _, _ = P.probe_day(f, sim, sim.hours(0, START), tree, START, world=w)
    ordered = [(r, u, o) for r, u, o in got if u is not None]
    assert len(got) == 24 and len(ordered) >= 12
    for (up, down), u, offers in ordered:
        assert np.all(u <= up+1e-12) and np.all(-u <= down+1e-12) and np.all(u[~w.B.is_mg] == 0.)
        assert all(any(a == u[i] for a, _ in offers[int(i)]) for i in np.flatnonzero(u))     # an offer, not resized
    assert all(e["delivery"]["violations"] == [0, 0, 0] for e in log)
    monkeypatch.setattr(P, "RANDOM", None)
    mc.probe_settings((12, 2000, 0, 20000))                      # NOORD: no CNY for the day
    data, log, _, _ = P.probe_day(f, sim, sim.hours(0, START), tree, START)
    assert all(e["order"] is None for e in log)
    passive = sim.hours(0, START)
    for h in range(24):
        passive = join(passive, sim.hours(START+h, 1))
    assert most(data, passive) == 0. and most(data, sim.hours(0, START+24)) <= BATCH_TOL


# ------------------------------------------------------------------ the review of 4538c48
def test_one_probing_day_per_passive_history():
    """F1: an M case in the battery world runs one probing day (its world starts from the passive charge); a second
    day is refused before any work, in split_rung, one and the rebuilds, while the A set, the earlier worlds and one
    day pass."""
    f, _ = case("M2p", 1)
    a = mc.make_main("A2s2", 81, 1, "dev")
    P.battery_days(f, 1, "battery")
    for g, kind in ((f, "menus"), (f, "flat"), (a, "battery")):
        P.battery_days(g, 3, kind)
    with pytest.raises(NotImplementedError, match="one day"):
        P.battery_days(f, 2, "battery")
    mc.probe_settings((12, 2000, 30000, 20000))
    assert hh.WORLD == "battery"
    with pytest.raises(NotImplementedError):
        P.split_rung(f, 2)
    with pytest.raises(NotImplementedError):
        P.one(f, None, (1, 2))
    bad = dict(switches=P.run_switches(), days=[dict(hourly=[]), dict(hourly=[])])
    pb = diagnostic("probed_baselines")
    with pytest.raises(NotImplementedError):
        pb.probed_data(replace(f, hours=START+48), bad)
    assert mc.world_kind(()) == "battery" and mc.world_kind(("menus_world",)) == "menus"
    assert mc.world_kind(("flat_world", "share20")) == "flat"


def test_import_counter_needs_a_contracted_import():
    """F4: a DER kind without a contracted import ("mg": no import_kw, as mg_net) counts no import violation, even with
    every microgrid ordered at its battery power each hour; the import report still reads the fuse."""
    f, _ = case("M2p", 1)
    g = replace(f, der="mg")
    w = hh.world(g, Simulator(g), START, "battery")
    assert type(w) is hh.Microgrids and w.B.imp is None and w.limit[0] == g.fuse_kw()
    rng = np.random.default_rng(3)
    mg = np.flatnonzero(w.B.is_mg)
    for h in range(24):
        w.menu(h)
        u = np.zeros(g.n)
        u[mg] = rng.choice((-1., 1.), len(mg))*w.room[mg]
        assert w.deliver(h, u)[2]["violations"] == [0, 0, 0], h


@pytest.mark.parametrize("broken", ("power", "charge"))
def test_battery_limits_are_asserted(monkeypatch, broken):
    """F5: a quarter-hour with a battery outside [-P, P] or a charge outside [0, E] stops the day (V3: asserted and
    counted); the import term stays counted only."""
    w = world()
    step = w.B.order_step

    def bad(t, sa, sb, delta, pre=None, parts=None):
        na, sa, nb, sb = step(t, sa, sb, delta, pre, parts)
        if broken == "power":
            parts["b"] = parts["b"]+2*w.B.bat
        else:
            sa = sa+w.B.kwh+1.
        return na, sa, nb, sb

    w.menu(0)
    monkeypatch.setattr(w.B, "order_step", bad)
    with pytest.raises(AssertionError, match="outside its limits"):
        w.deliver(0, None)


def diagnostic(name):
    """A module of experiments/node_miqp/diagnostics."""
    path = Path(__file__).resolve().parents[2]/"experiments"/"node_miqp"/"diagnostics"/f"{name}.py"
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_replays_say_when_an_m_row_changes_world():
    """F7: day_replay names the M rows whose world changes (an old "menus" row replayed in the battery world), not
    those replayed in their own world (+menus_world) nor the A rows (the same homes in both)."""
    dr = diagnostic("day_replay")
    menus = {"world": {"kind": "menus"}}
    rows = [dict(feeder="main_edp_dev_M2p_1_n74_s81", splits={"1": dict(switches=menus)}),
            dict(feeder="main_edp_dev_M1_0_n44_s81", switches=["menus_world"], splits={"1": dict(switches=menus)}),
            dict(feeder="main_edp_dev_A1_0_n52_s81", splits={"1": dict(switches=menus)}),
            dict(feeder="main_edp_dev_M0_1_n60_s81", splits={"1": dict(switches={"world": {"kind": "battery"}})})]
    assert dr.world_changes(rows, 1) == {("menus", "battery"): ["main_edp_dev_M2p_1_n74_s81"]}
    assert dr.world_changes(rows, 1, [["+menus_world"]]) == {("battery", "menus"): ["main_edp_dev_M0_1_n60_s81"]}


# ------------------------------------------------------------------ V7
@pytest.mark.parametrize("layout,draw", CASES, ids=IDS)
def test_v7_rebuild_day_equals_the_live_day(layout, draw):
    """A logged random-order day of the new kind (the hourly log as probing_day writes it, through JSON) is rebuilt by
    probe_cert.rebuild_day as it ran: the batteries run again from the passive history with the accepted kW the
    delivery log holds unrounded."""
    f, sim = case(layout, draw)
    data, hourly, _ = live_day(world(layout, draw), sim, np.random.default_rng([7, draw, len(layout)]))
    assert hh.kind_of({"world": {"kind": "battery"}}) == "battery"
    rebuilt = P.rebuild_day(f, Simulator(f), sim.hours(0, START), START, hourly, "battery")
    assert most(rebuilt, data) <= 1e-12


def old_rebuild(f, sim, data, hourly, kind):
    """rebuild_day's loop as it was before the battery world (ea6c5b7)."""
    w = hh.world(f, sim, START, kind)
    w.hold_room = False
    for e in hourly:
        o, u = e.get("order") or {}, None
        if o:
            u = np.zeros(f.n)
            for i, a in o.items():
                u[int(i)] = a/BASE_KW
        w.menu(e["hour"])
        dp, dq, _ = w.deliver(e["hour"], w.snap(u))
        data = join(data, sim.hours(START+e["hour"], 1, dp, dq))
    return data


@pytest.mark.parametrize("kind", ("menus", "flat"))
def test_v7_old_rows_rebuild_as_before(kind):
    """A logged M day of the old worlds rebuilds as before: "menus" with Rooms (orders above the room and at homes
    without a battery delivered as the day did), "flat" held over the hour."""
    f, sim = case("M2s", 1)
    room = hh.mg_rating(f)[0]
    mg, plain = np.flatnonzero(room > 0), np.flatnonzero(room == 0)
    hourly = [dict(hour=h, order=None if h % 3 == 2 else {str(mg[h % len(mg)]): (-1.)**h*room[mg[h % len(mg)]]*BASE_KW,
                                                           str(plain[h % len(plain)]): 2.5})
              for h in range(24)]
    data = P.rebuild_day(f, Simulator(f), sim.hours(0, START), START, hourly, kind)
    assert most(data, old_rebuild(f, sim, sim.hours(0, START), hourly, kind)) == 0.


def test_v7_a_set_is_the_same_in_both_worlds():
    """The A set's homes are the same participants in "menus" and "battery": a logged day with menu orders rebuilds to
    the same data under either kind."""
    f, sim = case.__wrapped__("A2s2", 1)
    w = hh.world(f, sim, START, "battery")
    assert type(w) is hh.Households
    hourly = []
    for h in range(24):
        menu = w.menu(h)
        i = sorted(menu)[h % len(menu)]
        a = menu[i][-1][0]
        u = np.zeros(f.n)
        u[i] = a
        w.deliver(h, u)
        hourly.append(dict(hour=h, order={str(i): round(a*BASE_KW, 6)}))
    a = P.rebuild_day(f, Simulator(f), sim.hours(0, START), START, hourly, "battery")
    b = P.rebuild_day(f, Simulator(f), sim.hours(0, START), START, hourly, "menus")
    assert most(a, b) == 0. and most(b, old_rebuild(f, sim, sim.hours(0, START), hourly, "menus")) == 0.


def test_world_switches():
    """main_cases' probing switches choose the world (default "battery"; menus_world and flat_world for the earlier
    ones) and the rows record it."""
    for switches, kind in (((), "battery"), (("menus_world",), "menus"), (("flat_world",), "flat")):
        mc.probe_settings((12, 2000, 30000, 20000), switches)
        world = P.run_switches()["world"]
        assert hh.WORLD == kind and world["kind"] == kind
        assert world.get("battery_world") == (hh.battery_world() if kind == "battery" else None)
    assert hh.battery_world()["version"] == hh.BATTERY_VERSION == 2          # 2: OF's menus (1: D20's ranges)
    mc.probe_settings((12, 2000, 30000, 20000))
    with pytest.raises(AssertionError):
        hh.world(*case("M2p", 1), START, "rooms")
