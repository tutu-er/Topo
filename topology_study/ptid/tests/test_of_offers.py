"""OF's offer formation (EXPERIMENTS.md, "Offer formation and cleanup (OF)", finding 1): every participant forms its
own discrete menu from its state before any network limit or budget, and the operator (probe_order_exact.menu) drops
an offer outside every tree's voltage band, the transformer or the budget without resizing it. The A set's homes
(households.Households) did so already; the M set's microgrids (households.Microgrids, the battery world) now form
k / SIZES of each way's holdable range at the flat prices, none below MIN_KW, where the order code cut the ranges
after clipping them to the band, the budget and the transformer (probe.feasible_blocks). Delivery, the charge and
pay-as-delivered settlement are unchanged. Checks: the M menu from known ranges and on a real hour; the operator's
filter; the A menus as before (REF, the commit before OF, loaded from git: byte for byte); PROP's, RAND-H's, RAND-F's,
EXC's and phase Q's orders on an A and an M case of seed 81 at 5 + 1 through the same path, each order made of kept
offers within the budget, the power cap and the homes limit; the delivered energy and the settled CNY of an M hour.
PTID_P0_STRICT=1: a test that needs git's REF fails instead of being skipped. Run from topology_study:
    python -m pytest -q ptid/tests/test_of_offers.py"""
from dataclasses import replace
import os
from pathlib import Path
import subprocess
from types import ModuleType, SimpleNamespace

import numpy as np
import pytest

from ptid.method import probe
from ptid.runs import households as hh, main_cases as mc, node_probe, node_probe2, probe_cert as P
from ptid.runs import probe_order_exact as poe
from ptid.runs.node_study import BASE_KW, Simulator, join, model_of

REF = "71769df"                                   # the branch's base: the day before OF
START = 120                                       # a 5 + 1 case's probing day
BUDGET = (12, 2000, 30000, 20000)                 # the registered budget (homes, CNY an hour, a day, psi m)
STRICT = os.environ.get("PTID_P0_STRICT") == "1"


@pytest.fixture(autouse=True)
def registered():
    mc.probe_settings(BUDGET)
    yield
    mc.probe_settings(BUDGET)


def case(layout, draw):
    f = replace(mc.make_main(layout, 81, draw, "dev"), hours=START+24)
    return f, Simulator(f)


def ref_module(path, name):
    """A module of the checkout as of REF, loaded from git under its own name; skipped without git (failed under
    PTID_P0_STRICT=1)."""
    root = Path(__file__).resolve().parents[3]
    try:
        src = subprocess.run(["git", "show", f"{REF}:topology_study/{path}"], cwd=root, capture_output=True,
                             text=True, check=True, encoding="utf-8").stdout
    except (OSError, subprocess.CalledProcessError):
        if STRICT:
            pytest.fail(f"git or commit {REF} not available (PTID_P0_STRICT=1: no skip)")
        pytest.skip(f"git or commit {REF} not available")
    mod = ModuleType(name)
    mod.__file__ = str(root/"topology_study"/path)
    exec(compile(src, f"{path}@{REF}", "exec"), mod.__dict__)
    return mod


# ------------------------------------------------------------------ the M menu
def test_m_menu_from_known_ranges():
    """k / SIZES of each way's range (kW), k = 1..SIZES, down then up, at the flat prices (CNY per kWh times the kWh of
    the hour); a size below MIN_KW is not made; a meter with no range offers nothing."""
    up, down = np.array([0., .02, 2., 0.]), np.array([0., .005, 1., .3])
    p_up, p_down = hh.prices()
    menu = hh.Microgrids.menu_of(up, down)
    assert sorted(menu) == [1, 2, 3] and hh.SIZES == 4 and hh.MIN_KW == .01
    assert menu[1] == [(q/BASE_KW, q*p_up) for q in (.02*2/4, .02*3/4, .02*4/4)]      # .005 kW up and all down: dust
    assert menu[2] == [(-q/BASE_KW, q*p_down) for q in (.25, .5, .75, 1.)]+[(q/BASE_KW, q*p_up) for q in (.5, 1., 1.5, 2.)]
    assert menu[3] == [(-q/BASE_KW, q*p_down) for q in (.3*1/4, .3*2/4, .3*3/4, .3*4/4)]
    assert all(abs(c-abs(a)*BASE_KW*(p_up if a > 0 else p_down)) <= 1e-12*c for opts in menu.values() for a, c in opts)


def test_m_menu_on_a_real_hour():
    """M2p_1 s81, the probing day's hours 0-2 from the passive charge: menu(h) is the microgrids' own menu of the
    hour's ranges (kept for committed; offers_at the same without keeping it), within each battery's power, none at a
    plain home, none below MIN_KW; the hour's ranges, the charge and delivery are D20's (ranges as before)."""
    f, sim = case("M2p", 1)
    w = hh.world(f, sim, START)
    assert type(w) is hh.Microgrids
    plain = set(np.flatnonzero(~w.B.is_mg).tolist())
    for h in range(3):
        peek = w.offers_at(h)
        assert w.offers is None or w.last[0] != h
        menu = w.menu(h)
        _, up, down = w.last
        assert menu is w.offers and menu == peek == hh.Microgrids.menu_of(up, down)
        assert menu and not set(menu) & plain
        for i, opts in menu.items():
            kw = [a*BASE_KW for a, _ in opts]
            assert all(abs(x) >= hh.MIN_KW-1e-12 and abs(x) <= w.room_kw[i]*(1+1e-12) for x in kw)
            want = [s*r*k/hh.SIZES for s, r in ((-1., down[i]), (1., up[i])) for k in range(1, hh.SIZES+1)
                    if r*k/hh.SIZES >= hh.MIN_KW]
            assert len(kw) == len(want) and all(abs(x-y) <= 1e-12*max(1., abs(y)) for x, y in zip(kw, want))
        u = np.zeros(f.n)
        i = sorted(menu)[0]
        u[i] = menu[i][-1][0]
        assert w.committed(u) == menu[i][-1][1]
        with pytest.raises(AssertionError, match="not one of its offers"):
            w.committed(u*.999)                          # an order is an offer, never a resized one
        w.deliver(h, u)


# ------------------------------------------------------------------ the operator
def synthetic_hour(n=6, seed=0):
    """A small hour with each meter's menu of four sizes each way (as a participant forms it), two trees whose voltages
    move strongly with an order at meters 0 and 1 (a tight band there) and little elsewhere, and the PCC 0.025 pu
    below the transformer."""
    rng = np.random.default_rng(seed)
    offers = {i: [(s*k*.01, round(k*(1.+i/10)*(1. if s > 0 else 3.), 2)) for s in (-1., 1.) for k in (1, 2, 3, 4)]
              for i in range(n)}
    scale = np.where(np.arange(n) < 2, 8., .1)
    dy = lambda: np.diag(scale*rng.uniform(.5, 1.5, n))+rng.uniform(0., .01, (n, n))
    trees = [dict(y=np.zeros(n), dy=dy()), dict(y=np.zeros(n), dy=dy())]
    return SimpleNamespace(model=SimpleNamespace(n=n, sigma2=1e-6), lead=trees[0], rivals={"R": trees[1]},
                           forecast=dict(v0sq=1., pcc=node_probe.PS.transformer-.025), up=np.full(n, .04),
                           down=np.full(n, .04), max_total=1., offers=offers)


def test_the_operator_drops_and_never_resizes():
    """probe_order_exact.menu with the participants' menus: every offer kept is one of them exactly (no new size), an
    offer is dropped exactly when it leaves a tree's band, passes the transformer (up) or costs more than the budget,
    and the room-based blocks (probe.feasible_blocks, which resize) are never read."""
    c = synthetic_hour()
    ps = node_probe.PS
    budget = 9.
    groups = poe.menu(c, budget)
    trees = [c.lead, *c.rivals.values()]
    why = {"band": 0, "transformer": 0, "budget": 0, "kept": 0}
    for i, opts in c.offers.items():
        kept = groups.get(i, [(0., 0.)])
        assert kept[0] == (0., 0.) and all(o in opts for o in kept[1:])
        assert [o for o in opts if o in kept[1:]] == kept[1:]                            # in the participant's order
        for a, cst in opts:
            sign = 1. if a > 0 else -1.
            low, high = probe.band_interval(trees, i, sign, c.forecast, c.model.sigma2, ps)
            band = low <= abs(a) <= high
            trafo = sign < 0 or abs(a) <= ps.transformer-c.forecast["pcc"]
            ok = band and trafo and cst <= budget
            assert ((a, cst) in kept[1:]) == ok, (i, a, cst)
            why["kept" if ok else "band" if not band else "transformer" if not trafo else "budget"] += 1
    assert all(why.values()), why                                    # each cause and keeping seen
    blocks = probe.feasible_blocks
    try:
        probe.feasible_blocks = None
        assert poe.menu(c, budget) == groups
    finally:
        probe.feasible_blocks = blocks


# ------------------------------------------------------------------ the A set as before
def test_a_menus_as_before():
    """The A set's homes form the same menus as before OF, byte for byte (repr), hour by hour through a day with an
    order every hour (the states carried), and deliver the same (the log: settled at full precision since OF's point
    7, REF's to 0.001 CNY, and the device limits it adds, point 6)."""
    old = ref_module("ptid/runs/households.py", "households_of_ref")
    f, sim = case("A1", 0)
    new, ref = hh.world(f, sim, START), old.world(f, sim, START)
    assert type(new) is hh.Households and type(ref).__name__ == "Households"
    for h in range(24):
        a, b = new.menu(h), ref.menu(h)
        assert repr(a) == repr(b) and repr(new.offers_at(h)) == repr(ref.offers_at(h)), h
        i = sorted(a)[h % len(a)]
        u = np.zeros(f.n)
        u[i] = a[i][(h*3) % len(a[i])][0]
        assert new.committed(u) == ref.committed(u)
        x, y = new.deliver(h, u), ref.deliver(h, u)
        log = {k: v for k, v in x[2].items() if k != "at_limit"}            # OF's point 6: the device limits logged
        assert np.array_equal(x[0], y[0]) and np.array_equal(x[1], y[1]), h
        assert dict(log, settled=round(log["settled"], 3)) == y[2], h       # point 7: settled unrounded (REF: 0.001)
        assert set(x[2]["at_limit"]) == {"battery_power", "battery_charge", "load_energy"}


# ------------------------------------------------------------------ the orders on real hours
SIGMA2 = {}


@pytest.fixture
def once_sigma2(monkeypatch):
    """The saturated model's noise variance computed once per case and kept (each hour's least squares takes
    10-60 s), as test_p0_baselines' day fixture does."""
    from ptid.method import model as model_module
    real, current = model_module.saturated_sigma2, {}

    def once(*a, **k):
        if current["name"] not in SIGMA2:
            SIGMA2[current["name"]] = real(*a, **k)
        return SIGMA2[current["name"]]

    monkeypatch.setattr(model_module, "saturated_sigma2", once)
    return current


def offer_of(groups, i, a):
    return any(x == a for x, _ in groups.get(int(i), [])[1:])


@pytest.mark.parametrize("layout,draw", [("A1", 0), ("M2p", 1)], ids=["A1_0", "M2p_1"])
def test_every_order_is_kept_offers_within_the_limits(once_sigma2, monkeypatch, layout, draw):
    """A/M equivalence and procurement feasibility: on A1_0 (Households) and M2p_1 (Microgrids) s81 at 5 + 1, hours
    0-2 of the day (the leader the true tree, three rivals each without one of its largest inner lines, each
    shortfall 2 above its passive evidence of the hour), PROP's order (probe_cert.order), RAND-H's and RAND-F's (fill_order, repair) and EXC's (exc_order) at
    a target of 400 CNY, and phase Q's random order go through the same path for both sets: the participants' menus
    (world.menu) and the operator's filter (probe_order_exact.menu), never the room-based blocks; each u_i is an offer
    the operator kept, the committed CNY (the world's, offer by offer) within the budget (the target for the
    baselines), summed |u| within the power cap, at most HOMES participants, every tree's band held (baseline_ok).
    PROP's order is delivered and the day's data carried to the next hour."""
    f, sim = case(layout, draw)
    once_sigma2["name"] = f.name
    monkeypatch.setattr(probe, "feasible_blocks", lambda *a, **k: pytest.fail("room-based blocks read"))
    data = sim.hours(0, START)
    model, load = model_of(data)
    truth = [tuple(C) for C in f.truth()[0]]
    inner = sorted((C for C in truth if 2 <= len(C) < f.n), key=len, reverse=True)[:3]
    trees = {"T": node_probe2.on_leaves(truth, model),
             **{f"R{j}": node_probe2.on_leaves([C for C in truth if C != L], model) for j, L in enumerate(inner)}}
    w = hh.world(f, sim, START)
    assert type(w) is (hh.Microgrids if layout.startswith("M") else hh.Households)
    up, down = w.rating()
    cap = P.order_cap(data, f)
    budget, target = 2000., 400.
    made = {}
    for h in range(3):
        model, _ = model_of(data, load=load)
        offers = w.menu(h)
        assert isinstance(offers, dict) and offers
        fc = dict(probe.forecast(data, *P.leaf_flows(data, model), START+h), tan=w.tan)
        pred = {k: probe.prediction(model, T, fc) for k, T in trees.items()}
        seps = {k: probe.separation(pred["T"], pred[k], model.sigma2) for k in trees if k != "T"}
        delta = {k: e+2. for k, e in P.evidence(seps, np.zeros(model.n)).items()}    # 2 above the passive hour
        c = SimpleNamespace(model=model, lead=pred["T"], rivals={k: pred[k] for k in delta}, forecast=fc, up=up,
                            down=down, max_total=cap, offers=offers)
        groups = poe.menu(c, budget)
        u, info = P.order(model, pred, "T", delta, fc, up, down, cap, budget, None, offers)
        assert info["offered"] == sum(len(o) for o in offers.values())
        assert info["kept"] == sum(len(g)-1 for g in groups.values()) <= info["offered"]
        orders = dict(PROP=(u, budget), RANDH=(P.fill_order(c, budget, target, P.baseline_seed(f.name, 1, 1, h),
                                                            repair=True)[0], target),
                      RANDF=(P.fill_order(c, budget, target, P.baseline_seed(f.name, 1, 2, h), repair=True)[0], target),
                      EXC=(P.exc_order(c, budget, target)[0], target),
                      RANDOM=(P.random_order(c, target, P.random_seed(f.name, 1, h)), target))
        for name, (x, limit) in orders.items():
            if x is None:
                continue
            made[name] = made.get(name, 0)+1
            assert all(offer_of(groups, i, x[i]) for i in np.flatnonzero(x)), (name, h)
            assert w.committed(x, offers) <= limit+1e-9, (name, h)
            assert float(np.abs(x).sum()) <= cap+1e-12 and np.count_nonzero(x) <= poe.HOMES, (name, h)
            assert P.baseline_ok(c, x), (name, h)
        dp, dq, _ = w.deliver(h, u)
        data = join(data, sim.hours(START+h, 1, dp, dq))
    assert set(made) == {"PROP", "RANDH", "RANDF", "EXC", "RANDOM"}, made


# ------------------------------------------------------------------ delivery and settlement of an M hour
def test_m_hour_delivery_and_settlement():
    """A toy M hour (M2p_1 s81, the day's hour 0): two microgrids each take an offer of the hour's menu (the largest
    up, the largest down); committed is the offers' CNY (the flat cost); the delivered energy per meter is the executed
    minus the counterfactual net power in the accepted direction, and settled is the flat price times min(delivered,
    accepted) for each; every battery within [-P, P] and its charge within [0, E]."""
    f, sim = case("M2p", 1)
    w = hh.world(f, sim, START)
    menu = w.menu(0)
    ups = [i for i in sorted(menu) if menu[i][-1][0] > 0]
    downs = [i for i in sorted(menu) if menu[i][0][0] < 0 and i not in ups[:1]]
    assert ups and downs
    u = np.zeros(f.n)
    u[ups[0]], u[downs[0]] = menu[ups[0]][-1][0], menu[downs[0]][0][0]
    committed = w.committed(u)
    assert committed == menu[ups[0]][-1][1]+menu[downs[0]][0][1] and abs(committed-hh.flat_cost(u)) <= 1e-9
    _, _, log = w.deliver(0, u)
    tr = w.trace
    deliv = tr["executed"]-tr["counterfactual"]                     # kW per quarter-hour
    p_up, p_down = hh.prices()
    acc = u*BASE_KW
    settled = kwh = 0.
    for i in (ups[0], downs[0]):
        e_del = hh.DT*float(np.clip(np.sign(acc[i])*deliv[:, i], 0., None).sum())
        settled += (p_up if acc[i] > 0 else p_down)*min(e_del, abs(acc[i]))
        kwh += min(e_del, abs(acc[i]))
        assert log["accepted"][i] == acc[i]
    assert abs(log["settled"]-settled) <= 1e-9 and abs(log["kwh_delivered"]-kwh) <= 1e-4    # settled unrounded
    assert log["settled"] <= committed+1e-9 and "committed" not in log      # one committed: the order's (point 7)
    assert set(log["at_limit"]) == {"battery_power", "battery_charge"} and min(log["at_limit"].values()) >= 0
    assert np.all(np.abs(tr["battery"]) <= w.B.bat+hh.LIMIT_TOL)
    assert tr["soc"].min() >= -hh.LIMIT_TOL and np.all(tr["soc"] <= w.B.kwh+hh.LIMIT_TOL)
    assert log["violations"][:2] == [0, 0]
