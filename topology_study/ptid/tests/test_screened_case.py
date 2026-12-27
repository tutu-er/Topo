"""The screened real feeders and their EDP-M twins (ptid.runs.screened_case; screened_feeders/PLAN_SF.md of the notes branch, gates 1 to 4 and 8, and
the networks):
  - the customers are those with 0.05 kW or more over the record's first five days, and nothing else changes for them: with loads x 3 a kept customer's
    readings are the unscreened case's to the bit, and the reduced network gives the voltages of the full one with the excluded customers at zero;
  - gate 1: the M case has the household case's customers, network, gross demand, Q, voltages at the head and meters, to the bit; the resources of the two
    configurations of one draw differ, and nothing else does;
  - gate 2: without its resources the M case is the household case, to the bit;
  - gate 3: the batteries step by step give the passive history (1e-12 pu), with power, charge and import in their limits;
  - gate 4: a day without orders gives the passive observations (1e-11 pu); gate 8: a day rebuilt from its log is the live day;
  - the data do not depend on the case's length (5 to 20 days), which ends with the record;
  - sizes are s U(2, 4) kWp and s U(3, 6) kW, 4 hours, for the customers drawn with 0.6; the reference is the development pool's;
  - S3M (2026-12-27): S3's customers, gross demand, Q and meters with SM's microgrids, unscaled sizes, roofs, PV window and noise; s = min(1, 3 E / E_REF), and
    the hour's cap is 25% of the scaled mean gross demand of the history; S2M the same with 2, and its gross demand is twice the recorded one;
  - one rule tells an M case by its name; other seeds, draws and reserved feeders are refused."""
import json
import sys
from dataclasses import replace
from functools import lru_cache
from pathlib import Path

import numpy as np
import pytest

DIAG = Path(__file__).resolve().parents[2]/"experiments"/"node_miqp"/"diagnostics"
if str(DIAG) not in sys.path:
    sys.path.insert(0, str(DIAG))
import edp_wg as W                                         # noqa: E402
from ptid.cases import edp, edp_feeder as E                # noqa: E402
from ptid.runs import feeder_case as FC, households as hh, main_cases as mc, probe_cert as P, screened_case as SC    # noqa: E402
from ptid.runs.node_study import BASE_KW, Simulator, _plain, join    # noqa: E402

pytestmark = pytest.mark.skipif(not (Path(edp.OUT).exists() and E.RUN.exists()), reason="no EDP data here")
FEEDERS = tuple(SC.BASES)
COUNTS = dict(F101=(50, 39, 5), F397=(68, 59, 3), F34=(78, 61, 7), F95=(74, 61, 6), F83=(51, 43, 2), F100=(49, 41, 4), F36=(52, 44, 6))
START = 120
KEYS = ("P", "Q", "Y", "V0sq", "Ppcc")


@pytest.fixture(autouse=True)
def installed():
    W.install()
    yield


@lru_cache(maxsize=None)
def data(layout, draw, hours=192, plain=False):
    f = replace(mc.make_main(layout, 81, draw, "feeder"), hours=hours)
    if plain:
        f = replace(f, der="")
    sim = Simulator(f)
    return f, sim, sim.history()


def same(a, b):
    return set(a) == set(b) and all(np.array_equal(a[k], b[k]) for k in a)


@pytest.mark.parametrize("base", FEEDERS)
def test_customers_and_network(base):
    f = mc.make_main(base+"S", 81, 0, "feeder")
    at, all_ = SC.kept(base), E.customers(SC.BASES[base])
    mean = E.profiles(SC.BASES[base])[:, :120].mean(axis=1)
    assert (len(all_), f.n, len(f.truth()[0])) == COUNTS[base]
    assert sorted(at) == [i for i, m in enumerate(mean) if m >= .05] and [all_[i][0] for i in at] == [c[0] for c in E.customers(f.feeder)]
    assert all(2 <= len(t) < f.n for t in f.truth()[0]) and len(set(f.truth()[0])) == len(f.truth()[0])
    assert all(r >= .5e-3 for _, r, _ in f.roots)


@pytest.mark.parametrize("base", FEEDERS)
@pytest.mark.parametrize("draw", (0, 1))
def test_kept_customers_keep_everything(base, draw):
    """x 3 against the unscreened x 3 case, whose network is reduced from 0.5 milliohm on here too."""
    f, sim, d = data(base+"S3", draw)
    head = SC.BASES[base]
    E.FEEDERS[head+"o"] = dict(E.FEEDERS[head], drop_below=SC.DROP_BELOW)
    old = f.unscreened()
    kids, roots = FC.structure(head+"o")
    old = replace(old, feeder=head+"o", kids=kids, roots=roots, drop=E.spec(head+"o")["drop"])
    assert old.n == COUNTS[base][0] and old.start == 0
    at, wide = list(SC.kept(base)), Simulator(old)
    full = wide.history()
    order = [c[0] for c in E.customers(head+"o")]
    assert order == [c[0] for c in E.customers(head)]
    if draw == 0:                                                   # draw 1 has a noise stream of its own, below
        assert all(np.array_equal(full[k][:, at], d[k]) for k in ("P", "Q")) and np.array_equal(full["V0sq"], d["V0sq"])
    else:
        assert not np.array_equal(full["P"][:, at], d["P"])
        assert np.allclose(full["P"][:, at], d["P"], rtol=.05, atol=0)
    assert np.array_equal(wide.p[:, at], sim.p) and np.array_equal(wide.q[:, at], sim.q) and np.array_equal(wide.v0, sim.v0)
    assert np.array_equal(old.services()[at], f.services())
    p, q = np.zeros_like(wide.p), np.zeros_like(wide.q)
    p[:, at], q[:, at] = sim.p, sim.q
    a, b = old.flow(p[:768], q[:768], wide.v0[:768]), f.flow(sim.p[:768], sim.q[:768], sim.v0[:768])
    assert np.abs(a[0][:, at]-b[0]).max() < 1e-12 and np.abs(a[1]-b[1]).max() < 1e-12
    del E.FEEDERS[head+"o"]
    for fn in (E.spec, E.tree, E.customers, E.profiles, E.feeder_loads, FC.structure):
        fn.cache_clear()


@pytest.mark.parametrize("base", FEEDERS)
def test_load_scale_alone(base):
    """x 1 is a third of x 3 wherever the fuse did not cut x 3; everything else is equal."""
    f, a, da = data(base+"S", 1)
    g, b, db = data(base+"S3", 1)
    assert f.scale == 1. and g.scale == mc.LOAD_SCALE == 3. and f.kids == g.kids and f.roots == g.roots
    fuse = np.broadcast_to(np.asarray(g.fuse_kw(), float), (f.n,))/BASE_KW
    assert np.allclose(np.minimum(3*a.p, fuse), b.p, rtol=1e-12, atol=0) and (a.p*BASE_KW <= f.fuse_kw()+1e-9).all()
    assert np.array_equal(a.v0, b.v0) and np.array_equal(f.services(), g.services()) and np.array_equal(da["V0sq"], db["V0sq"])


@pytest.mark.parametrize("base", FEEDERS)
def test_gates_1_and_2(base):
    got = []
    for draw in range(4):
        m, sm, dm = data(base+"SM", draw)
        f, sf, df = data(base+"S", draw % 2)
        assert SC.household(m.name) == f.name and m.der == "mg_balanced" and f.der == "" and (m.physical, m.configuration) == (draw % 2, draw//2)
        assert m.kids == f.kids and m.roots == f.roots and m.truth()[0] == f.truth()[0] and E.customers(m.feeder) == E.customers(f.feeder)
        assert np.array_equal(m.demand()[0], f.demand()[0]) and np.array_equal(m.demand()[1], f.demand()[1])
        assert np.array_equal(sm.q, sf.q) and np.array_equal(sm.v0, sf.v0) and np.array_equal(m.services(), f.services())
        assert np.array_equal(dm["V0sq"], df["V0sq"])
        one = np.ones((4, f.n))
        assert same(sm.meters.read(7, one, one, one, one[:, 0], one[:, 0]+0j), sf.meters.read(7, one, one, one, one[:, 0], one[:, 0]+0j))
        is_mg = m.mg()[0]
        assert np.array_equal(sm.p[:, ~is_mg], sf.p[:, ~is_mg]) and all((sm.p[:, i] != sf.p[:, i]).any() for i in np.flatnonzero(is_mg))
        assert same(data(base+"SM", draw, plain=True)[2], df)       # gate 2
        got.append(m.mg())
    assert not np.array_equal(got[0][1], got[2][1]) and not np.array_equal(got[1][1], got[3][1])


@pytest.mark.parametrize("base", FEEDERS)
def test_sizes(base):
    e = 24*E.profiles(SC.BASES[base]+"s")[:, :120].mean(axis=1)
    s = np.minimum(1., e/SC.E_REF)
    for draw in range(4):
        is_mg, kwp, orient, bat, kwh, tou = data(base+"SM", draw)[0].mg()
        assert np.array_equal(kwp > 0, is_mg) and np.array_equal(bat > 0, is_mg) and np.allclose(kwh, 4*bat) and not tou.any()
        assert (kwp[is_mg] >= 2*s[is_mg]).all() and (kwp[is_mg] <= 4*s[is_mg]).all()
        assert (bat[is_mg] >= 3*s[is_mg]).all() and (bat[is_mg] <= 6*s[is_mg]).all()
        assert .35 < is_mg.mean() < .85


@pytest.mark.parametrize("base", ("F101", "F34", "F95"))
@pytest.mark.parametrize("draw", range(4))
@pytest.mark.parametrize("by", (2, 3))
def test_scaled_microgrids(base, draw, by):
    m, sm, dm = data(f"{base}S{by}M", draw, 144)
    one, s1, _ = data(base+"SM", draw, 144)
    f, sf, df = data(f"{base}S{by}", draw % 2, 144)
    assert SC.household(m.name) == f.name and m.der == one.der == "mg_balanced" and m.scale == by and (m.physical, m.configuration) == (draw % 2, draw//2)
    recorded = data(base+"S", draw % 2, 144)[0].demand()[0]
    cut = ~np.isclose(m.demand()[0], by*recorded, rtol=1e-12, atol=1e-15)
    assert (m.demand()[0][cut] < by*recorded[cut]).all() and cut.mean() < (.02 if base == "F34" else 1e-12)
    assert m.key == one.key and m.kids == f.kids and m.roots == f.roots and m.truth()[0] == f.truth()[0]
    assert np.array_equal(m.demand()[0], f.demand()[0]) and np.array_equal(sm.q, sf.q) and np.array_equal(sm.v0, sf.v0) and np.array_equal(m.services(), f.services())
    assert np.array_equal(dm["V0sq"], df["V0sq"])
    ones = np.ones((4, f.n))
    assert same(sm.meters.read(7, ones, ones, ones, ones[:, 0], ones[:, 0]+0j), sf.meters.read(7, ones, ones, ones, ones[:, 0], ones[:, 0]+0j))
    e = 24*E.profiles(SC.BASES[base]+"s")[:, :120].mean(axis=1)
    a, b = m.mg(), one.mg()
    ratio = np.minimum(1., by*e/SC.E_REF)/np.minimum(1., e/SC.E_REF)
    assert np.array_equal(a[0], b[0]) and np.array_equal(a[2], b[2]) and np.array_equal(a[5], b[5]) and 1. < ratio.max() <= by+1e-12
    assert all(np.allclose(a[i], ratio*b[i], rtol=1e-12, atol=0) for i in (1, 3, 4)) and np.allclose(a[4], 4*a[3])
    pv, pv1 = m.demand()[0]*BASE_KW-hh.Batteries(m).pre[:len(m.demand()[0])], one.demand()[0]*BASE_KW-hh.Batteries(one).pre[:len(one.demand()[0])]
    assert np.allclose(pv, ratio*pv1, rtol=1e-9, atol=1e-9)
    is_mg = a[0]
    assert np.array_equal(sm.p[:, ~is_mg], sf.p[:, ~is_mg]) and same(data(f"{base}S{by}M", draw, 144, plain=True)[2], df)
    h = sm.hours(0, START)
    cap = P.order_cap(h, replace(m, hours=START))
    assert np.isclose(cap, .25*m.demand(0)[0][:4*START].sum(axis=1).mean(), rtol=1e-12) and np.isclose(cap, P.order_cap(h, m), rtol=1e-12)


def test_reference_energy():
    assert abs(SC.reference_kwh()-SC.E_REF) < 5e-5


@pytest.mark.parametrize("base", ("F101", "F34"))
@pytest.mark.parametrize("kind", ("S", "SM"))
def test_length(base, kind):
    """Any length holds the same hours (the voltages to rounding only if a solver were used: here to the bit), and 20 days use no later hour."""
    long = data(base+kind, 1, 480)
    assert long[1].p.shape[0] == 4*480
    for hours in (120, 144, 192):
        d = data(base+kind, 1, hours)[2]
        assert all(np.array_equal(d[k], long[2][k][:hours]) for k in d)


@pytest.mark.parametrize("base, draw", [(b+k, d) for b in ("F101", "F34") for k in ("SM", "S3M", "S2M") for d in (0, 3)]+[("F101S3M", 2), ("F34S3M", 2), ("F95S3M", 1), ("F101S2M", 1), ("F34S2M", 2)])
def test_gates_3_4_and_8(base, draw):
    f, sim, passive = data(base, draw, 144)
    B = hh.Batteries(f)
    nets, socs, _ = B.run(0, B.T, B.kwh/2)
    assert np.abs(nets/BASE_KW-sim.p).max() <= 1e-12 and socs.min() >= -1e-9 and (socs <= B.kwh+1e-9).all()
    b = np.diff(socs, axis=0)*4
    assert (np.abs(b) <= B.bat+1e-9).all()
    over = nets > max(mc.FUSE_KW, 0)+1e-9
    assert not over.any() or (nets[over] <= B.pre[over]+1e-9).all()          # only the demand itself can be above the contract
    w = hh.world(f, sim, START, "battery")
    d = sim.hours(0, START)
    for h in range(24):                                                       # gate 4
        w.menu(h)
        dp, dq, log = w.deliver(h, None)
        assert not np.any(dp) and not np.any(dq)
        d = join(d, sim.hours(START+h, 1, dp, dq))
    assert all(np.abs(d[k]-passive[k]).max() < 1e-11 for k in d)
    rng = np.random.default_rng(5)                                            # gate 8: random offers, then the day from its log
    w, d, hourly = hh.world(f, sim, START, "battery"), sim.hours(0, START), []
    for h in range(24):
        menu, u = w.menu(h), np.zeros(f.n)
        assert all(B.is_mg[i] for i in menu)
        for i in rng.choice(sorted(menu), min(3, len(menu)), replace=False):
            u[i] = menu[int(i)][rng.integers(len(menu[int(i)]))][0]
        dp, dq, log = w.deliver(h, u if u.any() else None)
        assert sum(log["violations"]) == 0
        hourly.append(dict(hour=h, order={int(i): round(u[i]*BASE_KW, 6) for i in np.flatnonzero(u)}, delivery=log))
        d = join(d, sim.hours(START+h, 1, dp, dq))
    again = P.rebuild_day(f, sim, sim.hours(0, START), START, json.loads(json.dumps(hourly, default=_plain)), "battery")
    assert same(d, again) and not np.array_equal(d["P"], passive["P"])


def test_names_and_refusals():
    assert [mc.is_microgrid(x) for x in ("main_edp_dev_M2p_1_n74_s81", "main_edp_dev_A2p_1_n74_s81", "main_edp_feeder_F101SM_3_n39_s81",
                                         "main_edp_feeder_F101S_1_n39_s81", "main_edp_feeder_F397M_0_n68_s81", "main_edp_feeder_FIEEE_0_n55_s81")] \
        == [True, False, True, False, True, False]
    for layout in SC.LAYOUTS:
        for k in range(SC.DRAWS[SC.LAYOUTS[layout][1]]):
            f = mc.make_main(layout, 81, k, "feeder")
            assert f.name == f"main_edp_feeder_{layout}_{k}_n{f.n}_s81" and mc.is_microgrid(f.name) == bool(f.der)
    for bad in ((("F101S", 82, 0)), ("F101S", 81, 2), ("F101SM", 81, 4), ("F101SM", 93, 0), ("F101S3M", 81, 4), ("F101S3M", 82, 0), ("F101S2M", 81, 4), ("F101S2M", 82, 0)):
        with pytest.raises(SystemExit):
            mc.make_main(bad[0], bad[1], bad[2], "feeder")
    assert not {E.FEEDERS[x]["head"] for x in E.FEEDERS} & set(W.HOLD_OUT.values())
