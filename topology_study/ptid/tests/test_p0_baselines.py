"""P0's baselines and controls of Algorithm 2 (2026-12-18; EXPERIMENTS.md "Decisions on the consolidated plan and
phase P0", D6, D8, D22 and NOORD; registered before any row): RAND-H and RAND-F (probe_cert.fill_order: random
participants and directions, each its largest eligible offer, within the hour's target T_h = plan_h + the carry, the
carry on the settled basis), EXC (probe_cert.exc_order: the most sum |u|, then the most CNY, two exact MILPs), NOORD
(diagnostics/noord_starts.py, noord_check.py, participants_check --no-orders), FQ (probe_cert.FREEZE_QUESTIONS) and UW
(STAKES = 0, verified only), and the spend readout (diagnostics/baseline_ratio.py).

Every new behaviour is off by default, and with it off the day is the code's before P0 bit for bit: the probing day
of the branch's base (REF, loaded from git) and today's give the same data, log and targets on a seed-81 day, for the
proposed order and for phase Q's random order, and on a day whose questions are rebuilt. The day-level tests run
probe_cert.probe_day on seed-81 cases at 5 + 1 (hours 120-143) in the corrected world, reduced as test_battery_world's
V6 tests (the questions given, the noise variance computed once, the proposed order replaced by a fixed rule); the
baseline days are also rebuilt from their logs as they ran (V7)."""
import importlib.util
from itertools import product
import json
from dataclasses import replace
from pathlib import Path
import subprocess
from types import ModuleType, SimpleNamespace

import numpy as np
import pytest

from ptid.method.sets import canonical
from ptid.runs import households as hh, main_cases as mc, node_probe, node_probe2, probe_cert as P
from ptid.runs import probe_order_exact as poe
from ptid.runs.node_study import BASE_KW, Simulator, _plain, join

REF = "c37c1b0"                                 # the branch's base: the day before P0's baselines and FQ
START = 120                                     # a 5 + 1 case's probing day
BATCH_TOL = 1e-11                               # pu: hour by hour against one batch (the power flow's floor)
DIAG = Path(__file__).resolve().parents[2]/"experiments"/"node_miqp"/"diagnostics"


def diagnostic(name):
    """A module of experiments/node_miqp/diagnostics (its folder on the path, as the scripts run)."""
    import sys
    if str(DIAG) not in sys.path:
        sys.path.insert(0, str(DIAG))
    spec = importlib.util.spec_from_file_location(name, DIAG/f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


# ------------------------------------------------------------------ synthetic hours
N = 20


def synthetic(cap=1., seed=0, band_tight=False, n=N, sizes=(1, 2, 3, 4)):
    """A synthetic hour (test_random_probing's): n meters with offers each way, the leader and one rival with small
    linear voltage effects (a tight band makes some single offers or combinations infeasible)."""
    rng = np.random.default_rng(seed)
    offers = {i: [(s*k*.01, round(k*(1.+i/10)*(1. if s > 0 else 3.), 2)) for s in (1., -1.) for k in sizes]
              for i in range(n)}
    dy = lambda: np.diag(rng.uniform(.5, 1.5, n))*(8. if band_tight else .1)+rng.uniform(0., .2 if band_tight else
                                                                                         .01, (n, n))
    trees = [dict(y=np.zeros(n), dy=dy()), dict(y=np.zeros(n), dy=dy())]
    return SimpleNamespace(model=SimpleNamespace(n=n, sigma2=1e-6), lead=trees[0], rivals={"R": trees[1]},
                           forecast=dict(v0sq=1., pcc=0.), up=np.full(n, .04), down=np.full(n, .04), max_total=cap,
                           offers=offers)


REGIMES = ((5., 1., False), (40., .05, False), (400., 1., True), (1e4, 1., False))   # target, cap, tight band


def cny(c, u):
    """The committed CNY of u from the synthetic menu (each u_i one of meter i's offers)."""
    total = 0.
    for i in np.flatnonzero(u):
        hit = [cst for a, cst in c.offers[int(i)] if a == u[i]]
        assert hit, (i, u[i])
        total += hit[0]
    return total


def test_switches_are_off_by_default():
    assert P.RANDOM is None and P.FREEZE_QUESTIONS is False
    assert "freeze_questions" not in P.run_switches()
    assert P.BASELINE_SEED == 20261218 and P.BASELINE_MODES == {"RAND-H": 1, "RAND-F": 2}


def test_fill_respects_every_limit():
    """20 seeds x 4 regimes: every order is the participants' own offers, within the target, the homes limit, the power
    cap, the transformer and every tree's band."""
    for seed in range(20):
        for target, cap, tight in REGIMES:
            c = synthetic(cap, seed, tight)
            u, info = P.fill_order(c, 1e4, target, P.baseline_seed("x", 0, 1, seed))
            if u is None:
                assert info["draws"] == 0
                continue
            assert np.count_nonzero(u) <= poe.HOMES and np.abs(u).sum() <= cap+1e-12
            assert cny(c, u) <= target+1e-9 and abs(cny(c, u)-info["committed"]) < 1e-9
            assert node_probe.band_ok([c.lead, c.rivals["R"]], u, c.forecast, c.model.sigma2)
            assert info["draws"] == np.count_nonzero(u)


def test_fill_leaves_no_eligible_offer():
    """The fill stops only when no participant not yet ordered has an offer that fits: every such offer that keeps the
    power cap, the homes limit and the band would pass the target (the spend-filling property)."""
    for seed in range(20):
        for target, cap, tight in REGIMES:
            c = synthetic(cap, seed, tight)
            u, info = P.fill_order(c, 1e4, target, P.baseline_seed("y", 1, 1, seed))
            u = np.zeros(N) if u is None else u
            groups = P.baseline_menu(c, 1e4)
            spent, power = cny(c, u), np.abs(u).sum()
            for i, opts in groups.items():
                if u[i] != 0. or np.count_nonzero(u) >= poe.HOMES:
                    continue
                for a, cost in opts[1:]:
                    v = u.copy()
                    v[i] = a
                    if power+abs(a) <= cap+1e-12 and node_probe.band_ok([c.lead, c.rivals["R"]], v, c.forecast,
                                                                         c.model.sigma2):
                        assert spent+cost > target+1e-9, (seed, target, i, a)
            if info["stop"] == "none eligible" and np.count_nonzero(u) < poe.HOMES and not tight and cap >= 1.:
                cheapest = min(cost for i, o in groups.items() if u[i] == 0. for _, cost in o[1:])
                assert target-spent < cheapest


def test_fill_takes_the_largest_eligible_offer():
    """With every offer eligible each participant takes its largest offer in the drawn direction; a target between two
    sizes takes the largest that fits."""
    for seed in range(10):
        c = synthetic(cap=10., seed=seed)
        u, _ = P.fill_order(c, 1e6, 1e6, P.baseline_seed("z", 0, 1, seed))
        assert np.count_nonzero(u) == poe.HOMES and np.all(np.isin(np.abs(u[u != 0]), [.04]))
    c = synthetic(cap=10.)
    c.offers = {0: [(.01, 1.), (.02, 2.), (.03, 3.), (.04, 4.)]}
    u, info = P.fill_order(c, 100., 2.5, np.random.default_rng(0))
    assert u[0] == .02 and info["committed"] == 2. and info["stop"] == "none eligible"


def test_baseline_streams_are_reproducible_and_distinct():
    c = synthetic(cap=10.)
    draw = lambda name, rep, mode, h: P.fill_order(c, 1e4, 30., P.baseline_seed(name, rep, mode, h))[0]
    a = draw("main_edp_dev_M1_0_n44_s81", 0, 1, 5)
    assert np.array_equal(a, draw("main_edp_dev_M1_0_n44_s81", 0, 1, 5))
    others = [draw("main_edp_dev_M1_0_n44_s81", 1, 1, 5), draw("main_edp_dev_A1_0_n52_s81", 0, 1, 5),
              draw("main_edp_dev_M1_0_n44_s81", 0, 1, 6), draw("main_edp_dev_M1_0_n44_s81", 0, 2, 5)]
    assert all(not np.array_equal(a, b) for b in others)
    x = P.baseline_seed("c", 0, 1, 3).random(4)
    assert np.array_equal(x, np.random.default_rng([20261218, 1, 0, __import__("zlib").crc32(b"c"), 3]).random(4))


def test_plan_on_the_settled_basis_and_rand_f_hours():
    dr = diagnostic("day_replay")
    hourly = [dict(hour=0, order={"3": 1.2}, cost=12.5, delivery=dict(settled=10.25)), dict(hour=1, order={}, cost=0.),
              dict(hour=2, order=None, cost=0., delivery=dict(settled=0.)),
              dict(hour=7, order={"1": -.5, "4": .3}, cost=40.1), dict(hour=9, order={"2": .3}, cost=7.,
                                                                         delivery=dict(settled=0.))]
    row = dict(splits={"1": dict(days=[dict(hourly=hourly)])})
    assert dr.plan_of(row, 1) == {0: 12.5, 7: 40.1, 9: 7.}                  # phase Q's (committed)
    assert dr.plan_of(row, 1, "settled") == {0: 10.25, 7: 40.1, 9: 0.}      # P0's: the hour's settled (or cost)
    plan = dr.plan_of(row, 1, "settled")
    name = "main_edp_dev_A1_0_n52_s81"
    for rep in (0, 1):
        f = dr.plan_f(plan, name, rep)
        assert len(f) == 3 and all(0 <= h < 24 for h in f) and sorted(f.values()) == sorted(plan.values())
        assert f == dr.plan_f(plan, name, rep)
    assert dr.plan_f(plan, name, 0) != dr.plan_f(plan, name, 1)
    assert dr.plan_f({}, name, 0) == {}
    big = {h: float(h) for h in range(24)}
    assert sorted(dr.plan_f(big, name, 0)) == list(range(24)) and sum(dr.plan_f(big, name, 0).values()) == sum(
        big.values())


def test_baseline_argument_and_repetitions():
    dr = diagnostic("day_replay")
    assert dr.baseline_arg("RAND-H:C:/runs/x5_WG.jsonl:4") == ("RAND-H", "C:/runs/x5_WG.jsonl", 4)
    assert dr.baseline_arg("EXC:~/runs/P0/x5.jsonl:0") == ("EXC", "~/runs/P0/x5.jsonl", 0)
    for bad in ("RAND-H:p:5", "RAND-F:p:2", "EXC:p:1", "RAND:p:0"):
        with pytest.raises(AssertionError):
            dr.baseline_arg(bad)


def test_plans_refuse_another_start_or_world():
    """A case is replayed only from a single proposed day of the same start and the same world (an A plan of "menus"
    serves "battery": the same homes)."""
    dr = diagnostic("day_replay")
    tree, other = [[0, 1], [0, 1, 2]], [[0, 1]]
    day = dict(cost=12., settled=10., hours=1, homes=1, kwh=2., kwh_delivered=1.5,
               hourly=[dict(hour=3, order={"1": 2.}, cost=12., delivery=dict(settled=10.))])
    battery, menus, flat = ({"world": {"kind": k}} for k in ("battery", "menus", "flat"))
    start = lambda name, t: dict(feeder=name, splits={"1": dict(start=dict(tree=t), days=[])})
    plan = lambda name, t, w: dict(feeder=name, splits={"1": dict(start=dict(tree=t), days=[day], switches=w)})
    rows = [start("main_edp_dev_A1_0_n52_s81", tree), start("main_edp_dev_M1_0_n44_s81", tree),
            start("main_edp_dev_M2p_1_n74_s81", tree), start("main_edp_dev_A2p_1_n70_s81", tree),
            start("main_edp_dev_M0_0_n60_s81", tree), start("main_edp_dev_A2s2_0_n50_s81", tree)]
    plans = [plan("main_edp_dev_A1_0_n52_s81", tree, menus), plan("main_edp_dev_M1_0_n44_s81", tree, menus),
             plan("main_edp_dev_M2p_1_n74_s81", tree, battery), plan("main_edp_dev_A2p_1_n70_s81", other, battery),
             plan("main_edp_dev_A2s2_0_n50_s81", tree, flat)]
    out, refused = dr.plans_of(rows, plans, 1, "RAND-H", 0, "settled")
    assert sorted(out) == ["main_edp_dev_A1_0_n52_s81", "main_edp_dev_M2p_1_n74_s81"]
    assert refused == {"the plan's day ran in another world": ["main_edp_dev_M1_0_n44_s81",
                                                               "main_edp_dev_A2s2_0_n50_s81"],
                       "the plan's day starts from another tree": ["main_edp_dev_A2p_1_n70_s81"],
                       "no plan": ["main_edp_dev_M0_0_n60_s81"]}
    b = out["main_edp_dev_M2p_1_n74_s81"]
    assert b["plan"] == {3: 10.} and b["proposed"]["settled"] == 10. and b["proposed"]["world"] == "battery"
    out, refused = dr.plans_of(rows[:2], plans[:2], 1, "RAND-H", 0, "settled", [["+menus_world"]])
    assert sorted(out) == ["main_edp_dev_A1_0_n52_s81", "main_edp_dev_M1_0_n44_s81"] and refused == {}
    out, _ = dr.plans_of(rows[:1], plans[:1]*2, 1, "EXC", 0, "settled")
    assert out == {}


# ------------------------------------------------------------------ EXC against brute force
def brute(c, budget, target):
    """(the most sum |u|, the most CNY among the orders within EXC_TOL_KW of it) over every order of the baselines'
    menu, each checked exactly (scalar_reference's enumeration)."""
    groups = P.baseline_menu(c, budget)
    keys = sorted(groups)
    best = []
    for choices in product(*[groups[i] for i in keys]):
        u = np.zeros(c.model.n)
        u[keys] = [a for a, _ in choices]
        cost = sum(cst for _, cst in choices)
        if (not np.any(u) or cost > target+1e-9 or np.abs(u).sum() > c.max_total+1e-12
                or np.count_nonzero(u) > poe.HOMES
                or not node_probe.band_ok([c.lead, *c.rivals.values()], u, c.forecast, c.model.sigma2)):
            continue
        best.append((float(np.abs(u).sum()), cost))
    if not best:
        return None
    top = max(s for s, _ in best)
    return top, max(cst for s, cst in best if s >= top-P.EXC_TOL_KW/BASE_KW)


@pytest.mark.parametrize("seed", range(6))
@pytest.mark.parametrize("regime", ("target", "cap", "homes", "band", "blocks"))
def test_exc_is_the_exact_optimum(seed, regime, monkeypatch):
    """On small menus (4-5 participants, 8 offers each) EXC's order has brute force's largest sum |u| and, among the
    orders that reach it, its most CNY; it keeps every limit. (The caps lie off the menus' sums: EXC's rows are
    tightened by SOLVER_TOL, so an order exactly at a limit is a solver-tolerance case.)"""
    n = 5 if seed < 2 else 4
    target, cap, tight = dict(target=(6., 1., False), cap=(1e3, .0705, False), homes=(1e3, 1., False),
                              band=(1e3, 1., True), blocks=(15., .2, False))[regime]
    c = synthetic(cap, seed, tight, n=n)
    if regime == "homes":
        monkeypatch.setattr(poe, "HOMES", 2)
    if regime == "blocks":                      # the room-based blocks (the M set's battery world)
        c.offers, c.up, c.down = None, np.linspace(.01, .05, n), np.linspace(.04, .01, n)
    u, info = P.exc_order(c, 1e3, target)
    ref = brute(c, 1e3, target)
    if ref is None:
        assert u is None
        return
    assert info["status"] == ["optimal", "optimal"]             # (the synthetic sums differ by 0.01 pu: within the gaps
    assert abs(np.abs(u).sum()-ref[0]) <= 1e-12 and abs(info["committed"]-ref[1]) <= 1e-9    # the optimum itself)
    assert abs(info["obj"][0]-ref[0]*BASE_KW) <= 1e-5 and abs(info["obj"][1]-ref[1]) <= 1e-5
    assert np.count_nonzero(u) <= poe.HOMES and np.abs(u).sum() <= cap+1e-12 and info["committed"] <= target+1e-9
    assert node_probe.band_ok([c.lead, c.rivals["R"]], u, c.forecast, c.model.sigma2)
    if c.offers is not None:
        assert abs(cny(c, u)-info["committed"]) < 1e-9


def test_exc_none_deterministic_and_spends_at_the_same_power():
    c = synthetic(cap=1., n=4)
    assert P.exc_order(c, 1e3, .5)[0] is None                    # no offer fits the target
    a, ia = P.exc_order(c, 1e3, 40.)
    b, ib = P.exc_order(c, 1e3, 40.)
    assert np.array_equal(a, b) and ia["committed"] == ib["committed"]
    c = synthetic(cap=.0405, n=4)               # the cap binds first: .04 pu either way; down costs 3 times up
    u, info = P.exc_order(c, 1e3, 1e3)
    assert abs(np.abs(u).sum()-.04) < 1e-12 and np.all(u <= 0.)              # the dearer direction at the same power
    assert info["committed"] == max(cst for o in c.offers.values() for a, cst in o if abs(a) == .04)


# ------------------------------------------------------------------ UW (STAKES = 0): verification only
def test_uw_weight_none_is_every_rival_at_one():
    """probe_cert.order with no weights (STAKES = 0) is eq. 15 with every open question's weight 1: the same J and u
    (6 participants: the shortlist is the exact optimum, no time limit noise)."""
    rng = np.random.default_rng(4)
    n = 6
    mk = lambda: dict(s=np.zeros(30), ds=rng.normal(0., .5, (30, n)), y=np.full(30, .02),
                      dy=rng.uniform(0., .05, (30, n)), cov=np.zeros((30, 30)))
    pred = {"T": mk(), "a": mk(), "b": mk()}
    model = SimpleNamespace(n=n, sigma2=1e-4)
    fc = dict(v0sq=1.05, pcc=0.)
    delta = {"a": 2., "b": 3.5}
    room = np.full(n, .03)
    mc.probe_settings((12, 2000, 30000, 20000))
    u1, i1 = P.order(model, pred, "T", delta, fc, room, room, 1., 300., None)
    u2, i2 = P.order(model, pred, "T", delta, fc, room, room, 1., 300., {"a": 1., "b": 1.})
    assert i1["J"] == i2["J"] and (u1 is None) == (u2 is None) and (u1 is None or np.array_equal(u1, u2))
    assert i1["J"] > 0


# ------------------------------------------------------------------ the day (seed 81, 5 + 1)
SIGMA2 = {}


@pytest.fixture
def day(monkeypatch):
    """(a function giving a seed-81 case at 5 + 1 and its simulator and true tree). The day's loop is reduced: the noise
    variance of the saturated model computed once per case and kept all day; the questions and the proposed order are
    set by each test. The registered budget again afterwards."""
    from ptid.method import model as model_module
    mc.probe_settings((12, 2000, 30000, 20000))
    real = model_module.saturated_sigma2
    current = {}

    def once(*a, **k):
        if current["name"] not in SIGMA2:
            SIGMA2[current["name"]] = real(*a, **k)
        return SIGMA2[current["name"]]

    monkeypatch.setattr(model_module, "saturated_sigma2", once)

    def make(layout, draw):
        f = replace(mc.make_main(layout, 81, draw, "dev"), hours=START+24)
        current["name"] = f.name
        return f, Simulator(f), [tuple(C) for C in f.truth()[0]]

    yield make
    mc.probe_settings((12, 2000, 30000, 20000))


def same_questions(monkeypatch, *modules):
    """The questions: the start tree and itself again (open every hour, no MIQP), in each module given."""
    for m in modules:
        monkeypatch.setattr(m, "ask", lambda model, T, *a, **k: ({"T": T, "R": list(T)}, {}, {"R": .05}))


def meter_order(world):
    """The proposed order replaced by a fixed rule: the first participant's largest offer up (its range in the battery
    world, its menu's largest in A), so the order branch runs every hour."""
    def order(model, pred, lead, delta, fc, up, down, cap, budget, weight=None, offers=None):
        u = np.zeros(len(up))
        if offers:
            i = sorted(offers)[0]
            u[i] = max(offers[i], key=lambda o: o[0])[0]
        else:
            i = int(np.argmax(up))
            u[i] = up[i]
        return (u if np.any(u) else None), dict(rule="test", weight=None if weight is None else sorted(weight))
    return order


def run(module, f, sim, tree, world=None):
    """probe_day of `module` on the case: (data, log and targets as JSON text)."""
    data, log, targets, lead = module.probe_day(f, sim, sim.hours(0, START), tree, START, world=world)
    return data, json.dumps(log, default=_plain, sort_keys=True), json.dumps(targets, default=_plain, sort_keys=True)


def reference_module():
    """probe_cert as of REF (the branch's base), loaded from git under its own name; skipped without git."""
    root = Path(__file__).resolve().parents[3]
    try:
        src = subprocess.run(["git", "show", f"{REF}:topology_study/ptid/runs/probe_cert.py"], cwd=root,
                             capture_output=True, text=True, check=True, encoding="utf-8").stdout
    except (OSError, subprocess.CalledProcessError):
        pytest.skip(f"git or commit {REF} not available")
    mod = ModuleType("probe_cert_ref")
    mod.__file__ = P.__file__
    exec(compile(src, f"probe_cert@{REF}", "exec"), mod.__dict__)
    return mod


@pytest.mark.parametrize("random", (None, "phase Q"))
def test_switches_off_is_the_day_before_p0(day, monkeypatch, random):
    """With RANDOM None (the proposed order) and with phase Q's random order, FREEZE_QUESTIONS off: today's probing day
    is REF's bit for bit (data, hourly log, targets) on M2p_1 s81 in the corrected world."""
    ref = reference_module()
    f, sim, tree = day("M2p", 1)
    same_questions(monkeypatch, P, ref)
    for m in (P, ref):
        monkeypatch.setattr(m, "order", meter_order(None))
        monkeypatch.setattr(m, "RANDOM", None if random is None else dict(plan={h: 400. for h in range(0, 24, 2)},
                                                                          rep=1))
    a, b = run(P, f, sim, tree), run(ref, f, sim, tree)
    assert a[1] == b[1] and a[2] == b[2]
    assert all(np.array_equal(a[0][k], b[0][k]) for k in b[0])
    assert ('"random"' in a[1]) == (random is not None) and '"baseline"' not in a[1]


def battery_hours(world, monkeypatch):
    """Records (the hour's ranges, the order) at each delivery of the battery world."""
    got, deliver = [], world.deliver

    def record(h, u):
        got.append((world.hour_ranges(), None if u is None else u.copy()))
        return deliver(h, u)

    monkeypatch.setattr(world, "deliver", record)
    return got


@pytest.mark.parametrize("rule", ("RAND-H", "RAND-F", "EXC"))
def test_baseline_days_in_the_battery_world(day, monkeypatch, rule):
    """V6: RAND-H, RAND-F and EXC days on M2p_1 s81 (meter 50, F1's first case) go through the corrected world: every
    order within the hour's ranges (none at a meter without a battery), the limits held, orders only in plan hours,
    no hour above its target, the carry on the settled basis (here with delivery shortfalls: the world's settled
    halved), and the day's unspent carry."""
    f, sim, tree = day("M2p", 1)
    same_questions(monkeypatch, P)
    w = hh.world(f, sim, START)
    assert type(w) is hh.Microgrids
    got = battery_hours(w, monkeypatch)
    real = w.deliver

    def short(h, u):                            # pay half of what the world settled (a shortfall the carry must see)
        dp, dq, log = real(h, u)
        return dp, dq, dict(log, settled=round(log["settled"]/2, 3))

    monkeypatch.setattr(w, "deliver", short)
    plan = {2: 20., 3: 0., 9: 30., 10: 5., 18: 60.}
    monkeypatch.setattr(P, "RANDOM", dict(rule=rule, plan=plan, rep=0, basis="settled"))
    data, log, targets, _ = P.probe_day(f, sim, sim.hours(0, START), tree, START, world=w)
    ordered = [(r, u) for r, u in got if u is not None]
    assert len(got) == 24 and ordered
    for (up, down), u in ordered:
        assert np.all(u <= up+1e-12) and np.all(-u <= down+1e-12) and np.all(u[~w.B.is_mg] == 0.)
    carry = 0.
    for e in log:
        assert e["delivery"]["violations"] == [0, 0, 0]
        if e["hour"] not in plan:
            assert e["order"] is None and "baseline" not in e
            continue
        b = e["baseline"]
        assert b["carry_in"] == carry and b["target"] == min(2000., plan[e["hour"]]+carry)
        assert e["cost"] <= b["target"]+1e-9 and b["over"] == e["cost"]-b["target"]
        assert b["settled"] == e["delivery"]["settled"] <= e["cost"]+1e-3
        carry = max(0., plan[e["hour"]]+carry-b["settled"])
        assert b["carry_out"] == carry
        if e["order"] is not None:
            assert b["meters"] == len(e["order"]) and abs(b["kw"]-sum(abs(a) for a in e["order"].values())*BASE_KW) < 1e-9
            if rule == "EXC":                       # (a stopped MILP is logged with its bound: the server smoke's count)
                assert b["status"][0] == "optimal" and b["status"][1] in ("optimal", "time limit")
                assert abs(b["obj"][1]-e["cost"]) <= 1e-6 and b["bound"][1] >= b["obj"][1]-1e-6
            assert all(abs(a)*BASE_KW >= hh.MIN_KW for a in (e["order"] or {}).values())     # no dust offer
            assert abs(b["cap_kw"]-P.order_cap(sim.hours(0, START), f)*BASE_KW) < 1e-9 and b["kw"] <= b["cap_kw"]+1e-9
    assert targets["baseline"] == dict(rule=rule, rep=0, basis="settled", plan_hours=5, plan_total=115., unspent=carry)
    assert any(e["delivery"]["settled"] < e["cost"]-1e-3 for e in log)       # the shortfall was carried
    rebuilt = P.rebuild_day(f, Simulator(f), sim.hours(0, START), START, logged(log), "battery")
    assert most(rebuilt, data) <= 1e-12                         # V7 on a baseline day: rebuilt as it ran


def logged(log):
    """The hourly log as probing_day writes it (cost to 0.1 CNY, orders in kW to 1e-6), through JSON."""
    return json.loads(json.dumps([dict(e, cost=round(e["cost"], 1), order={i: round(a*BASE_KW, 6) for i, a in
                                                                           (e["order"] or {}).items()}) for e in log],
                                 default=_plain))


def most(a, b):
    """The largest absolute difference over b's fields."""
    return max(float(np.abs(np.asarray(a[k])-np.asarray(b[k])).max(initial=0.)) for k in b)


def test_rand_h_day_in_the_a_world_and_the_committed_basis(day, monkeypatch):
    """A1_0 s81 (Households): RAND-H orders the households' own offers (Households.committed asserts each is one), within
    the target, and the committed basis carries the target less the committed CNY."""
    f, sim, tree = day("A1", 0)
    same_questions(monkeypatch, P)
    plan = {8: 15., 9: 4., 19: 40.}
    monkeypatch.setattr(P, "RANDOM", dict(rule="RAND-H", plan=plan, rep=3, basis="committed"))
    data, log, targets, _ = P.probe_day(f, sim, sim.hours(0, START), tree, START)
    carry, any_order = 0., False
    for e in log:
        if e["hour"] in plan:
            b = e["baseline"]
            assert e["cost"] <= b["target"]+1e-9 and b["carry_in"] == carry
            carry = max(0., plan[e["hour"]]+carry-e["cost"])
            assert b["carry_out"] == carry
            any_order |= e["order"] is not None
        else:
            assert e["order"] is None
    assert any_order and targets["baseline"]["unspent"] == carry and targets["baseline"]["basis"] == "committed"
    rebuilt = P.rebuild_day(f, Simulator(f), sim.hours(0, START), START, logged(log), "battery")
    assert most(rebuilt, data) <= 1e-12                         # V7 on a baseline day (the A set's offers snapped)


# ------------------------------------------------------------------ NOORD
def noord_row(f, sim, tree, log, switches):
    """A NOORD x5 row as day_replay writes one (the day's hourly log as probing_day writes it, through JSON)."""
    hourly = [dict(e, cost=round(e["cost"], 1), order={i: round(a*BASE_KW, 6) for i, a in (e["order"] or {}).items()})
              for e in log]
    orders = [e for e in log if e["order"] is not None]
    day_ = dict(day=1, cost=sum(e["cost"] for e in log), settled=sum(e.get("delivery", {}).get("settled", e["cost"])
                                                                         for e in log),
                hours=len(orders), homes=sum(len(e["order"]) for e in orders),
                kwh=sum(abs(a) for e in orders for a in e["order"].values())*BASE_KW,
                kwh_delivered=sum(e.get("delivery", {}).get("kwh_delivered", 0.) for e in log), hourly=hourly)
    S = dict(start=dict(tree=[list(C) for C in tree], undecided=[]), days=[day_], switches=switches, hours=f.hours,
             pf=list(f.pf), overrides=dict(START_CLIMB=0., SWITCH_CLIMB=0., added=[]))
    row = dict(feeder=f.name, budget=dict(homes=12., cap_hour=2000., cap_day=0., value=20000.), noord=True,
               refit_arm="D", switches=[], splits={"1": S})
    return json.loads(json.dumps(row, default=_plain))


@pytest.mark.parametrize("layout,draw", [("M2p", 1), ("A1", 0)], ids=["M2p_1", "A1_0"])
def test_noord_day_is_the_passive_day(day, monkeypatch, tmp_path, layout, draw):
    """A NOORD day (cap_day 0) orders nothing; noord_check finds its data, rebuilt from the row and live from probe_day,
    equal to the passive hours simulated hour by hour exactly and to the one-batch 6 + 0 day within 1e-11;
    participants_check passes it with --no-orders only. A row with an order fails noord_check."""
    f, sim, tree = day(layout, draw)
    same_questions(monkeypatch, P)
    monkeypatch.setattr(P, "order", meter_order(None))         # never called: no CNY for the day
    for name in ("START_CLIMB", "SWITCH_CLIMB"):                # the live replay sets D3's overrides: restored after
        monkeypatch.setattr(P, name, True)
    mc.probe_settings((12, 2000, 0, 20000))
    data, log, _, _ = P.probe_day(f, sim, sim.hours(0, START), tree, START)
    assert all(e["order"] is None and e["cost"] == 0. for e in log)
    row = noord_row(f, sim, tree, log, P.run_switches())
    nc = diagnostic("noord_check")
    assert nc.row_errors(row) == []
    hourly, batch = nc.passive(f, START)
    assert nc.most(data, hourly) == 0. and nc.most(data, batch) <= BATCH_TOL
    ok, rep = nc.check(row, with_live=True)
    assert ok, rep
    assert rep["rebuilt_hourly"] == rep["live_hourly"] == 0. and rep["live_orders"] == 0
    assert rep["rebuilt_batch"] <= BATCH_TOL and rep["leaders_as_logged"] == "24/24"
    path = tmp_path/"x5_noord.jsonl"
    path.write_text(json.dumps(row)+"\n", encoding="utf-8")
    pc = diagnostic("participants_check")
    assert pc.main([str(path), "--no-orders", "--expect", "1"]) == 0
    assert pc.main([str(path), "--expect", "1"]) == 1          # the default needs orders
    bad = json.loads(json.dumps(row))
    bad["splits"]["1"]["days"][0]["hourly"][5]["cost"] = 5.
    assert nc.row_errors(bad) and not nc.check(bad)[0]
    assert nc.main([str(path), "--expect", "2"]) == 1


def test_noord_starts_change_only_the_daily_budget(tmp_path):
    ns = diagnostic("noord_starts")
    rows = [dict(feeder="main_edp_dev_A1_0_n52_s81", budget=dict(homes=12., cap_hour=2000., cap_day=30000.,
                                                                  value=20000.), refit_arm="WG",
                 splits={"1": dict(start=dict(tree=[[0, 1]], undecided=[]), days=[], hours=144)}),
            dict(feeder="main_edp_dev_M1_0_n44_s82", budget=dict(homes=12., cap_hour=2000., cap_day=30000.,
                                                                  value=20000.), splits={"1": {}})]
    src, out = tmp_path/"starts.jsonl", tmp_path/"noord.jsonl"
    src.write_text("".join(json.dumps(r)+"\n" for r in rows), encoding="utf-8")
    assert ns.main([str(src), str(out)]) == 0
    got = [json.loads(line) for line in out.read_text(encoding="utf-8").splitlines()]
    for r, g in zip(rows, got):
        assert g["budget"] == dict(r["budget"], cap_day=0.) and g["noord"] is True
        assert {k: v for k, v in g.items() if k not in ("budget", "noord")} == {k: v for k, v in r.items()
                                                                                if k != "budget"}
    assert ns.main([str(src), str(out), "--feeders", "_s82"]) == 0 and len(out.read_text().splitlines()) == 1
    with pytest.raises(SystemExit):
        ns.noord(dict(rows[0], feeder="main_edp_dev_A1_0_n52_s93"))


# ------------------------------------------------------------------ FQ and UW in the day
def fq_questions(monkeypatch, start, other, module=P):
    """The questions (in `module`): from `start` one rival, `other`; from `other` the start again. Returns the list of
    (the tree the questions were built from, its rival), one per build."""
    calls = []

    def ask(model, T, *a, **k):
        T, a_, b_ = (canonical(node_probe2.on_leaves(x, model)) for x in (T, start, other))
        calls.append((T, b_ if T != b_ else a_))
        return {"T": T, "R": calls[-1][1]}, {}, {"R": .05}

    monkeypatch.setattr(module, "ask", ask)
    return calls


def test_switches_off_with_a_rebuild_is_the_day_before_p0(day, monkeypatch):
    """FREEZE_QUESTIONS off on a day whose leader beats the questions' tree at hour 0 (so the questions are rebuilt):
    today's probing day is REF's bit for bit (data, hourly log, targets, the builds)."""
    ref = reference_module()
    f, sim, truth = day("M2p", 1)
    inner = max((C for C in truth if 2 <= len(C) < f.n), key=len)
    start = [C for C in truth if C != inner]
    out = []
    for m in (P, ref):
        calls = fq_questions(monkeypatch, start, truth, m)
        monkeypatch.setattr(m, "order", meter_order(None))
        out.append((run(m, f, sim, start), calls))
    (a, ca), (b, cb) = out
    assert len(ca) == 2 and ca == cb and '"asked": true' in a[1]
    assert a[1] == b[1] and a[2] == b[2] and all(np.array_equal(a[0][k], b[0][k]) for k in b[0])


@pytest.mark.parametrize("freeze", (False, True))
def test_fq_keeps_the_hour_0_questions(day, monkeypatch, freeze):
    """From the true tree less its largest inner line, with the true tree as the one question: the leader changes to it
    at hour 0 by m. Without FQ the questions are rebuilt from the new leader (a second build, asked, asks 1); with
    FREEZE_QUESTIONS the hour-0 set stays all day (one build, nothing asked, asks and led 0), the leader still changes
    within it ("R"), and the trees asked about are the hour-0 set's."""
    f, sim, truth = day("M2p", 1)
    inner = max((C for C in truth if 2 <= len(C) < f.n), key=len)
    start = [C for C in truth if C != inner]
    calls = fq_questions(monkeypatch, start, truth)
    monkeypatch.setattr(P, "order", meter_order(None))
    monkeypatch.setattr(P, "FREEZE_QUESTIONS", freeze)
    data, log, targets, lead = P.probe_day(f, sim, sim.hours(0, START), start, START)
    assert log[0]["lead"] == ("R" if freeze else "T")           # the true tree beats the start by m at hour 0 (and
    if freeze:                                                  # without FQ becomes the questions' tree "T")
        assert len(calls) == 1 and not any(e["asked"] for e in log) and targets["asks"] == 0 and targets["led"] == 0
        assert all(e["lead"] == "R" for e in log) and targets["lead"] == "R" and canonical(lead) == calls[0][1]
        assert {k for e in log for k in [*e["open"], *e["closed"]]} == {"T"}     # the hour-0 set, "T" now a rival
        assert P.run_switches()["freeze_questions"] is True
    else:
        assert len(calls) == 2 and log[0]["asked"] and targets["asks"] == 1 and targets["led"] == 1
        assert calls[1][0] == calls[0][1] and log[1]["lead"] == "T" and canonical(lead) == calls[1][0]
        assert "freeze_questions" not in P.run_switches()


def test_fq_changes_nothing_without_a_rebuild(day, monkeypatch):
    """On a day where no leader beats the questions' tree (the start is the true tree), FQ's day is the day without it:
    the same data, log and targets."""
    f, sim, truth = day("M2p", 1)
    inner = max((C for C in truth if 2 <= len(C) < f.n), key=len)
    fq_questions(monkeypatch, truth, [C for C in truth if C != inner])
    monkeypatch.setattr(P, "order", meter_order(None))
    a = run(P, f, sim, truth)
    monkeypatch.setattr(P, "FREEZE_QUESTIONS", True)
    b = run(P, f, sim, truth)
    assert a[1] == b[1] and a[2] == b[2] and all(np.array_equal(a[0][k], b[0][k]) for k in a[0])
    assert '"asked": true' not in a[1]


def test_uw_day_changes_only_the_weights(day, monkeypatch):
    """STAKES = 0 (UW): the order receives no weights (every rival 1 in eq. 15) and the hourly entries lose "weight" and
    "terms"; with an order rule that reads no weight, nothing else in the day differs."""
    f, sim, tree = day("M2p", 1)
    same_questions(monkeypatch, P)
    monkeypatch.setattr(P, "order", meter_order(None))
    a = run(P, f, sim, tree)
    monkeypatch.setattr(P, "STAKES", False)
    b = run(P, f, sim, tree)
    la, lb = json.loads(a[1]), json.loads(b[1])
    assert all("weight" in e and e["solver"]["weight"] == ["R"] for e in la)
    assert all("weight" not in e and "terms" not in e and e["solver"]["weight"] is None for e in lb)
    strip = lambda e: {k: v for k, v in e.items() if k not in ("weight", "terms", "solver")}
    assert [strip(e) for e in la] == [strip(e) for e in lb] and a[2] == b[2]
    assert all(np.array_equal(a[0][k], b[0][k]) for k in a[0])


# ------------------------------------------------------------------ the spend readout
def test_baseline_ratio_readout(tmp_path):
    br = diagnostic("baseline_ratio")
    dr = diagnostic("day_replay")

    def proposed(name, settled, cost, hourly):
        return dict(feeder=name, splits={"1": dict(days=[dict(cost=cost, settled=settled, hourly=hourly)])})

    def base(name, rule, rep, plan, settled, cost, over=0., outside=False):
        hourly = [dict(hour=h, order={"1": 1.}, cost=1., baseline=dict(over=over, kw=1., cap_kw=1.+.01*j,
                                                                        stop="homes" if j else "none eligible"))
                  for j, h in enumerate(plan)]
        if outside:
            hourly.append(dict(hour=23, order={"2": 1.}, cost=1.))
        day_ = dict(cost=cost, settled=settled, kwh=2., kwh_delivered=1.5, homes=2, hours=len(hourly), hourly=hourly,
                    targets=dict(baseline=dict(unspent=1.)))
        return dict(feeder=name, splits={"1": dict(days=[day_], baseline=dict(
            rule=rule, rep=rep, basis="settled", plan={str(h): c for h, c in plan.items()}))})

    hourly = [dict(hour=3, order={"1": 2.}, cost=12., delivery=dict(settled=10.)),
              dict(hour=5, order={"2": 1.}, cost=4., delivery=dict(settled=4.))]
    names = ["main_edp_dev_A1_0_n52_s81", "main_edp_dev_M1_0_n44_s81", "main_edp_dev_M2p_1_n74_s81"]
    plans = [proposed(names[0], 14., 16., hourly), proposed(names[1], 14., 16., hourly), proposed(names[2], 0., 0., [])]
    plan = {3: 10., 5: 4.}
    rows = [base(names[0], "RAND-H", 0, plan, 14., 15.), base(names[0], "RAND-H", 1, plan, 7., 9.),
            base(names[1], "RAND-H", 0, plan, 13.44, 14.), base(names[2], "RAND-H", 0, {}, 0., 0.),
            base(names[1], "RAND-F", 0, dr.plan_f(plan, names[1], 0), 14., 14.),
            base(names[0], "EXC", 0, plan, 7., 8.)]
    records, problems = br.readout(plans, rows)
    assert problems == []
    s = br.summary(records)
    assert s["RAND-H"]["r_S"]["n"] == 3 and abs(s["RAND-H"]["r_S"]["median"]-.96) < 1e-12
    assert abs(s["RAND-H"]["r_S"]["min"]-.5) < 1e-12 and abs(s["RAND-H"]["r_S"]["below"]-1/3) < 1e-12
    assert abs(s["RAND-H"]["case_means"][names[0]]-.75) < 1e-12 and s["RAND-H"]["zero"] == [names[2]]
    assert s["RAND-H"]["at_cap"] == 3 and s["RAND-H"]["hours"] == 6           # hour 3 at its cap, hour 5 0.01 kW short
    assert s["RAND-H"]["stops"] == {"none eligible": 3, "homes": 3}
    bad = [base(names[0], "RAND-H", 0, {3: 10.}, 14., 15.), base(names[1], "RAND-H", 0, plan, 14., 15., over=1e-6),
           base(names[1], "RAND-F", 0, plan, 14., 14.), base(names[0], "RAND-H", 1, plan, 14., 15., outside=True)]
    _, problems = br.readout(plans, bad)
    assert len(problems) == 4
    p, b = tmp_path/"plan.jsonl", tmp_path/"rows.jsonl"
    p.write_text("".join(json.dumps(r)+"\n" for r in plans), encoding="utf-8")
    b.write_text("".join(json.dumps(r)+"\n" for r in rows), encoding="utf-8")
    assert br.main([str(p), str(b)]) == 0
    assert br.main([str(p), str(b), "--gate", "0.95"]) == 0     # EXC's 0.5 is reported, not gated
    assert br.main([str(p), str(b), "--gate", "0.97"]) == 1     # RAND-H's median 0.96
