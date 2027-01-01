"""P0's baselines and controls of Algorithm 2 (2026-12-18; EXPERIMENTS.md "Decisions on the consolidated plan and
phase P0", D6, D8, D22 and NOORD; registered before any row): RAND-H and RAND-F (probe_cert.fill_order: random
participants and directions, each its largest eligible offer, within the hour's target T_h = plan_h + the carry, the
carry on the settled basis; the registered fill "repair" then the spend repair (the main session's A2, before any row),
"largest" the fill alone as the labelled spend comparison), EXC (probe_cert.exc_order: the most sum |u|, then the most CNY, two exact MILPs), NOORD
(diagnostics/noord_starts.py, noord_check.py, participants_check --no-orders), FQ (probe_cert.FREEZE_QUESTIONS) and UW
(STAKES = 0, verified only), and the spend readout (diagnostics/baseline_ratio.py).

Every new behaviour is off by default, and with it off the day is the code's before P0 bit for bit: the probing day
of the branch's base (REF, loaded from git) and today's give the same data, log and targets on a seed-81 day, for the
proposed order and for phase Q's random order, and on a day whose questions are rebuilt. The day-level tests run
probe_cert.probe_day on seed-81 cases at 5 + 1 (hours 120-143) in the corrected world, reduced as test_battery_world's
V6 tests (the questions given, the noise variance computed once, the proposed order replaced by a fixed rule); the
baseline days are also rebuilt from their logs as they ran (V7). The days of every P0 kind also pass the common
preflight's day check (track B's diagnostics/preflight.py, when it is in the checkout).
PTID_P0_STRICT=1 (the server smoke): a test that needs git's REF or the preflight fails instead of being skipped."""
import importlib.util
from itertools import product
import json
import os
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
STRICT = os.environ.get("PTID_P0_STRICT") == "1"


def missing(why):
    """Skip a test whose reference is not in this checkout, or fail under PTID_P0_STRICT=1 (the server smoke)."""
    if STRICT:
        pytest.fail(f"{why} (PTID_P0_STRICT=1: no skip)")
    pytest.skip(why)


def diagnostic(name, path=None):
    """A module of experiments/node_miqp/diagnostics (its folder on the path, as the scripts run). The module of the
    same file that this process already imported is reused, never replaced: other tests (test_p0_dual_short's
    `import day_replay`) monkeypatch that object, and leader_fixed imports from sys.modules at call time."""
    import sys
    if str(DIAG) not in sys.path:
        sys.path.insert(0, str(DIAG))
    path = Path(path or DIAG/f"{name}.py")
    had = sys.modules.get(name)
    if had is not None and getattr(had, "__file__", None) and Path(had.__file__).resolve() == path.resolve():
        return had
    spec = importlib.util.spec_from_file_location(name, path)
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
    assert P.FILLS == ("repair", "largest") and P.SOLVER_TOL == 1e-9 and P.EXC_TOL_KW == 1e-3   # A2, A5 registered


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
            check_stop(c, groups, u, spent, target, info)


def check_stop(c, groups, u, spent, target, info):
    """The logged stop is order_limit's definition: the first limit (target, cap, transformer, band) that leaves no
    offer of a meter not yet ordered, with the CNY and the power cap left."""
    rest = [(i, a, cost) for i, o in groups.items() if u[i] == 0. for a, cost in o[1:]]
    left_kw = (c.max_total-np.abs(u).sum())*BASE_KW
    assert abs(info["left_cny"]-(target-spent)) < 1e-9 and abs(info["left_kw"]-left_kw) < 1e-9
    fit = [o for o in rest if spent+o[2] <= target+1e-9]
    if info["stop"] == "homes":
        assert np.count_nonzero(u) == poe.HOMES
    elif info["stop"] == "no offer":
        assert not rest
    elif info["stop"] == "target":
        assert rest and not fit
    else:
        assert fit and abs(info["min_kw"]-min(abs(a) for _, a, _ in fit)*BASE_KW) < 1e-9
        in_cap = [o for o in fit if np.abs(u).sum()+abs(o[1]) <= c.max_total+1e-12]
        if info["stop"] == "cap":                   # the cap binds: every offer within the CNY left is above it
            assert not in_cap and info["left_kw"] < info["min_kw"]
        else:
            assert in_cap and info["stop"] in ("transformer", "band")


def test_fill_takes_the_largest_eligible_offer(monkeypatch):
    """With every offer eligible each participant takes its largest offer in the drawn direction; a target between two
    sizes takes the largest that fits. (With an optional limit of 12 customers.)"""
    monkeypatch.setattr(poe, "HOMES", 12)
    for seed in range(10):
        c = synthetic(cap=10., seed=seed)
        u, info = P.fill_order(c, 1e6, 1e6, P.baseline_seed("z", 1, 1, seed))
        assert np.count_nonzero(u) == poe.HOMES and np.all(np.isin(np.abs(u[u != 0]), [.04]))
        assert info["stop"] == "homes" and "repairs" not in info
    c = synthetic(cap=10.)
    c.offers = {0: [(.01, 1.), (.02, 2.), (.03, 3.), (.04, 4.)], 1: [(-.01, 3.)]}
    u, info = P.fill_order(c, 100., 2.5, np.random.default_rng(0))
    assert u[0] == .02 and u[1] == 0. and info["committed"] == 2. and info["stop"] == "target"
    c.offers = {0: [(.01, 1.), (.02, 2.), (.03, 3.), (.04, 4.)]}
    u, info = P.fill_order(c, 100., 2.5, np.random.default_rng(0))
    assert u[0] == .02 and info["stop"] == "no offer"


def test_stop_names_the_power_cap():
    """M-like hours where the power cap binds (the review's A3): the fill stops with "cap", the cap left below the
    smallest offer within the CNY left, which the 1 W at-cap count misses."""
    hits = 0
    for seed in range(20):
        c = synthetic(cap=.105, seed=seed, sizes=(1, 2, 3, 4))
        u, info = P.fill_order(c, 1e4, 1e4, P.baseline_seed("cap", 1, 1, seed))
        check_stop(c, P.baseline_menu(c, 1e4), u, info["committed"], 1e4, info)
        if info["stop"] == "cap":
            hits += 1
            assert 0. <= info["left_kw"] < info["min_kw"]
    assert hits >= 15


def test_repair_spends_more_and_keeps_every_limit():
    """The registered fill "repair" (A2): the same draws as the fill alone ("largest", the labelled comparison) up to
    its stop, then only moves that add a participant or raise the CNY, so it commits at least as much; every limit
    held; at its end no ordered participant has an eligible dearer offer and no meter left has an eligible offer. In
    cap-bound hours it buys more CNY."""
    gained = 0
    for seed in range(20):
        for target, cap, tight in (*REGIMES, (1e4, .105, False), (60., .105, False)):
            c = synthetic(cap, seed, tight)
            u0, i0 = P.fill_order(c, 1e4, target, P.baseline_seed("r", 1, 1, seed))
            u, info = P.fill_order(c, 1e4, target, P.baseline_seed("r", 1, 1, seed), repair=True)
            assert info["committed"] >= i0["committed"]-1e-12 and info["draws"] >= i0["draws"]
            gained += info["committed"] > i0["committed"]+1e-9
            if u is None:
                continue
            spent = cny(c, u)
            assert abs(spent-info["committed"]) < 1e-9 and spent <= target+1e-9 and np.abs(u).sum() <= cap+1e-12
            assert np.count_nonzero(u) <= poe.HOMES and P.baseline_ok(c, u)
            groups = P.baseline_menu(c, 1e4)
            for i in np.flatnonzero(u):
                own = cny(c, np.where(np.arange(N) == i, u, 0.))
                for a, cost in groups[i][1:]:
                    v = u.copy()
                    v[i] = a
                    if cost > own and spent-own+cost <= target+1e-9 and P.baseline_ok(c, v):
                        raise AssertionError((seed, target, i, a))
            check_stop(c, groups, u, spent, target, info)
            assert info["stop"] != "open" and info["repairs"] >= 0
    assert gained >= 20


def test_order_limit_causes(monkeypatch):
    """order_limit on hand-made orders: homes, no offer, target, cap, band."""
    c = synthetic(cap=1., n=4)
    groups = P.baseline_menu(c, 1e4)
    u = np.zeros(4)
    assert P.order_limit(c, groups, u, 0., 1e4)[0] == "open"
    assert P.order_limit(c, groups, u, 0., .5)[0] == "target"
    c.max_total = .005
    stop, left = P.order_limit(c, groups, u, 0., 1e4)
    assert stop == "cap" and abs(left["left_kw"]-.005*BASE_KW) < 1e-9 and abs(left["min_kw"]-.01*BASE_KW) < 1e-9
    assert P.order_limit(c, {}, u, 0., 1e4)[0] == "no offer"
    up = {0: [(0., 0.), (.01, 1.)]}
    t = synthetic(cap=1., n=4)
    t.lead["y"] = np.full(4, 1.-(node_probe.PS.band[0]+node_probe.PS.z*np.sqrt(1e-6)/2)**2)   # at the band's high
    assert P.order_limit(t, up, u, 0., 1e4)[0] == "band"
    t = synthetic(cap=1., n=4)
    t.forecast["pcc"] = node_probe.PS.transformer
    assert P.order_limit(t, up, u, 0., 1e4)[0] == "transformer"
    monkeypatch.setattr(poe, "HOMES", 12)
    homes = np.zeros(20)
    homes[:poe.HOMES] = .01
    assert P.order_limit(synthetic(cap=1.), {}, homes, 0., 1e4)[0] == "homes"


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
    for rep in (1, 2):
        f = dr.plan_f(plan, name, rep)
        assert len(f) == 3 and all(0 <= h < 24 for h in f) and sorted(f.values()) == sorted(plan.values())
        assert f == dr.plan_f(plan, name, rep)
    assert dr.plan_f(plan, name, 1) != dr.plan_f(plan, name, 2)
    assert dr.plan_f({}, name, 1) == {}
    big = {h: float(h) for h in range(24)}
    assert sorted(dr.plan_f(big, name, 1)) == list(range(24)) and sum(dr.plan_f(big, name, 1).values()) == sum(
        big.values())


def test_baseline_argument_and_repetitions():
    """Repetitions are numbered from 1 (alg2_spec items 1-3 and the common preflight: EXC's one repetition is 1)."""
    dr = diagnostic("day_replay")
    assert dr.baseline_arg("RAND-H:C:/runs/x5_WG.jsonl:5") == ("RAND-H", "C:/runs/x5_WG.jsonl", 5)
    assert dr.baseline_arg("EXC:~/runs/P0/x5.jsonl:1") == ("EXC", "~/runs/P0/x5.jsonl", 1)
    assert dr.reps_of("RAND-H") == [1, 2, 3, 4, 5] and dr.reps_of("RAND-F") == [1, 2] and dr.reps_of("EXC") == [1]
    for bad in ("RAND-H:p:6", "RAND-H:p:0", "RAND-F:p:3", "EXC:p:0", "EXC:p:2", "RAND:p:1"):
        with pytest.raises(AssertionError):
            dr.baseline_arg(bad)


def test_resume_refuses_another_run(tmp_path, monkeypatch):
    """day_replay resumes an OUT only with rows of the same run (the review's A4): a row of another rule, repetition,
    fill, plan file or setting in OUT stops the replay before any work; the same run's rows are skipped as done."""
    dr = diagnostic("day_replay")
    tree = [[0, 1]]
    start = dict(feeder="main_edp_dev_A1_0_n52_s81", budget=dict(homes=12., cap_hour=2000., cap_day=30000.,
                                                                  value=20000.), refit_arm="WG", switches=[],
                 splits={"1": dict(start=dict(tree=tree, undecided=[]), hours=144)})
    starts, plan = tmp_path/"starts.jsonl", tmp_path/"x5_WG.jsonl"
    starts.write_text(json.dumps(start)+"\n", encoding="utf-8")

    def out_with(**split):
        path = tmp_path/"out.jsonl"
        path.write_text(json.dumps(dict(start, splits={"1": dict(start["splits"]["1"], days=[{}], **split)}))+"\n",
                        encoding="utf-8")
        return str(path)

    b1 = dict(rule="RAND-H", rep=1, basis="settled", fill="repair", source="x5_WG.jsonl")   # the registered fill (A2)
    run = lambda out, *extra: dr.main([str(starts), out, "1", "1", "all", *extra])
    for split in (dict(baseline=dict(b1, rep=2)), dict(baseline=dict(b1, fill="largest")),
                  dict(baseline=dict(b1, source="x5_other.jsonl")), dict(baseline=dict(b1, rule="RAND-F")),
                  dict(baseline=b1, overrides=dict(FREEZE_QUESTIONS=1., added=[])), {}):
        with pytest.raises(SystemExit, match="rows of another run"):
            run(out_with(**split), "--baseline", f"RAND-H:{plan}:1")
    run(out_with(baseline=b1), "--baseline", f"RAND-H:{plan}:1")      # this run's row: done, nothing to replay
    largest = dict(b1, fill="largest")                                  # the labelled comparison only when flagged
    run(out_with(baseline=largest), "--baseline", f"RAND-H:{plan}:1", "--fill", "largest")
    with pytest.raises(SystemExit, match="rows of another run"):
        run(out_with(baseline=b1), "--baseline", f"RAND-H:{plan}:1", "--fill", "largest")
    with pytest.raises(AssertionError, match="--fill"):                 # EXC has no fill
        run(out_with(), "--baseline", f"EXC:{plan}:1", "--fill", "repair")
    run(out_with(), )                                                   # a proposed day's OUT for a proposed replay
    with pytest.raises(SystemExit, match="rows of another run"):
        run(out_with(baseline=b1))
    assert dr.run_of(dict(baseline=b1, overrides=dict(START_CLIMB=0., added=["x"]))) == (
        ("RAND-H", 1, "settled", "repair", "x5_WG.jsonl"), None, {"START_CLIMB": 0.}, ["x"])


def test_plans_refuse_another_start_or_world():
    """A case is replayed only from a single proposed day of the same start and the same world (an A plan of "menus"
    serves "battery": the same homes)."""
    dr = diagnostic("day_replay")
    tree, other = [[0, 1], [0, 1, 2]], [[0, 1]]
    day = dict(cost=12., settled=10., hours=1, homes=1, kwh=2., kwh_delivered=1.5,
               hourly=[dict(hour=3, order={"1": 2.}, cost=12., delivery=dict(settled=10.))])
    menus, flat = ({"world": {"kind": k}} for k in ("menus", "flat"))
    versions = lambda b, c: {"world": {"kind": "battery", "battery_world": {"version": b}}, "cap": {"version": c}}
    battery = versions(dr.households.BATTERY_VERSION, dr.P.CAP_VERSION)
    start = lambda name, t: dict(feeder=name, splits={"1": dict(start=dict(tree=t), days=[])})
    plan = lambda name, t, w: dict(feeder=name, splits={"1": dict(start=dict(tree=t), days=[day], switches=w)})
    rows = [start("main_edp_dev_A1_0_n52_s81", tree), start("main_edp_dev_M1_0_n44_s81", tree),
            start("main_edp_dev_M2p_1_n74_s81", tree), start("main_edp_dev_A2p_1_n70_s81", tree),
            start("main_edp_dev_M0_0_n60_s81", tree), start("main_edp_dev_A2s2_0_n50_s81", tree)]
    plans = [plan("main_edp_dev_A1_0_n52_s81", tree, menus), plan("main_edp_dev_M1_0_n44_s81", tree, menus),
             plan("main_edp_dev_M2p_1_n74_s81", tree, battery), plan("main_edp_dev_A2p_1_n70_s81", other, battery),
             plan("main_edp_dev_A2s2_0_n50_s81", tree, flat)]
    out, refused = dr.plans_of(rows, plans, 1, "RAND-H", 1, "settled")
    assert sorted(out) == ["main_edp_dev_A1_0_n52_s81", "main_edp_dev_M2p_1_n74_s81"]
    assert refused == {"the plan's day ran in another world": ["main_edp_dev_M1_0_n44_s81",
                                                               "main_edp_dev_A2s2_0_n50_s81"],
                       "the plan's day starts from another tree": ["main_edp_dev_A2p_1_n70_s81"],
                       "no plan": ["main_edp_dev_M0_0_n60_s81"]}
    b = out["main_edp_dev_M2p_1_n74_s81"]
    assert b["plan"] == {3: 10.} and b["proposed"]["settled"] == 10. and b["proposed"]["world"] == "battery"
    assert b["fill"] == "repair" and b["rep"] == 1                         # the registered fill by default (A2)
    out, refused = dr.plans_of(rows[:2], plans[:2], 1, "RAND-H", 1, "settled", [["+menus_world"]], "largest")
    assert sorted(out) == ["main_edp_dev_A1_0_n52_s81", "main_edp_dev_M1_0_n44_s81"] and refused == {}
    assert out["main_edp_dev_A1_0_n52_s81"]["fill"] == "largest"
    out, _ = dr.plans_of(rows[:1], plans[:1]*2, 1, "EXC", 1, "settled")
    assert out == {}
    out, _ = dr.plans_of(rows[2:3], plans[2:3], 1, "EXC", 1, "settled")
    assert "fill" not in out["main_edp_dev_M2p_1_n74_s81"]
    budget = dict(homes=12., cap_hour=2000., cap_day=30000., value=20000.)       # the review's A9: no plan from a
    one = [dict(rows[2], budget=budget)]                                        # NOORD, baseline or random day, nor
    good = dict(plans[2], budget=budget)                                        # under another budget
    for bad, why in ((dict(good, noord=True, budget=dict(budget, cap_day=0.)), "the plan row is a NOORD day"),
                     (dict(good, splits={"1": dict(good["splits"]["1"], baseline={})}),
                      "the plan row is a baseline's or a random day"),
                     (dict(good, splits={"1": dict(good["splits"]["1"], random={})}),
                      "the plan row is a baseline's or a random day"),
                     (dict(good, budget=dict(budget, value=5000.)), "the plan's day ran under another budget")):
        assert dr.plans_of(one, [bad], 1, "RAND-H", 1, "settled") == ({}, {why: ["main_edp_dev_M2p_1_n74_s81"]})
    assert sorted(dr.plans_of(one, [good], 1, "RAND-H", 1, "settled")[0]) == ["main_edp_dev_M2p_1_n74_s81"]
    for old in (versions(1, 1), versions(2, 1), versions(1, 2), {"world": {"kind": "battery"}}):    # M: this code's
        bad = dict(good, splits={"1": dict(good["splits"]["1"], switches=old)})     # resource model only (2026-12-22)
        assert dr.plans_of(one, [bad], 1, "RAND-H", 1, "settled") == (
            {}, {"the plan's day ran under another resource-model version": ["main_edp_dev_M2p_1_n74_s81"]})
    a_start = start("main_edp_dev_A1_0_n52_s81", tree)              # an A plan of any version serves (its homes and
    assert dr.plans_of([a_start], [plan("main_edp_dev_A1_0_n52_s81", tree, versions(1, 1))], 1, "EXC", 1,
                       "settled")[1] == {}                          # their cap did not change)
    noord_start = [dict(one[0], budget=dict(budget, cap_day=0.), noord=True)]
    assert dr.plans_of(noord_start, [good], 1, "RAND-H", 1, "settled")[1] == {
        "the plan's day ran under another budget": ["main_edp_dev_M2p_1_n74_s81"]}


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
@pytest.mark.parametrize("regime", ("target", "cap", "homes", "band", "blocks", "edge", "at cap"))
def test_exc_is_the_exact_optimum(seed, regime, monkeypatch):
    """On small menus (4-5 participants, 8 offers each) EXC's order has brute force's largest sum |u| and, among the
    orders that reach it, its most CNY; it keeps every limit. "edge": the M blocks' top sizes at the band's edge
    (probe.feasible_blocks: high = the band's limit for the meter; the review's A7: EXC buys them as RAND and the exact
    test do); "at cap": the power cap equal to a sum of offer sizes."""
    n = 5 if seed < 2 else 4
    target, cap, tight = {"target": (6., 1., False), "cap": (1e3, .0705, False), "homes": (1e3, 1., False),
                          "band": (1e3, 1., True), "blocks": (15., .2, False), "edge": (1e4, 10., False),
                          "at cap": (1e3, .07, False)}[regime]
    c = synthetic(cap, seed, tight, n=n)
    if regime == "homes":
        monkeypatch.setattr(poe, "HOMES", 2)
    if regime == "blocks":                      # the room-based blocks (the M set's battery world)
        c.offers, c.up, c.down = None, np.linspace(.01, .05, n), np.linspace(.04, .01, n)
    if regime == "edge":                        # up ranges limited by the band's high (exc_edge's construction)
        rng = np.random.default_rng(seed)
        sv = np.sqrt(c.model.sigma2)/2
        high = c.forecast["v0sq"]-(node_probe.PS.band[0]+node_probe.PS.z*sv)**2
        dy = np.diag(rng.uniform(.5, 1.5, n))
        c.lead, c.rivals = dict(y=np.full(n, high-rng.uniform(.005, .02)), dy=dy), {}
        c.rivals["R"] = dict(y=c.lead["y"].copy(), dy=dy.copy())
        c.offers, c.up, c.down = None, np.full(n, .05), np.zeros(n)
        groups = P.baseline_menu(c, 1e4)
        assert all(max(abs(a) for a, _ in o[1:]) < .05-1e-9 for o in groups.values())     # every top block at the edge
    u, info = P.exc_order(c, 1e3 if regime != "edge" else 1e4, target)
    ref = brute(c, 1e3 if regime != "edge" else 1e4, target)
    if ref is None:
        assert u is None
        return
    assert info["status"] == ["optimal", "optimal"]             # (the synthetic sums differ by 0.01 pu: within the gaps
    assert abs(np.abs(u).sum()-ref[0]) <= 1e-12 and abs(info["committed"]-ref[1]) <= 1e-9    # the optimum itself)
    assert info["stop"] in P.STOPS and info["stop"] != "open"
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
    """The questions: the start tree and itself again (open every hour, no MIQP), in each module given (ask returns
    the trees alone since OF, 2026-12-19; REF's also its {question: meter} and passive rates)."""
    for m in modules:
        monkeypatch.setattr(m, "ask", lambda model, T, *a, m=m, **k: {"T": T, "R": list(T)} if m is P else
                            ({"T": T, "R": list(T)}, {}, {"R": .05}))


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


def record(out):
    """A run's log and targets without what OF (2026-12-19) changed in the record only: the hourly "terms" (REF's,
    the first freeze's p_R, pi_R, delta_R, phi_R), "p_R" (HG-W's, since) and "fit" (REF's model check, log only, removed
    at OF's point 6), and the targets' "devices" and "estimate" (REF's, empty with DEVICES 0)."""
    log = [{k: v for k, v in e.items() if k not in ("terms", "p_R", "fit")} for e in json.loads(out[1])]
    return log, {k: v for k, v in json.loads(out[2]).items() if k not in ("devices", "estimate")}


def reference_module():
    """probe_cert as of REF (the branch's base), loaded from git under its own name; skipped without git (failed under
    PTID_P0_STRICT=1)."""
    root = Path(__file__).resolve().parents[3]
    try:
        src = subprocess.run(["git", "show", f"{REF}:topology_study/ptid/runs/probe_cert.py"], cwd=root,
                             capture_output=True, text=True, check=True, encoding="utf-8").stdout
    except (OSError, subprocess.CalledProcessError):
        missing(f"git or commit {REF} not available")
    mod = ModuleType("probe_cert_ref")
    mod.__file__ = P.__file__
    exec(compile(src, f"probe_cert@{REF}", "exec"), mod.__dict__)
    return mod


@pytest.mark.parametrize("layout,draw", [("M2p", 1), ("A1", 0)], ids=["M2p_1", "A1_0"])
@pytest.mark.parametrize("random", (None, "phase Q"))
def test_switches_off_is_the_day_before_p0(day, monkeypatch, random, layout, draw):
    """With RANDOM None (the proposed order) and with phase Q's random order, FREEZE_QUESTIONS off: today's probing day
    is REF's bit for bit (data, hourly log, targets) on M2p_1 s81 (Microgrids) and on A1_0 s81 (Households: the A set,
    the merge critic's gap) in the corrected world, the order stubbed alike. REF gets today's power cap (CAP,
    2026-12-19, probe_cert.CAP_VERSION 2: the M cap from the passive days only; the A cap is REF's), which phase Q's
    random order reads."""
    ref = reference_module()
    f, sim, tree = day(layout, draw)
    same_questions(monkeypatch, P, ref)
    monkeypatch.setattr(ref, "order_cap", P.order_cap)
    for m in (P, ref):
        monkeypatch.setattr(m, "order", meter_order(None))
        monkeypatch.setattr(m, "RANDOM", None if random is None else dict(plan={h: 400. for h in range(0, 24, 2)},
                                                                          rep=1))
    a, b = run(P, f, sim, tree), run(ref, f, sim, tree)
    assert record(a) == record(b)
    assert all(np.array_equal(a[0][k], b[0][k]) for k in b[0])
    assert ('"random"' in a[1]) == (random is not None) and '"baseline"' not in a[1]


def battery_hours(world, monkeypatch):
    """Records (the hour's ranges in pu, the order, the hour's menu) at each delivery of the battery world (the ranges
    from which Microgrids formed the hour's menu, OF; until then Microgrids.hour_ranges, which the orders took)."""
    got, deliver = [], world.deliver

    def record(h, u):
        assert world.last[0] == h
        got.append(((world.last[1]/BASE_KW, world.last[2]/BASE_KW), None if u is None else u.copy(), world.offers))
        return deliver(h, u)

    monkeypatch.setattr(world, "deliver", record)
    return got


@pytest.mark.parametrize("rule,fill", [("RAND-H", None), ("RAND-F", None), ("EXC", None), ("RAND-H", "largest")])
def test_baseline_days_in_the_battery_world(day, monkeypatch, rule, fill):
    """V6: RAND-H, RAND-F (the registered fill "repair", a baseline dict's default) and EXC days (and RAND-H with the
    labelled comparison "largest") on M2p_1 s81 (meter 50, F1's
    first case) go through the corrected world: every order one of the hour's offers as the microgrid made it (OF:
    within the hour's ranges, none at a meter without a battery), the limits held, orders only in plan hours, no hour above its target, the carry on the settled basis
    (here with delivery shortfalls: the world's settled halved), each plan hour's stop logged, and the day's unspent
    carry."""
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
    monkeypatch.setattr(P, "RANDOM", dict(rule=rule, plan=plan, rep=1, basis="settled",
                                          **({} if fill is None else {"fill": fill})))
    data, log, targets, _ = P.probe_day(f, sim, sim.hours(0, START), tree, START, world=w)
    fill = None if rule == "EXC" else fill or "repair"                          # the fill the day ran (A2's default)
    ordered = [(r, u, o) for r, u, o in got if u is not None]
    assert len(got) == 24 and ordered
    for (up, down), u, offers in ordered:
        assert np.all(u <= up+1e-12) and np.all(-u <= down+1e-12) and np.all(u[~w.B.is_mg] == 0.)
        assert all(any(a == u[i] for a, _ in offers[int(i)]) for i in np.flatnonzero(u))     # an offer, not resized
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
        assert b["stop"] in (*P.STOPS, "budget") and b["stop"] != "open"
        assert b["stop"] == "target" or abs(b["left_cny"]-(b["target"]-b["committed"])) < 1e-6
        assert ("repairs" in b) == (fill == "repair") and (rule == "EXC") == ("status" in b)
        if e["order"] is not None:
            assert b["meters"] == len(e["order"]) and abs(b["kw"]-sum(abs(a) for a in e["order"].values())*BASE_KW) < 1e-9
            if rule == "EXC":                       # (a stopped MILP is logged with its bound: the server smoke's count)
                assert b["status"][0] == "optimal" and b["status"][1] in ("optimal", "time limit")
                assert abs(b["obj"][1]-e["cost"]) <= 1e-6 and b["bound"][1] >= b["obj"][1]-1e-6
            assert all(abs(a)*BASE_KW >= hh.MIN_KW for a in (e["order"] or {}).values())     # no dust offer
            assert abs(b["cap_kw"]-P.order_cap(sim.hours(0, START), f)*BASE_KW) < 1e-9 and b["kw"] <= b["cap_kw"]+1e-9
    assert targets["baseline"] == dict(rule=rule, rep=1, basis="settled", plan_hours=5, plan_total=115., unspent=carry,
                                       **({} if fill is None else {"fill": fill}))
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


@pytest.mark.parametrize("fill", (None, "largest"), ids=["repair (registered)", "largest"])
def test_rand_h_day_in_the_a_world_and_the_committed_basis(day, monkeypatch, fill):
    """A1_0 s81 (Households): RAND-H orders the households' own offers (Households.committed asserts each is one), within
    the target, and the committed basis carries the target less the committed CNY; with the registered fill (a
    baseline dict without "fill": "repair") and the labelled comparison "largest"."""
    f, sim, tree = day("A1", 0)
    same_questions(monkeypatch, P)
    plan = {8: 15., 9: 4., 19: 40.}
    monkeypatch.setattr(P, "RANDOM", dict(rule="RAND-H", plan=plan, rep=3, basis="committed",
                                          **({} if fill is None else {"fill": fill})))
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
    assert targets["baseline"]["fill"] == (fill or "repair")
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
    before = out.read_bytes()
    with pytest.raises(SystemExit, match="exists"):             # an existing OUT is never overwritten
        ns.main([str(src), str(out), "--feeders", "_s82"])
    assert out.read_bytes() == before
    out2 = tmp_path/"noord_s82.jsonl"
    assert ns.main([str(src), str(out2), "--feeders", "_s82"]) == 0 and len(out2.read_text().splitlines()) == 1
    with pytest.raises(SystemExit):
        ns.noord(dict(rows[0], feeder="main_edp_dev_A1_0_n52_s93"))
    # a refused row or an empty selection writes nothing (no partial OUT to block a retry; the review's R2)
    bad = tmp_path/"starts_bad.jsonl"
    bad.write_text("".join(json.dumps(r)+"\n" for r in (rows[0], dict(rows[1], feeder="main_edp_dev_M1_0_n44_s93"))),
                   encoding="utf-8")
    out3 = tmp_path/"noord_bad.jsonl"
    with pytest.raises(SystemExit, match="above 92"):
        ns.main([str(bad), str(out3)])
    assert not out3.exists()
    nobudget = tmp_path/"starts_nobudget.jsonl"
    nobudget.write_text(json.dumps({k: v for k, v in rows[0].items() if k != "budget"})+"\n", encoding="utf-8")
    with pytest.raises(KeyError):
        ns.main([str(nobudget), str(out3)])
    assert not out3.exists()
    with pytest.raises(SystemExit, match="no row"):
        ns.main([str(src), str(out3), "--feeders", "_s99"])
    assert not out3.exists()
    assert ns.main([str(src), str(out3)]) == 0 and out3.read_bytes() == before     # the retry with the same OUT


# ------------------------------------------------------------------ FQ and UW in the day
def fq_questions(monkeypatch, start, other, module=P):
    """The questions (in `module`): from `start` one rival, `other`; from `other` the start again. Returns the list of
    (the tree the questions were built from, its rival), one per build. ask returns the trees alone since OF
    (2026-12-19); REF's also its {question: meter} and passive rates."""
    calls = []

    def ask(model, T, *a, **k):
        T, a_, b_ = (canonical(node_probe2.on_leaves(x, model)) for x in (T, start, other))
        calls.append((T, b_ if T != b_ else a_))
        trees = {"T": T, "R": calls[-1][1]}
        return trees if module is P else (trees, {}, {"R": .05})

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
    assert record(a) == record(b) and all(np.array_equal(a[0][k], b[0][k]) for k in b[0])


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
    "p_R" ("terms" until OF); with an order rule that reads no weight, nothing else in the day differs."""
    f, sim, tree = day("M2p", 1)
    same_questions(monkeypatch, P)
    monkeypatch.setattr(P, "order", meter_order(None))
    a = run(P, f, sim, tree)
    monkeypatch.setattr(P, "STAKES", False)
    b = run(P, f, sim, tree)
    la, lb = json.loads(a[1]), json.loads(b[1])
    assert all("weight" in e and "p_R" in e and e["solver"]["weight"] == ["R"] for e in la)
    assert all("weight" not in e and "p_R" not in e and e["solver"]["weight"] is None for e in lb)
    strip = lambda e: {k: v for k, v in e.items() if k not in ("weight", "p_R", "solver")}
    assert [strip(e) for e in la] == [strip(e) for e in lb] and a[2] == b[2]
    assert all(np.array_equal(a[0][k], b[0][k]) for k in a[0])


# ------------------------------------------------------------------ the common preflight (track B) on these days
def preflight():
    """Track B's diagnostics/preflight.py (PTID_P0_PREFLIGHT: another path to it, e.g. track B's worktree); skipped
    when the checkout has none (failed under PTID_P0_STRICT=1, as on the merged P0 branch)."""
    path = Path(os.environ.get("PTID_P0_PREFLIGHT") or DIAG/"preflight.py")
    if not path.exists():
        missing(f"the common preflight ({path.name}, track B) is not in this checkout")
    return diagnostic("preflight", path)


def day_record(log, targets):
    """The probing day's record as probing_day writes it (the fields the preflight's day check reads), through JSON."""
    orders = [e for e in log if e["order"] is not None]
    return json.loads(json.dumps(dict(
        cost=sum(e["cost"] for e in log), settled=sum(e.get("delivery", {}).get("settled", e["cost"]) for e in log),
        hours=len(orders), targets=targets,
        hourly=[dict(e, cost=round(e["cost"], 1), order={i: round(a*BASE_KW, 6) for i, a in (e["order"] or {}).items()})
                for e in log]), default=_plain))


@pytest.mark.parametrize("kind", ("proposed", "noord", "rand-h", "rand-f", "exc", "fq", "uw"))
def test_days_pass_the_common_preflight(day, monkeypatch, kind):
    """The review's A1: a day of every P0 kind made by this track's code (M1_0 s81 in the battery world, the reduced
    day) passes the common preflight's day check for its kind (preflight.check_day: the world, the kind's record,
    EXC's one repetition 1, orders only in plan hours within their targets, FQ without a rebuild, UW without
    weights, NOORD without orders); a baseline day fails the proposed kind's check, an EXC day of repetition 0 its own."""
    pf = preflight()
    f, sim, tree = day("M1", 0)
    same_questions(monkeypatch, P)
    monkeypatch.setattr(P, "order", meter_order(None))
    rule = {"rand-h": "RAND-H", "rand-f": "RAND-F", "exc": "EXC"}.get(kind)
    split = {}
    if rule:
        dr = diagnostic("day_replay")
        plan = {2: 20., 3: 0., 9: 30., 10: 5., 18: 60.}
        plan = dr.plan_f(plan, f.name, 1) if rule == "RAND-F" else plan
        monkeypatch.setattr(P, "RANDOM", dict(rule=rule, plan=plan, rep=1, basis="settled"))    # RAND: "repair"
        split["baseline"] = dict(rule=rule, rep=dr.reps_of(rule)[0], basis="settled",
                                 **({} if rule == "EXC" else {"fill": "repair"}))
    if kind == "noord":
        mc.probe_settings((12, 2000, 0, 20000))
    monkeypatch.setattr(P, "FREEZE_QUESTIONS", kind == "fq")
    monkeypatch.setattr(P, "STAKES", kind != "uw")
    _, log, targets, _ = P.probe_day(f, sim, sim.hours(0, START), tree, START)
    record = day_record(log, targets)
    assert pf.check_day(f.name, split, record, kind) == []
    assert (kind == "noord") == (record["hours"] == 0)
    if rule:
        assert record["hours"] > 0 and pf.check_day(f.name, split, record, "proposed")
        assert not pf.check_day(f.name, split, record, kind) and (rule != "EXC" or pf.check_day(
            f.name, dict(split, baseline=dict(split["baseline"], rep=0)), record, kind))
        if rule != "EXC":                       # A2: the registered fill; "largest" only when flagged (and as logged)
            assert record["targets"]["baseline"]["fill"] == "repair"
            largest = dict(split, baseline=dict(split["baseline"], fill="largest"))
            assert any("fill" in m for m in pf.check_day(f.name, largest, record, kind))
            assert any("targets record the fill" in m for m in pf.check_day(f.name, largest, record, kind, "largest"))
        else:
            assert any("fill" in m for m in pf.check_day(
                f.name, dict(split, baseline=dict(split["baseline"], fill="repair")), record, kind))


# ------------------------------------------------------------------ the spend readout
def test_baseline_ratio_readout(tmp_path, capsys):
    br = diagnostic("baseline_ratio")
    dr = diagnostic("day_replay")

    def proposed(name, settled, cost, hourly):
        return dict(feeder=name, splits={"1": dict(days=[dict(cost=cost, settled=settled, hourly=hourly)])})

    def base(name, rule, rep, plan, settled, cost, over=0., outside=False, fill="registered"):
        fill = (None if rule == "EXC" else "repair") if fill == "registered" else fill     # every RAND row its fill
        hourly = [dict(hour=h, order={"1": 1.}, cost=1., baseline=dict(over=over, kw=1., cap_kw=1.+.01*j,
                                                                        stop="homes" if j else "cap", left_cny=2.5))
                  for j, h in enumerate(plan)]
        if outside:
            hourly.append(dict(hour=23, order={"2": 1.}, cost=1.))
        day_ = dict(cost=cost, settled=settled, kwh=2., kwh_delivered=1.5, homes=2, hours=len(hourly), hourly=hourly,
                    targets=dict(baseline=dict(unspent=1., **({} if fill is None else {"fill": fill}))))
        return dict(feeder=name, splits={"1": dict(days=[day_], baseline=dict(
            rule=rule, rep=rep, basis="settled", plan={str(h): c for h, c in plan.items()},
            **({} if fill is None else {"fill": fill})))})

    hourly = [dict(hour=3, order={"1": 2.}, cost=12., delivery=dict(settled=10.)),
              dict(hour=5, order={"2": 1.}, cost=4., delivery=dict(settled=4.))]
    names = ["main_edp_dev_A1_0_n52_s81", "main_edp_dev_M1_0_n44_s81", "main_edp_dev_M2p_1_n74_s81"]
    plans = [proposed(names[0], 14., 16., hourly), proposed(names[1], 14., 16., hourly), proposed(names[2], 0., 0., [])]
    plan = {3: 10., 5: 4.}
    rows = [base(names[0], "RAND-H", 1, plan, 14., 15.), base(names[0], "RAND-H", 2, plan, 7., 9.),
            base(names[1], "RAND-H", 1, plan, 13.44, 14.), base(names[2], "RAND-H", 1, {}, 0., 0.),
            base(names[1], "RAND-F", 1, dr.plan_f(plan, names[1], 1), 14., 14.),
            base(names[0], "EXC", 1, plan, 7., 8.)]
    records, problems = br.readout(plans, rows)
    assert problems == []
    s = br.summary(records)
    assert s["RAND-H"]["r_S"]["n"] == 3 and abs(s["RAND-H"]["r_S"]["median"]-.96) < 1e-12
    assert abs(s["RAND-H"]["r_S"]["min"]-.5) < 1e-12 and abs(s["RAND-H"]["r_S"]["below"]-1/3) < 1e-12
    assert abs(s["RAND-H"]["case_means"][names[0]]-.75) < 1e-12 and s["RAND-H"]["zero"] == [names[2]]
    assert s["RAND-H"]["at_cap"] == 3 and s["RAND-H"]["hours"] == 6           # hour 3 at its cap, hour 5 0.01 kW short
    assert s["RAND-H"]["stops"] == {"cap": 3, "homes": 3} and s["RAND-H"]["cap_left_cny"] == 7.5
    bad = [base(names[0], "RAND-H", 1, {3: 10.}, 14., 15.), base(names[1], "RAND-H", 1, plan, 14., 15., over=1e-6),
           base(names[1], "RAND-F", 1, plan, 14., 14.), base(names[0], "RAND-H", 2, plan, 14., 15., outside=True),
           base(names[2], "RAND-H", 1, {}, 0., 0.), base(names[2], "RAND-H", 1, {}, 0., 0.)]
    _, problems = br.readout(plans, bad)
    assert len(problems) == 5 and "2 rows" in problems[-1]
    largest = [base(names[0], "RAND-H", 1, plan, 14., 15., fill="largest")]   # the labelled comparison: its own rule
    assert [x["rule"] for x in br.readout(plans, rows+largest)[0]][-1] == "RAND-H (largest)"
    assert br.readout(plans, rows+largest)[1] == []
    for bad_fill, why in ((None, "fill None"), ("biggest", "fill 'biggest'")):    # every RAND row records its fill
        got = br.readout(plans, [base(names[0], "RAND-H", 1, plan, 14., 15., fill=bad_fill)])
        assert got[0][0]["rule"] == f"RAND-H ({bad_fill or 'no fill'})" and any(why in m for m in got[1])
    odd = base(names[0], "RAND-H", 1, plan, 14., 15.)
    odd["splits"]["1"]["days"][0]["targets"]["baseline"]["fill"] = "largest"
    assert any("targets record the fill 'largest'" in m for m in br.readout(plans, [odd])[1])
    exc_fill = base(names[0], "EXC", 1, plan, 7., 8., fill="repair")
    assert any("EXC has none" in m for m in br.readout(plans, [exc_fill])[1])
    # --reps: every case of PLAN with exactly these repetitions of every rule (the review's A4)
    exc = [base(n, "EXC", 1, plan if s_ else {}, s_, s_) for n, s_ in zip(names, (14., 14., 0.))]
    assert br.readout(plans, exc, reps="registered")[1] == [] and br.readout(plans, exc, reps=[1])[1] == []
    assert br.readout(plans, exc[:2], reps="registered")[1] == [f"{names[2]} EXC: repetitions [], not [1]"]
    assert br.readout(plans, rows[:4], reps=[1])[1] == [f"{names[0]} RAND-H: repetitions [1, 2], not [1]"]
    assert len(br.readout(plans, rows[:4], reps="registered")[1]) == 3
    # PLAN must hold proposed days (the review's A9)
    noord = dict(plans[0], noord=True, budget=dict(cap_day=0.))
    assert br.readout([noord, *plans[1:]], rows[2:3])[1] == [f"{names[0]}: the plan row is a NOORD day (PLAN must "
                                                             "hold proposed days)"]
    p, b = tmp_path/"plan.jsonl", tmp_path/"rows.jsonl"
    p.write_text("".join(json.dumps(r)+"\n" for r in plans), encoding="utf-8")
    b.write_text("".join(json.dumps(r)+"\n" for r in rows), encoding="utf-8")
    assert br.main([str(p), str(b)]) == 0
    assert br.main([str(p), str(b), "--gate", "0.95"]) == 0     # EXC's 0.5 is reported, not gated
    assert br.main([str(p), str(b), "--gate", "0.97"]) == 1     # RAND-H's median 0.96
    assert br.main([str(p), str(b), "--reps", "1"]) == 1        # RAND-H rep 2 of A1_0; RAND-F and EXC miss cases
    low = [base(n, "RAND-H", 1, plan, 7., 8., fill="largest") for n in names[:2]]    # the comparison: not gated
    b.write_text("".join(json.dumps(r)+"\n" for r in rows+low), encoding="utf-8")
    assert br.main([str(p), str(b), "--gate", "0.95"]) == 0     # "RAND-H (largest)" 0.5: reported, not gated
    b.write_text("".join(json.dumps(r)+"\n" for r in low+rows[-1:]), encoding="utf-8")
    assert br.main([str(p), str(b)]) == 0                        # the comparison alone reads
    assert br.main([str(p), str(b), "--gate", "0.5"]) == 1      # but gives the gate no registered-fill row
    b.write_text(json.dumps(base(names[2], "EXC", 1, {}, 0., 0.))+"\n", encoding="utf-8")
    assert br.main([str(p), str(b)]) == 1                        # no r_S for a rule: no readout
    # --gate: a gated rule that appears only on the comparison fill fails the gate (the review's R1)
    f_largest = base(names[1], "RAND-F", 1, dr.plan_f(plan, names[1], 1), 14., 14., fill="largest")
    b.write_text("".join(json.dumps(r)+"\n" for r in [*rows[:4], f_largest, rows[-1]]), encoding="utf-8")
    capsys.readouterr()
    assert br.main([str(p), str(b)]) == 0                        # without the gate: read, RAND-F (largest) reported
    assert br.main([str(p), str(b), "--gate", "0.95"]) == 1      # RAND-F's r_S 1.0 on "largest" does not stand in
    assert "--gate 0.95: RAND-F has no row of the registered fill 'repair' (only RAND-F (largest))" in \
        capsys.readouterr().out
    b.write_text("".join(json.dumps(r)+"\n" for r in [*rows, f_largest]), encoding="utf-8")
    assert br.main([str(p), str(b), "--gate", "0.95"]) == 0      # with RAND-F's registered row beside it: gated
    # a missing or empty file is never read as no rows of a rule (the review's S2)
    empty = tmp_path/"empty.jsonl"
    empty.write_text("", encoding="utf-8")
    for gone in (tmp_path/"never.jsonl", empty):
        capsys.readouterr()
        assert br.main([str(p), str(b), str(gone)]) == 1
        assert f"PROBLEM {gone}: no rows (a missing or empty file)" in capsys.readouterr().out
    assert br.main([str(tmp_path/"never_plan.jsonl"), str(b)]) == 1
