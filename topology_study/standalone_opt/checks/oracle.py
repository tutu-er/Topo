"""The study side of the checks (DESIGN.md section 9.1), run in a subprocess on the pinned study tree that gen.source
extracts (PYTHONPATH = that tree's topology_study/), never on the working tree's ptid/. The calling process imports
nothing from ptid; the subprocess imports nothing from kernel or opt.

    study(tree, what, *args, kind="orig", eta_hours=None)
                              runs QUERIES[what](*args) in a subprocess on `tree` and returns its JSON answer
    child_env(tree, kind, eta_hours, study=True)
                              a check subprocess's environment: os.environ with every PTID_* removed, PYTHONPATH = tree,
                              UTF-8 and one thread (OMP, MKL, OpenBLAS); the study side then gets PTID_PENALTY,
                              PTID_ETA_HOURS and PTID_P_S=2 set explicitly, the opt side (study=False, check 5's opt
                              subprocess) no PTID_* at all (the only environment access in checks/: check 2 (c)'s
                              allow-list)

One subprocess per call, so per (kind, eta_hours): the study's model.py reads the price once at import (model.py:35-41
at 8190842). Every answer carries where the subprocess imported ptid from and the price its model.py read.

Queries (run in the subprocess):
    arms(names)               {arm: asdict(main_cases.arm_settings(limits("mid"))[arm])} (check 1: the SETTINGS fold;
                              check 3 compares the options' Settings with them)
    forms(specs)              [asdict(replace(arm, **changes)) for each [arm, changes]] (check 3: the study's Settings
                              of each option form, e.g. W2 with reselect_every False for OPT with reselect "conditional")
    prices(feeders)           check 4: the study's Model (node_study.model_of) on each check feeder's data under the
                              subprocess's price: eta, beta, alpha, N, ... or the ValueError it raises
    refit(feeder, arm, changes)
                              check 5 (a): node_probe2.refit with ST = the arm (with `changes`), as day_replay's start
                              runs it, then leader_fixed.certs; tree, H, solver logs, certificate, seconds
    day6(spec)                check 6: a probing day x + 1 from the opt's start tree: probe_day (the hours) and D's end
                              on the opt's day data (dual, single), or probing_day with ST = VAL0 (val0)
    rung7(spec)               check 7: probe_cert.split_rung(f, k) with ST = the arm (each day a probing_day)
    main_one(feeder, arm)     check 5 (b): main_cases.one(f, "mid", 60., arms=(arm,)), the path of the d8 / d6 rows
The feeders come from checks/feeders.py (plain data; this script's directory is the subprocess's sys.path[0]).
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

PRICE_KINDS = ("orig", "bic", "p2")


def child_env(tree, kind="orig", eta_hours=None, *, study=True) -> dict:
    """A check subprocess's environment: every PTID_* of this process dropped, PYTHONPATH = tree, UTF-8, and one
    thread for OpenMP, MKL and OpenBLAS (set before the child imports numpy, whatever this process has), so both sides
    of a comparison run with the same threads. study=True (9.1): the extracted study tree, with the price set
    explicitly (PTID_ETA_HOURS "0", which model.py reads as None: all the Model's hours) and p_s = 2. study=False:
    check 5's opt side (tree = standalone_opt/), with no PTID_* at all (the kernel reads none)."""
    import os
    env = {k: v for k, v in os.environ.items() if not k.upper().startswith("PTID_")}
    env.update(PYTHONPATH=str(Path(tree)), PYTHONIOENCODING="utf-8", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1")
    if study:
        env.update(PTID_PENALTY=kind, PTID_ETA_HOURS=str(eta_hours or 0), PTID_P_S="2")
    return env


def study(tree, what, *args, kind="orig", eta_hours=None):
    """QUERIES[what](*args) in a subprocess on the extracted tree; its answer. Raises AssertionError when the
    subprocess fails, imports ptid from anywhere but `tree`, or read another price than (kind, eta_hours)."""
    if kind not in PRICE_KINDS:
        raise ValueError(f"price kind must be orig, bic or p2, not {kind!r}")
    tree = Path(tree).resolve()
    r = subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), "--study", json.dumps([what, *args])],
                       cwd=str(tree), env=child_env(tree, kind, eta_hours), capture_output=True, text=True,
                       encoding="utf-8")
    if r.returncode:
        raise AssertionError("the study's subprocess failed: "+(r.stderr.strip().splitlines() or ["?"])[-1])
    out = json.loads(r.stdout.strip().splitlines()[-1])
    where = Path(out["ptid"]).resolve()
    if where != tree/"ptid":
        raise AssertionError(f"the study's subprocess imported ptid from {where}, not from the extracted {tree}")
    if out["price"] != [kind, eta_hours]:
        raise AssertionError(f"the study's subprocess read the price {out['price']}, not {[kind, eta_hours]}")
    return out["answer"]


# ======================================================================================================================
# the study side (in the subprocess only)
# ======================================================================================================================

def arms(names):
    from dataclasses import asdict
    from ptid.runs import main_cases as mc
    all_arms = mc.arm_settings(mc.limits("mid"))
    return {a: asdict(all_arms[a]) for a in names}


def forms(specs):
    from dataclasses import asdict, replace
    from ptid.runs import main_cases as mc
    all_arms = mc.arm_settings(mc.limits("mid"))
    return [asdict(replace(all_arms[a], **changes)) for a, changes in specs]


def prices(names):
    """Check 4: {feeder: the study's Model (node_study.model_of, the gate deciding the load) on the feeder's whole data
    under this process's price}: kind, eta_hours (model.py's module value), eta, beta, alpha, N, T, leaves, load and the
    data's digest; or raises (the exception's type) and its message."""
    import feeders                              # checks/feeders.py (this script's directory is sys.path[0])
    from ptid.method import model as mm
    from ptid.runs import node_study as ns
    out = {}
    for name in names:
        f = feeders.build(name, ns)
        data = ns.Simulator(f).history()
        rec = dict(data=feeders.data_digest(data), T=int(len(data["P"])), raises=None)
        try:
            m, load = ns.model_of(data)
            rec.update(kind=m.penalty, eta_hours=mm.ETA_HOURS, eta=m.eta, beta=m.beta, alpha=m.alpha, N=m.N,
                       leaves=m.leaves, load=bool(load))
        except ValueError as e:
            rec.update(raises=type(e).__name__, message=str(e))
        out[name] = rec
    return out


def refit(feeder, arm, changes):
    """Check 5 (a): Algorithm 1 as the study's start runs it (day_replay.start_job: main_cases.probe_settings with the
    registered budget, node_probe2.ST = the arm, here with `changes` replaced; refit(data, SECONDS) with no previous
    leader), then leader_fixed.certs (in solvelog stage "certificate", as start_job's outcome). The canonical tree, raw
    H = float(score(model, canonical(tree))), the polish moves, the gate, stop and passes of LAST_SEARCH (each with its
    polish gain and identify.pass_log: H at each stage and the scans' node entries with the node price they paid), the
    Model's price, the outcome and the full check, the solver log and node MIQPs of each stage, log_full (solvelog.LOG
    reached solvelog.MAX, which drops later entries silently: the solver claims are then inconclusive) and the
    seconds."""
    import time
    from dataclasses import asdict, replace
    import feeders
    from ptid.method import identify, model as mm, search, solvelog
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc, node_probe2, node_study as ns
    diag = Path(mm.__file__).resolve().parents[2]/"experiments"/"node_miqp"/"diagnostics"
    sys.path.insert(0, str(diag))
    import leader_fixed
    mc.probe_settings(feeders.BUDGET, (), arm)
    node_probe2.ST = replace(node_probe2.ST, **changes)
    f = feeders.build(feeder, ns)
    data = ns.Simulator(f).history()
    solvelog.LOG.clear()
    solvelog.STAGE[:] = ["other", None]
    search.SOLVES.clear()
    t0 = time.perf_counter()
    tree, model, moves, kept = node_probe2.refit(data, node_probe2.SECONDS)
    t1 = time.perf_counter()
    out = node_probe2.LAST_SEARCH[0]
    n1, s1 = len(solvelog.LOG), len(search.SOLVES)
    with solvelog.stage("certificate"):
        o, summary = leader_fixed.certs(model, tree, f)
    t2 = time.perf_counter()
    X = canonical(tree)
    rounds = [x for x in out.get("rounds", []) if "trees" in x]
    passes = _plain([dict(added=len(r["price"].get("added", [])),
                          reselect=(r["price"].get("re_solve") or {}).get("status"),
                          removed=r["price"].get("reselect_removed", []),
                          swaps=len((r.get("swap") or {}).get("swaps", [])), polish=r.get("polish", 0),
                          polish_gain=r.get("polish_gain"), log=identify.pass_log(r)) for r in rounds])
    return dict(side="study", settings=asdict(node_probe2.ST), data=feeders.data_digest(data),
                tree=[list(C) for C in X], H=float(ns.score(model, X)), moves=moves, kept=kept,
                load=bool(out["gate"]["load"]), stop=out.get("stop"), passes=passes,
                price=dict(kind=model.penalty, eta_hours=mm.ETA_HOURS, eta=model.eta, beta=model.beta,
                           alpha=model.alpha, N=model.N, T=model.T, leaves=model.leaves),
                outcome=o, summary=summary,
                log=dict(search=[dict(x) for x in solvelog.LOG[:n1]], certificate=[dict(x) for x in solvelog.LOG[n1:]]),
                solves=dict(search=[list(x) for x in search.SOLVES[:s1]],
                            certificate=[list(x) for x in search.SOLVES[s1:]]),
                log_full=len(solvelog.LOG) >= solvelog.MAX, seconds=dict(search=t1-t0, certificate=t2-t1))


# ---------------------------------------------------------------- checks 6 and 7: the probing day and the rung
HOURLY_DROP = ("toward", "closed", "phi_off")   # log-only hourly keys of the study (AIM_LOG, PHI; DESIGN.md 6.4, 9.3)


def _plain(x):
    """x through JSON as the opt's records.plain makes it: numpy scalars and arrays as numbers and lists."""
    return json.loads(json.dumps(x, default=lambda v: v.tolist() if hasattr(v, "tolist") else
                                 sorted(v) if isinstance(v, (set, frozenset)) else str(v)))


def _study_modules():
    """The study's modules for checks 6 and 7, with leader_fixed, wrong_cert_check and day_replay importable from the
    pinned tree's diagnostics."""
    from ptid.method import model as mm
    diag = Path(mm.__file__).resolve().parents[2]/"experiments"/"node_miqp"/"diagnostics"
    if str(diag) not in sys.path:
        sys.path.insert(0, str(diag))


def _reset():
    """The process-global logs (as core.reset on the opt side)."""
    from ptid.method import search, solvelog
    from ptid.runs import node_probe2, probe_cert as P
    solvelog.LOG.clear()
    solvelog.STAGE[:] = ["other", None]
    search.SOLVES.clear()
    P.CLIMBS.clear()
    node_probe2.LAST_REFIT.clear()
    node_probe2.LAST_SEARCH[:] = [None, 0., []]
    search.THREADS = 1


def _slice(n0, s0, n1=None, s1=None):
    """The solver log entries and node MIQPs made between two marks."""
    from ptid.method import search, solvelog
    return dict(log=[dict(x) for x in solvelog.LOG[n0:n1]], solves=[list(x) for x in search.SOLVES[s0:s1]])


def _price(model):
    from ptid.method import model as mm
    return dict(kind=model.penalty, eta_hours=mm.ETA_HOURS, eta=model.eta, beta=model.beta, alpha=model.alpha,
                N=model.N, T=model.T, leaves=model.leaves)


def _climbs(entries):
    """probing_day's formula (probe_cert.py:1174-1175)."""
    from ptid.runs.probe_cert import CLIMB
    return dict(n=len(entries), max_passes=max((p for p, _ in entries), default=0),
                limit_hit=sum(1 for p, mv in entries if p >= CLIMB and mv), passes=[p for p, _ in entries])


def _hourly(log):
    """probing_day's hourly rounding (probe_cert.py:1189-1191)."""
    from ptid.runs.node_study import BASE_KW
    return [dict(e, cost=round(e["cost"], 1), order={i: round(a*BASE_KW, 6) for i, a in (e["order"] or {}).items()})
            for e in log]


def _search_of():
    """refit's search as node_probe2.LAST_SEARCH holds it: the gate's load, the stop and the per-pass records
    (leader_fixed.refine's keys)."""
    from ptid.method import identify
    from ptid.runs import node_probe2
    out = node_probe2.LAST_SEARCH[0]
    rounds = [x for x in out.get("rounds", []) if "trees" in x]
    passes = [dict(added=len(r["price"].get("added", [])), reselect=(r["price"].get("re_solve") or {}).get("status"),
                   removed=r["price"].get("reselect_removed", []), swaps=len((r.get("swap") or {}).get("swaps", [])),
                   polish=r.get("polish", 0), polish_gain=r.get("polish_gain"), log=identify.pass_log(r))
              for r in rounds]
    return dict(load=bool(out["gate"]["load"]), stop=out.get("stop"), passes=passes)


def _full(model, tree, f, o):
    """leader_fixed.certs' summary from an outcome already made (probing_day's): the full check of every false
    cabinet line (wrong_cert_check.false_cabinets, certify_all)."""
    from ptid.runs.node_probe2 import SECONDS
    from wrong_cert_check import certify_all, false_cabinets
    lines, false = false_cabinets(f, tree)
    full = certify_all(model, lines, false, f.n, SECONDS) if false else []
    return dict(certified=int(sum(o["certified"])), found=int(sum(o["found"])), wrong=int(o["wrong"]),
                false_cabinets=len(false), full_wrong=sum(x["decided"] for x in full),
                full=[x for x in full if x["decided"]])


def _hours(f, sim, data, tree, first_hour):
    """probe_day from `tree` with the module's START_CLIMB / SWITCH_CLIMB and the subprocess's price, its climbs read
    right after it (the hours only, 9.1), the hourly entries with the study's rounding."""
    import feeders
    from ptid.method import search, solvelog
    from ptid.runs import probe_cert as P
    P.CLIMBS.clear()
    n0, s0 = len(solvelog.LOG), len(search.SOLVES)
    t0 = time.perf_counter()
    data, log, targets, lead = P.probe_day(f, sim, data, [tuple(C) for C in tree], first_hour, P.SECONDS, (), None)
    targets["climbs"] = _climbs(list(P.CLIMBS))
    from ptid.runs.node_study import BASE_KW
    orders = [e for e in log if e["order"] is not None]          # probing_day's day fields (probe_cert.py:1181-1188)
    day = dict(cost=sum(e["cost"] for e in log)+P.DEVICE_CNY*len(targets["devices"]),
               settled=sum(e.get("delivery", {}).get("settled", e["cost"]) for e in log),
               hours=len(orders), homes=sum(len(e["order"]) for e in orders),
               kwh=sum(abs(a) for e in orders for a in e["order"].values())*BASE_KW,
               kwh_delivered=sum(e.get("delivery", {}).get("kwh_delivered", sum(
                   abs(a) for a in (e["order"] or {}).values())*BASE_KW) for e in log),
               fuse_cut=sum(e.get("fuse_cut", 0.) for e in log),
               rivals=[len(e["open"]) for e in log])
    return data, dict(hourly=_hourly(log), targets=targets, day=day, lead=[list(C) for C in lead],
                      data=feeders.data_digest(data), seconds=time.perf_counter()-t0, **_slice(n0, s0))


def _dual_end(f, data, lead_tree, arm, changes, dual):
    """D's day end on given data (leader_fixed.job_dual's steps for one arm, leader_fixed.py:664-697): first_tree on all
    data with the loop's Settings less re-selection in every pass (st[False]), T_N^0 and T_L^0 (the lead tree on the
    model's leaves), leader_fixed.refine of each (N before L; L shares N's loop when the keys are equal), the rule of
    leader_fixed.py:697 at DUAL_TIE, then leader_fixed.certs of the kept tree."""
    from dataclasses import asdict, replace
    import feeders
    import leader_fixed as lf
    from ptid.method import identify, search, solvelog
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc, node_probe2, node_study as ns
    loop = replace(mc.arm_settings(mc.limits("mid"))[arm], **changes)
    first_st = replace(loop, reselect_every=False)
    n0, s0 = len(solvelog.LOG), len(search.SOLVES)
    t0 = time.perf_counter()
    model, gate, pool, N0, first, _ = identify.first_tree(data["P"], data["Q"], data["Y"], data["V0sq"],
                                                         data["Ppcc"], data["Qpcc"], first_st)
    N0 = canonical(N0)
    L0 = canonical(node_probe2.on_leaves(lf.T(lead_tree), model))
    rn = lf.refine(model, N0, loop)
    rl = None
    if dual:
        rl = dict(rn, shared=True) if lf.key(L0) == lf.key(N0) else dict(lf.refine(model, L0, loop), shared=False)
    p = "L" if dual and rl["H"] < rn["H"]-lf.DUAL_TIE else "N"
    r = rl if p == "L" else rn
    n1, s1 = len(solvelog.LOG), len(search.SOLVES)
    o, summary = lf.certs(model, r["tree"], f)
    inpool = set(canonical(pool))
    sc = lambda X: float(ns.score(model, X))
    strip = lambda x: None if x is None else {k: v for k, v in x.items() if k != "tree"}
    return dict(path=p, kept=p == "L", H=r["H"], H_N=rn["H"], H_L=None if rl is None else rl["H"],
                identical=rl is not None and lf.key(rn["tree"]) == lf.key(rl["tree"]),
                shared=None if rl is None else rl["shared"], load=bool(gate["load"]), tree=[list(C) for C in r["tree"]],
                trees=dict(N=rn["tree"], L=None if rl is None else rl["tree"], N0=N0, L0=L0),
                start=dict(identical=lf.key(L0) == lf.key(N0), L0_outside_pool=sum(C not in inpool for C in L0),
                           L0_lines=len(L0), N0_lines=len(N0), H_N0=sc(N0), H_L0=sc(L0)),
                first=dict(status=first.get("status"), pool=len(inpool)), runs=dict(N=strip(rn), L=strip(rl)),
                first_settings=asdict(first_st), loop_settings=asdict(loop), price=_price(model), outcome=o,
                summary=summary, data=feeders.data_digest(data), seconds=time.perf_counter()-t0,
                search=_slice(n0, s0, n1, s1), certificate=_slice(n1, s1))


def day6(spec):
    """Check 6, the study's probing day on a check feeder as x + 1 (spec: feeder, first_hour = 24 x, the opt's start
    tree, climbs [START_CLIMB, SWITCH_CLIMB], end "dual" | "single" | "val0", arm and changes, and for dual and single
    the opt's day data (npz) and its targets' lead_tree). Budget and ST as main_cases.probe_settings sets them (ST =
    VAL0 for the val0 end, as every study x5 row: day_replay --arm VAL0), the climbs as day_replay.settings_of sets
    them. dual / single: probe_day (the hours; climbs read right after it) and D's end on the OPT side's data (9.1).
    val0: probing_day, its hours' and end's solves kept apart (probe_day and day_end wrapped, the calls unchanged) and
    the full check of its tree (leader_fixed.certs' summary). Also day_replay.penalty_of of the passive hours."""
    import numpy as np
    import feeders
    _study_modules()
    from day_replay import penalty_of
    from ptid.method import search, solvelog
    from ptid.runs import main_cases as mc, node_probe2, node_study as ns, probe_cert as P
    mc.probe_settings(feeders.BUDGET, (), "VAL0" if spec["end"] == "val0" else spec["arm"])
    P.START_CLIMB, P.SWITCH_CLIMB = (bool(x) for x in spec["climbs"])
    f = feeders.build(spec["feeder"], ns)
    sim = ns.Simulator(f)
    x = int(spec["first_hour"])
    data = sim.hours(0, x)
    _reset()
    from dataclasses import asdict
    out = dict(data0=feeders.data_digest(data), penalty=penalty_of(data), climbs=[P.START_CLIMB, P.SWITCH_CLIMB],
               st=asdict(node_probe2.ST))
    if spec["end"] in ("dual", "single"):
        _, out["hours"] = _hours(f, sim, data, spec["start_tree"], x)
        z = np.load(spec["npz"])
        mine = {k: z[k] for k in z.files}
        out["end"] = _dual_end(f, mine, spec["lead_tree"], spec["arm"], spec["changes"], spec["end"] == "dual")
        out["log_full"] = len(solvelog.LOG) >= solvelog.MAX
        return _plain(out)
    cap = {}
    pd, de = P.probe_day, P.day_end

    def probe_day(*a, **k):                     # probing_day's own call, unchanged; its solves kept before it clears
        n0, s0 = len(solvelog.LOG), len(search.SOLVES)   # solvelog.LOG for the end (probe_cert.py:1172)
        t0 = time.perf_counter()
        r = pd(*a, **k)
        cap["hours"] = dict(_slice(n0, s0), data=feeders.data_digest(r[0]), entries=list(P.CLIMBS),
                            seconds=time.perf_counter()-t0)
        cap["s_end"] = len(search.SOLVES)
        return r

    def day_end(*a, **k):
        r = de(*a, **k)
        cap["model"], cap["search"] = r[1], _search_of()
        cap["n_end"], cap["s_cert"] = len(solvelog.LOG), len(search.SOLVES)     # after the end's refit: the
        return r                                                                # certificate's solves follow

    P.probe_day, P.day_end = probe_day, day_end
    try:
        t0 = time.perf_counter()
        data1, tree, d = P.probing_day(f, sim, data, [tuple(C) for C in spec["start_tree"]], x, 1, P.SECONDS, (), [])
        secs = time.perf_counter()-t0
    finally:
        P.probe_day, P.day_end = pd, de
    model = cap["model"]
    summary = _full(model, tree, f, d)         # the full check after probing_day's outcome: both are the certificate
    out["hours"] = cap["hours"]
    out["day"] = d
    out["end"] = dict(tree=[list(C) for C in canonical_lists(tree)], price=_price(model), summary=summary,
                      stop=cap["search"]["stop"], passes=cap["search"]["passes"], load=cap["search"]["load"],
                      H=float(ns.score(model, canonical_lists(tree))), search=dict(log=[dict(e) for e in solvelog.LOG[:cap["n_end"]]],
                                                                  solves=[list(e) for e in
                                                                          search.SOLVES[cap["s_end"]:cap["s_cert"]]]),
                      certificate=_slice(cap["n_end"], cap["s_cert"]), seconds=secs-cap["hours"]["seconds"])
    out["data"] = feeders.data_digest(data1)
    out["log_full"] = len(solvelog.LOG) >= solvelog.MAX
    return _plain(out)


def canonical_lists(tree):
    """A tree as canonical int tuples (the opt's alg1.lines)."""
    from ptid.method.sets import canonical
    return [tuple(int(i) for i in C) for C in canonical(tuple(C) for C in tree)]


def rung7(spec):
    """Check 7's val0 side: probe_cert.split_rung(f, k) on a check feeder (spec: feeder, k, arm, climbs) with budget and
    ST as main_cases.probe_settings sets them, the climbs as module values: Algorithm 1 on the first 24 (D - k) hours,
    then k probing days, each a probing_day ended by VAL0's day end with ST. node_probe2.refit, probe_cert.probe_day
    and probe_cert.day_end are wrapped (the calls unchanged) to keep each refit's tree and Model, each day's hours'
    solves and the end's Model and search."""
    from dataclasses import asdict
    import feeders
    _study_modules()
    from day_replay import penalty_of
    from ptid.method import search, solvelog
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc, node_probe2, node_study as ns, probe_cert as P
    mc.probe_settings(feeders.BUDGET, (), spec["arm"])
    P.START_CLIMB, P.SWITCH_CLIMB = (bool(x) for x in spec["climbs"])
    f = feeders.build(spec["feeder"], ns)
    k = int(spec["k"])
    _reset()
    cap = dict(refits=[], hours=[], ends=[])
    rf, pd, de = node_probe2.refit, P.probe_day, P.day_end

    def refit(*a, **kw):
        r = rf(*a, **kw)
        cap["refits"].append(dict(tree=[list(C) for C in canonical(r[0])], H=float(ns.score(r[1], canonical(r[0]))),
                                  price=_price(r[1]), search=_search_of(), trace=dict(node_probe2.LAST_REFIT)))
        return r

    def probe_day(*a, **kw):
        n0, s0 = len(solvelog.LOG), len(search.SOLVES)
        r = pd(*a, **kw)
        cap["hours"].append(dict(_slice(n0, s0), data=feeders.data_digest(r[0]), entries=list(P.CLIMBS),
                                 tree=[list(C) for C in canonical(a[3])], s0=s0,
                                 pre=[dict(e) for e in solvelog.LOG[:n0]]))    # the start's or the last end's
        return r                                                               # (refit and outcome) solves

    def day_end(*a, **kw):
        s0 = len(search.SOLVES)
        r = de(*a, **kw)
        cap["ends"].append(dict(price=_price(r[1]), H=float(ns.score(r[1], canonical(r[0]))),
                                tree=[list(C) for C in canonical(r[0])], s_after=len(search.SOLVES),
                                solves=[list(e) for e in search.SOLVES[s0:]], log=[dict(e) for e in solvelog.LOG]))
        return r

    node_probe2.refit, P.probe_day, P.day_end = refit, probe_day, day_end
    try:
        t0 = time.perf_counter()
        split = P.split_rung(f, k)
        secs = time.perf_counter()-t0
    finally:
        node_probe2.refit, P.probe_day, P.day_end = rf, pd, de
    sim = ns.Simulator(f)
    return _plain(dict(split=split, cap=cap, penalty=penalty_of(sim.hours(0, f.hours-24*k)), seconds=secs,
                       data0=feeders.data_digest(sim.hours(0, f.hours-24*k)), st=asdict(node_probe2.ST),
                       climbs=[P.START_CLIMB, P.SWITCH_CLIMB], solves_all=[list(e) for e in search.SOLVES],
                       log_tail=[dict(e) for e in solvelog.LOG], log_full=len(solvelog.LOG) >= solvelog.MAX))


def main_one(feeder, arm):
    """Check 5 (b): main_cases.one(f, "mid", 60., arms=(arm,)), the path of the registered d8 / d6 rows
    (main_cases.py:1095-1222), on a check feeder. main_cases.one reads f.truth() and f.root_lines() as methods, which the
    synthetic Feeder lacks, so f is a subclass whose two methods return node_study.truth(f0) and root_lines(f0),
    computed once on the original, unwrapped instance f0 (node_study's functions dispatch on hasattr(f, "truth"), so a
    method calling them on the wrapper would recurse). node_probe2.finish is wrapped (the call unchanged) to keep the
    arm's lines after its end steps, for H on one()'s model. Returns the arm's row fields, the row's price and the
    arm's H."""
    from dataclasses import fields
    import feeders
    from ptid.method import model as mm
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc, node_probe2, node_study as ns
    f0 = feeders.build(feeder, ns)
    truth0, roots0 = ns.truth(f0), ns.root_lines(f0)
    base = type(f0)
    wrapped = type(base.__name__, (base,), dict(truth=lambda self: truth0, root_lines=lambda self: roots0))
    f = wrapped(**{x.name: getattr(f0, x.name) for x in fields(f0)})
    assert f.name == f0.name and ns.truth(f) == truth0 and ns.root_lines(f) == roots0
    cap = []
    fin = node_probe2.finish

    def finish(model, tree, *a, **k):
        r = fin(model, tree, *a, **k)
        cap.append(dict(lines=[tuple(int(i) for i in C) for C in canonical(r[0])], model=model))
        return r

    node_probe2.finish = finish
    try:
        t0 = time.perf_counter()
        row = mc.one(f, "mid", 60., arms=(arm,))
        secs = time.perf_counter()-t0
    finally:
        node_probe2.finish = fin
    a = row["arms"][arm]
    model = cap[-1]["model"] if cap else ns.model_of(ns.Simulator(f0).history())[0]   # one()'s model (the gate)
    H = float(ns.score(model, cap[-1]["lines"])) if cap else None
    return _plain(dict(side="study", path="main_cases.one", arm=arm, tree=a["tree"], found=a["found"],
                       certified=a.get("certified"), extra_decided=a.get("extra_decided"), stop=a["stop"],
                       passes=a.get("passes"), node_solves=a["node_solves"], solve_log=a["solve_log"],
                       lines=None if not cap else cap[-1]["lines"], H=H, finish_calls=len(cap),
                       load_modelled=row["load_modelled"], penalty=row["penalty"],
                       price=_price(model), eta_hours=mm.ETA_HOURS, seconds=secs))


QUERIES = {"arms": arms, "forms": forms, "prices": prices, "refit": refit, "day6": day6, "rung7": rung7,
           "main_one": main_one}


def _child(argv):
    what, *args = json.loads(argv[argv.index("--study")+1])
    from ptid.method import model
    answer = json.loads(json.dumps(QUERIES[what](*args), default=str))
    print(json.dumps(dict(answer=answer, ptid=str(Path(model.__file__).resolve().parents[1]),     # ptid/method/model.py
                          price=[model.PENALTY, model.ETA_HOURS])))
    return 0


if __name__ == "__main__":
    sys.exit(_child(sys.argv))
