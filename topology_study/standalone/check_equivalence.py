"""Checks that the standalone code is the tested code, fixed to PROP, and that alg1.py / alg2.py run Algorithms 1 and 2
as written.

    python check_equivalence.py              # checks 1-8; exit code 1 on any failure
    python check_equivalence.py --quick      # checks 1-5 (about a minute)
    python check_equivalence.py --hours N    # check 8 alone, over the day's first N hours (1-24; 24: the whole day)
    python check_equivalence.py --e2e STARTS [--cases A1_0,M2p_1]    # check 9 alone (not in the default run)

Checks 1, 3, 4, 7, 8 and 9 compare with the study's code (the repository's ptid/ and experiments/, next to this directory);
they run it in a separate process, so this one imports nothing from it (check 5). Without ptid/ they are skipped:
printed [skip], and the exit code is 2 (0 with --allow-skip); the last line counts passed, skipped and failed checks.
1. Same code: each topo/ module is the study's module as make_topo.py copies and folds it, trimmed: every top-level
   statement is a statement of the folded module, in the same order; an import may keep only some of its names.
2. Every name resolves: no topo/ module uses a global name it does not define or import, and every topo module that
   an import names is in topo/.
3. Algorithm 1's settings: alg1.settings(), PROP's settings, are the study's arm WGT in every field
   (main_cases.arm_settings(limits("mid"))["WGT"]), and so are the on/off settings make_topo.py folds in (SETTINGS).
4. After alg2.configure(budget=alg2.BUDGET), every value that main_cases.probe_settings sets and that PROP's
   path reads (those topo/ still holds) is the study's for PROP's day (probe_settings(BUDGET, (), "VAL0") with
   day_replay's overrides START_CLIMB=0,SWITCH_CLIMB=0, as phaseP1closed.sh runs the day), and so are the switches the
   day records (probe_cert.run_switches) and every folded switch (make_topo.SWITCHES; AIM_LOG aside: log only). The
   day's Algorithm 1 settings, node_probe2.ST, are the study's start's (probe_settings with "WGT", as day_replay
   starts ...:WGT): the study's day holds VAL0's there, which no hour reads (alg2.py); and the settings of DUAL's
   searches (leader_fixed.job_dual with --loop-arm WG --dual-limits WGT: WG's loop with WGT's two limits) are
   alg1.settings().
5. Independence: nothing from the repository (ptid) is imported.
6. Algorithm 1 as written: alg1.algorithm1 gives the same tree and passes as the study's path in topo/ (identify with
   PROP's settings, then the end steps as main_cases.one runs them for WGT: finish without the root swap at the
   polish margin inf, which moves nothing) on three small simulated feeders where every solve finishes (so the runs
   are deterministic), one of them with an unmetered load.
7. Algorithm 2 as tested: alg2_smoke.py's fingerprint of PROP's rung 2 + 1 (the start, every hour's order, the cost,
   the day's leader, DUAL's starts, choice and H, the end tree and its certificates, the recorded switches) is the
   study's own on the same feeder, without and with the unmetered load: the study's start (node_probe2.refit with
   WGT), its day as day_replay runs it (probe_cert.probing_day with VAL0's day end, which DUAL replaces) and DUAL
   (leader_fixed.job_dual with arms D, --loop-arm WG, --dual-limits WGT, --certs --whole-tree) on the day's data
   rebuilt from the logged orders, which the check also finds to be the day's own data.
8. A and M closed loop (OF, 2026-12-19): the first AM_HOURS hours of PROP's probing day on seed 81's A1_0 (the homes)
   and M2p_1 (the microgrids' batteries) at 5 + 1, from the case's true tree, here and in the study's process, give
   the same hours exactly: each hour's menus (the participants' own), the offers the operator keeps, the order, the
   committed CNY, the delivery log (delivered energy, settled CNY), kappa_R, p_R and w_R unrounded, the hour's log
   entry (but the solver's seconds and AIM_LOG's log-only entries) and the data the hours leave. Every Gurobi solve is
   limited by AM_WORK work units in place of its seconds (in both runs), so the two runs are deterministic; the cases
   need the data (setup_data.py). With --hours N, check 8 alone over the first N hours (OF's paired seed-81 check runs
   N = 24: the whole day, its data and its leader at the end).
9. End to end (--e2e STARTS, OF's point 8; alone, not in the default run; hours of work): PROP's whole 5 + 1 day on seed
   81's A1_0 and M2p_1 (--cases) from PROP's own stored 5-day trees (the start rows in STARTS, the study's
   starts_WGT_s8186.jsonl), here (alg2.day: the 24 hours, DUAL and the certificates) and in the study's process
   (day_replay.job with --arm VAL0 and D3's overrides, its day end included, then leader_fixed.job_dual as PROP's
   DUAL), give the same day: every hour's menus, the offers kept, the order, the committed CNY, the delivery log
   (delivered energy, settled CNY), the devices' states after the hour, the observations before it, kappa_R, p_R and
   w_R, the hour's log entry; the day's data (and the study's data rebuilt from its logged orders are the day's own),
   its targets (the questions' builds, the leader changes, the day's leader) and the leader's tree; DUAL's two starts,
   both paths (their trees and passes), the choice and the scores; the end tree and its certificates (every field of
   node_probe2.outcome and the false cabinet lines certified). Deterministic: in both runs every timed Gurobi solve
   (one the code gives a time limit) stops by E2E_WORK work units in place of its time limit, a stop by work reported
   as one by time (Status 9, so the code takes its time-limit path; by_work), the untimed solves (the R-hat QP) run to
   their end as in the study, and the code's Python-level wall-clock stops read a frozen clock (Frozen), so none stops
   by time. Implementation equivalence, not production wall-clock performance: the solves stop by work, not by PROP's
   time limits.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE.parent/"ptid"
DIAG = HERE.parent/"experiments"/"node_miqp"/"diagnostics"
LOG_ONLY = {("runs/probe_cert.py", "AIM_LOG")}     # folded off; the study logs with it, the day never reads it
STUDY_ARM = "WGT"                                   # the study's name for PROP's Algorithm 1 (main_cases' arms)
DAY_ARM = "VAL0"                                    # the arm the study's day runs with (day_replay --arm VAL0)
DAY_OVERRIDES = (("START_CLIMB", False), ("SWITCH_CLIMB", False))     # day_replay's START_CLIMB=0,SWITCH_CLIMB=0 (D3)
LOOP_ARM = "WG"                                     # DUAL's loop (leader_fixed --loop-arm WG) and its limits' arm
DUAL_LIMITS = "WGT"                                 # (--dual-limits WGT)
AM_CASES = (("A1", 0), ("M2p", 1))                  # check 8: seed 81's A and M cases (ptid/tests/test_of_offers.py)
AM_SEED, AM_PASSIVE, AM_HOURS = 81, 5, 3            # 5 + 1, the day's first 3 hours (kappa_R moves from hour 1)
AM_WORK = 20.                                       # Gurobi work units per solve in check 8 (deterministic)
AIM_KEYS = ("toward", "closed")                     # the hourly log's AIM_LOG entries (log only: LOG_ONLY)
E2E_CASES = ("A1_0", "M2p_1")                       # check 9 (--e2e): seed 81's A and M cases at 5 + 1
E2E_WORK = 10.                                      # Gurobi work units per timed solve in check 9 (by_work)


def as_json(x):
    from dataclasses import asdict, is_dataclass
    return json.loads(json.dumps(asdict(x) if is_dataclass(x) else x, default=str))


def probe_settings_targets():
    """The (module file, name) pairs that the study's main_cases.probe_settings assigns (read from its source)."""
    import ast
    import inspect
    import textwrap
    from ptid.runs import main_cases as mc
    out = []
    for node in ast.walk(ast.parse(textwrap.dedent(inspect.getsource(mc.probe_settings)))):
        if isinstance(node, ast.Assign):
            for t in node.targets:
                for e in (t.elts if isinstance(t, ast.Tuple) else [t]):
                    e = e.value if isinstance(e, ast.Subscript) else e
                    if isinstance(e, ast.Attribute) and isinstance(e.value, ast.Name):
                        out.append((f"runs/{e.value.id}.py", e.attr))
    return sorted(set(out))


def values_of(pkg, targets):
    """{"module name": value} of `targets` in package pkg (only those the package holds)."""
    import importlib
    out = {}
    for rel, name in targets:
        mod = importlib.import_module(f"{pkg}.{rel[:-3].replace('/', '.')}")
        if hasattr(mod, name):
            out[f"{rel} {name}"] = as_json(getattr(mod, name))
    return out


def study_side(what, budget, load=False):
    """In the study's process (--study): its settings, its day's values after probe_settings and its folded switches'
    values, or its smoke rung's fingerprint."""
    import importlib
    from dataclasses import replace
    from ptid.runs import main_cases as mc, probe_cert as P
    arms = mc.arm_settings(mc.limits("mid"))
    if what == "values":
        from make_topo import SWITCHES
        targets = probe_settings_targets()
        mc.probe_settings(tuple(budget), (), STUDY_ARM)           # the start (day_replay starts ...:WGT)
        start = values_of("ptid", targets)
        mc.probe_settings(tuple(budget), (), DAY_ARM)             # the day (day_replay ... --arm VAL0 overrides)
        for name, value in DAY_OVERRIDES:
            setattr(P, name, value)
        day = values_of("ptid", targets)
        switches = {rel: {k: getattr(importlib.import_module("ptid."+rel[:-3].replace("/", ".")), k) for k in sw}
                    for rel, sw in SWITCHES.items()}
        lim = arms[DUAL_LIMITS]
        dual = replace(arms[LOOP_ARM], node_seconds=lim.node_seconds, first_seconds=lim.first_seconds)
        return as_json(dict(proposed=as_json(arms[STUDY_ARM]), targets=targets, start=start, day=day,
                            run_switches=P.run_switches(), switches=switches, dual=as_json(dual)))
    if what == "closed":                                        # check 8: load = (layout, draw)
        mc.probe_settings(tuple(budget), (), DAY_ARM)             # the day (day_replay ... --arm VAL0 overrides)
        for name, value in DAY_OVERRIDES:
            setattr(P, name, value)
        return closed_loop("ptid", *load)
    if what == "e2e":                                           # check 9: load = (STARTS, case)
        return e2e_study(*load)
    return study_smoke(budget, load)


def study_smoke(budget, load):
    """The study's rung 2 + 1 on alg2_smoke's feeder, step by step as the study runs PROP's rungs (phaseP1closed.sh):
    the start (day_replay start_job: probe_settings with WGT, node_probe2.refit on the passive hours), the day
    (day_replay job: probe_settings with VAL0, the D3 overrides, probe_cert.probing_day from the start's tree with its
    undecided lines), then DUAL (leader_fixed.job_dual on the rung's row, arms D, loop arm WG, limits WGT, certificates,
    whole tree). The P2 price's eta_s comes from the passive hours throughout (PTID_ETA_HOURS). job_dual reads the
    case by its name (probed_baselines.case) and measures each tree against a main case (meas) and its deletions: the
    first is pointed at the smoke feeder, the other two (logging only) are skipped."""
    import numpy as np
    import alg2_smoke
    import leader_fixed
    import probed_baselines
    from ptid.method import model as model_module
    from ptid.runs import main_cases as mc, node_probe2, probe_cert as P
    from ptid.runs.node_study import Feeder, LoadFeeder, Simulator
    f = LoadFeeder(**alg2_smoke.FEEDER, hidden=alg2_smoke.LOAD) if load else Feeder(**alg2_smoke.FEEDER)
    hours = f.hours-24
    model_module.ETA_HOURS = hours
    mc.probe_settings(tuple(budget), (), STUDY_ARM)
    sim = Simulator(f)
    undecided = []
    tree, model, _, _ = node_probe2.refit(sim.hours(0, hours), P.SECONDS, undecided=undecided)
    S0 = dict(**P.outcome(model, tree, f, P.SECONDS), undecided=P.rises(undecided))
    mc.probe_settings(tuple(budget), (), DAY_ARM)
    for name, value in DAY_OVERRIDES:
        setattr(P, name, value)
    sim = Simulator(f)
    data, _, day = P.probing_day(f, sim, sim.hours(0, hours), S0["tree"], hours, 1,
                                 attached=[u["line"] for u in S0["undecided"]])
    S = dict(start=S0, days=[day], switches=P.run_switches(), hours=f.hours, pf=list(getattr(f, "pf", ())))
    b = tuple(budget)
    row = dict(feeder="smoke", budget=dict(homes=b[0], cap_hour=b[1], cap_day=b[2], value=b[3]), refit_arm=DAY_ARM,
               switches=[], splits={"1": S})
    probed_baselines.case = lambda *a, **k: f
    leader_fixed.meas = lambda name, tree: None
    leader_fixed.deletions = lambda *a, **k: {}
    rebuilt = probed_baselines.probed_data(f, S)
    same = sorted(rebuilt) == sorted(data) and all(np.array_equal(rebuilt[k], data[k]) for k in data)
    rec = leader_fixed.job_dual(row, True, ("D",), LOOP_ARM, True, False, DUAL_LIMITS)
    o = rec["outcomes"]["D"][0] if "D" in rec["outcomes"] else day     # reused: the day's own certificate
    end = dict(day, found=o["found"], certified=o["certified"], wrong=o["wrong"], load=o.get("load"))
    w = rec["why"]["D"]
    dual = dict(path=w["path"], H=w["H"], H_N=w["H_N"], H_L=w["H_L"], N0=rec["trees"]["N0"], L0=rec["trees"]["L0"],
                tree=rec["trees"]["D"])
    return dict(alg2_smoke.summary(f, S0["tree"], end, dual, S["switches"]), data_rebuilt_same=bool(same))


class Stop(Exception):
    """Check 8: the day stopped after AM_HOURS hours."""


def plain(x):
    """x as JSON holds it (floats exact; numpy scalars and arrays as numbers and lists; keys as strings)."""
    import numpy as np
    if isinstance(x, dict):
        return {str(k): plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [plain(v) for v in x]
    if isinstance(x, np.ndarray):
        return plain(x.tolist())
    if isinstance(x, np.generic):
        return x.item()
    return x


def digest(data):
    """{key: sha256 of the array's bytes}: the data a run leaves."""
    import hashlib
    import numpy as np
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in sorted(data.items())}


def closed_loop(pkg, layout, draw, hours=AM_HOURS):
    """Check 8's run in package pkg ("topo" here; "ptid" in the study's process, after the study's probe_settings for
    PROP's day): the first `hours` hours (AM_HOURS; 24: the whole day) of the probing day (probe_cert.probe_day) on
    main case (layout, AM_SEED, draw) at AM_PASSIVE + 1 from its true tree, the P2 price's eta_s from the passive
    hours, every Gurobi solve limited by AM_WORK work units (the wall-clock limits set out of reach). Records each
    hour's menus (world.menu), the offers the operator keeps (probe_order_exact.menu, as `order` reads it), the order,
    the committed CNY, the delivery log, every kappa_R, p_R and w_R, the hour's log entry (but the solver's seconds)
    and a digest of the data the hours leave (the whole day: also its leader at the end)."""
    import importlib
    from dataclasses import replace
    import numpy as np
    mod = lambda name: importlib.import_module(f"{pkg}.{name}")
    P, hh, mc, mm = mod("runs.probe_cert"), mod("runs.households"), mod("runs.main_cases"), mod("method.model")
    f = replace(mc.make_main(layout, AM_SEED, draw, "dev"), hours=24*(AM_PASSIVE+1))
    sim, first = mod("runs.node_study").Simulator(f), 24*AM_PASSIVE
    rec = dict(menus=[], kept=[], orders=[], committed=[], delivery=[], kappa=[], p_R=[], w_R=[], entries=[])
    real = dict(offer_menu=P.offer_menu, kappa_of=P.kappa_of, p_wrong=P.p_wrong, question_weights=P.question_weights,
                ORDER_SECONDS=P.ORDER_SECONDS)

    def recorded(name, key):
        def call(*a, **k):
            out = real[name](*a, **k)
            rec[key].append(plain(out))
            return out
        return call

    class World:                                    # the day's participants, recorded hour by hour
        def __init__(self, w):
            self.w = w

        def __getattr__(self, name):
            return getattr(self.w, name)

        def menu(self, h):
            if h >= hours:                              # the day's data so far (probe_day's own), then stop
                rec["data"] = digest(sys._getframe(1).f_locals["data"])
                raise Stop
            out = self.w.menu(h)
            rec["menus"].append(plain(out))
            return out

        def committed(self, u, offers=None):
            out = self.w.committed(u, offers)
            rec["committed"].append(out)
            return out

        def deliver(self, h, u):
            rec["entries"].append(sys._getframe(1).f_locals["entry"])     # completed after the delivery
            rec["orders"].append(None if u is None else {int(i): float(u[i]) for i in np.flatnonzero(u)})
            out = self.w.deliver(h, u)
            rec["delivery"].append(plain(out[2]))
            return out

    mm.ETA_HOURS = first
    mm.env().setParam("WorkLimit", AM_WORK)
    P.ORDER_SECONDS = 1e6
    P.offer_menu, P.kappa_of = recorded("offer_menu", "kept"), recorded("kappa_of", "kappa")
    P.p_wrong, P.question_weights = recorded("p_wrong", "p_R"), recorded("question_weights", "w_R")
    try:
        data, _, _, lead = P.probe_day(f, sim, sim.hours(0, first), [tuple(int(i) for i in C) for C in f.truth()[0]],
                                       first, 1e6, (), World(hh.world(f, sim, first)))
        if hours < 24:
            raise AssertionError("the day did not stop")
        rec["data"], rec["lead"] = digest(data), [[int(i) for i in C] for C in lead]       # the whole day
    except Stop:
        pass
    finally:
        for name, value in real.items():
            setattr(P, name, value)
        mm.env().setParam("WorkLimit", 1e100)
        mm.ETA_HOURS = None
    rec["entries"] = [{k: ({a: b for a, b in v.items() if a != "seconds"} if k == "solver" else v)
                       for k, v in e.items() if k not in AIM_KEYS} for e in rec["entries"]]
    return json.loads(json.dumps(plain(rec)))


class Frozen:
    """--e2e's clock: perf_counter() stands at 0 (every other name is the time module's), so that no Python-level
    wall-clock stop of the code acts (the local searches' deadlines, the bound loops' deadlines, the remaining-time
    arithmetic of the Gurobi time limits): with every timed solve stopped by work (by_work), the runs are
    deterministic."""
    def __getattr__(self, name):
        import time
        return getattr(time, name)

    @staticmethod
    def perf_counter():
        return 0.


def freeze(prefixes):
    """Every loaded module under `prefixes` (top-level names) reads the Frozen clock."""
    import time
    clock = Frozen()
    for name, mod in list(sys.modules.items()):
        if name.split(".")[0] in prefixes and getattr(mod, "time", None) is time:
            mod.time = clock


def real_clock(prefixes):
    """The modules under `prefixes` on the real clock (imported after freeze: they could have stopped by time)."""
    import time
    return sorted(name for name, mod in list(sys.modules.items())
                  if name.split(".")[0] in prefixes and getattr(mod, "time", None) is time)


def by_work(work):
    """--e2e's solves: gurobipy.Model replaced by a subclass whose timed solves (a TimeLimit set) stop by `work` work
    units in place of the time limit and report a stop by work as a stop by time (Status 9: the code's time-limit
    path); untimed solves run to their end. Returns the replaced class (restore: gurobipy.Model = it)."""
    import gurobipy as gp
    base = gp.Model

    class ByWork(base):
        def optimize(self, *a, **k):
            if self.Params.TimeLimit < gp.GRB.INFINITY:
                self.Params.TimeLimit = gp.GRB.INFINITY
                self.Params.WorkLimit = work
            return base.optimize(self, *a, **k)

        @property
        def Status(self):
            s = base.getAttr(self, "Status")
            return gp.GRB.TIME_LIMIT if s == gp.GRB.WORK_LIMIT else s
    gp.Model = ByWork
    return base


def e2e_imports(pkg):
    """Load every module the e2e day reaches in package pkg (before the clock is frozen)."""
    import importlib
    import pkgutil
    method = importlib.import_module(f"{pkg}.method")
    for m in pkgutil.iter_modules(method.__path__):
        importlib.import_module(f"{pkg}.method.{m.name}")
    for m in ("households", "main_cases", "node_probe", "node_probe2", "node_study", "probe_cert", "probe_order_exact"):
        importlib.import_module(f"{pkg}.runs.{m}")


def e2e_row(starts, case):
    """Read one PROP start for both sides of check 9. PROP has no decided step. Current starts omit
    undecided, while the study's day_replay.job expects an explicit list. Adapt only the in-memory row."""
    rows = [json.loads(line) for line in Path(starts).read_text(encoding="utf-8").splitlines() if line.strip()]
    mine = [r for r in rows if r["feeder"].startswith(f"main_edp_dev_{case}_n") and r["feeder"].endswith(
        f"_s{AM_SEED}")]
    if len(mine) != 1:
        raise AssertionError(f"{len(mine)} rows of {case} s{AM_SEED} in {starts}")
    row = mine[0]
    split = row["splits"]["1"]
    start = split["start"]
    arm = row.get("start_arm", row.get("refit_arm", STUDY_ARM))  # a replay's refit_arm may describe the day
    if arm != STUDY_ARM:
        raise AssertionError(f"{case}: expected a {STUDY_ARM} start, got {arm}")
    passive = 24*AM_PASSIVE
    if split["hours"] != passive+24 or start.get("hours", passive) != passive:
        raise AssertionError(f"{case}: check 9 needs {passive} passive hours and one probing day")
    undecided = start.setdefault("undecided", [])
    if not isinstance(undecided, list):
        raise AssertionError(f"{case}: start.undecided must be a list")
    if undecided:
        raise AssertionError(f"{case}: PROP cannot replay a start with {len(undecided)} undecided lines")
    return row


def e2e(pkg, run):
    """--e2e's record of one 5 + 1 day in package pkg: `run(P)` runs the day and DUAL there and returns (DUAL's record,
    the certificates, the modules left on the real clock, extra entries). Recorded: each hour's menus (world.menu),
    the offers the operator keeps (probe_order_exact.menu, as `order` reads it), the order, the committed CNY, the
    delivery log, the devices' state after the hour (a digest of every array the participants hold), the observations
    (a digest of the data before each hour), every kappa_R, p_R and w_R, the hour's log entry (but the seconds and
    AIM_LOG's entries); at the hours' end (probe_day's return) the data's digest, the day's targets (the questions'
    builds, the leader changes, the day's leader) and the leader's tree; then DUAL (both starts, both paths with their
    passes, the choice and the scores) and the certificates (every field of the outcome and the false cabinet lines
    certified). The hours' recorders are taken off when the hours end (the study's day end and DUAL rebuild worlds
    of their own). Every timed Gurobi solve stops by E2E_WORK work units (by_work); `run` freezes the clock
    (Frozen)."""
    import importlib
    import gurobipy as gp
    import numpy as np
    mod = lambda name: importlib.import_module(f"{pkg}.{name}")
    P, hh = mod("runs.probe_cert"), mod("runs.households")
    rec = dict(menus=[], kept=[], orders=[], committed=[], delivery=[], state=[], seen=[], kappa=[], p_R=[], w_R=[],
               entries=[])
    real = dict(offer_menu=P.offer_menu, kappa_of=P.kappa_of, p_wrong=P.p_wrong, question_weights=P.question_weights)
    world, day, order_seconds, hours = hh.world, P.probe_day, P.ORDER_SECONDS, []

    def recorded(name, key):
        def call(*a, **k):
            out = real[name](*a, **k)
            rec[key].append(plain(out))
            return out
        return call

    class World:                                    # the day's participants, recorded hour by hour
        def __init__(self, w):
            self.w = w

        def __getattr__(self, name):
            return getattr(self.w, name)

        def menu(self, h):
            out = self.w.menu(h)
            rec["menus"].append(plain(out))
            return out

        def committed(self, u, offers=None):
            out = self.w.committed(u, offers)
            rec["committed"].append(out)
            return out

        def deliver(self, h, u):
            frame = sys._getframe(1).f_locals
            rec["entries"].append(frame["entry"])          # completed after the delivery
            rec["seen"].append(digest(frame["data"]))      # the observations before this hour
            rec["orders"].append(None if u is None else {int(i): float(u[i]) for i in np.flatnonzero(u)})
            out = self.w.deliver(h, u)
            rec["delivery"].append(plain(out[2]))
            rec["state"].append(digest({k: v for k, v in vars(self.w).items() if isinstance(v, np.ndarray)}))
            return out

    def restore():                                  # the hours' recorders off
        for name, value in real.items():
            setattr(P, name, value)
        hh.world = world

    def probe_day(*a, **k):                         # the hours, then their end as returned
        try:
            data, log, targets, lead = out = day(*a, **k)
        finally:
            restore()
        hours.append(dict(data=digest(data), targets=json.loads(json.dumps(plain(targets))), lead=plain(lead)))
        return out

    model = by_work(E2E_WORK)
    P.ORDER_SECONDS = 1e6
    P.offer_menu, P.kappa_of = recorded("offer_menu", "kept"), recorded("kappa_of", "kappa")
    P.p_wrong, P.question_weights = recorded("p_wrong", "p_R"), recorded("question_weights", "w_R")
    P.probe_day, hh.world = probe_day, lambda *a, **k: World(world(*a, **k))
    try:
        dual, certs, left, extra = run(P)
    finally:
        restore()
        P.probe_day, P.ORDER_SECONDS = day, order_seconds
        gp.Model = model
    if left:
        raise AssertionError(f"modules on the real clock: {left}")
    if len(hours) != 1:
        raise AssertionError(f"{len(hours)} probing days, not 1")
    # If a recorder stops intercepting calls on both sides, two empty traces would compare equal.
    for field in ("menus", "orders", "delivery", "state", "seen", "entries"):
        if len(rec[field]) != 24:
            raise AssertionError(f"{pkg}: recorded {len(rec[field])} {field} for a 24-hour day")
    rec["entries"] = [{k: ({a: b for a, b in v.items() if a != "seconds"} if k == "solver" else v)
                       for k, v in e.items() if k not in AIM_KEYS} for e in rec["entries"]]
    rec.update(hours[0], dual=plain(dual), certs=plain(certs), **extra)
    return json.loads(json.dumps(plain(rec)))


def e2e_pass(p):
    """A pass of Algorithm 1's loop as both pipelines log it: [lines added, the re-selection's status, swaps, polish
    moves]."""
    added = p["added"] if isinstance(p["added"], int) else len(p["added"])
    status = p["reselect"] if "reselect" in p else (p["selection"] or {}).get("status")
    return [added, status, p["swaps"], p["polish"]]


def e2e_mine(starts, case):
    """--e2e here: alg2.day (the hours, then DUAL and the certificates) from the row's start tree."""
    import alg1
    import alg2
    from dataclasses import replace
    from topo.method.sets import canonical
    from topo.runs import main_cases as mc
    from topo.runs.node_study import Simulator
    row = e2e_row(starts, case)
    S = row["splits"]["1"]
    b = row["budget"]
    if (b["homes"], b["cap_hour"], b["cap_day"], b["value"]) != tuple(alg2.BUDGET):
        raise AssertionError(f"the row's budget {b}, not PROP's {alg2.BUDGET}")
    _, layout, draw, _, _ = row["feeder"].replace("main_edp_", "").split("_")
    f = replace(mc.make_main(layout, AM_SEED, int(draw), "dev"), hours=S["hours"], pf=tuple(S.get("pf", ())))
    if f.name != row["feeder"]:
        raise AssertionError(f"{f.name} is not {row['feeder']}")
    e2e_imports("topo")
    refined, refine = [], alg1.refine

    def logged(model, T, st=None, say=None):        # DUAL's paths (alg2.dual: T_N, then T_L unless shared)
        out = refine(model, T, st, say)
        refined.append(out)
        return out

    def run(P):
        freeze(MINE)
        first = f.hours-24
        sim = Simulator(f)
        alg1.refine = logged
        try:
            start_tree = [tuple(int(i) for i in C) for C in S["start"]["tree"]]
            _, tree, day = alg2.day(f, sim, sim.hours(0, first), start_tree, first, budget=alg2.BUDGET)
        finally:
            alg1.refine = refine
        d = day["dual"]
        rn = refined[0]
        rl = refined[0] if d["shared"] else refined[1]
        dual = dict(N0=d["N0"], L0=d["L0"], H_N0=round(d["H_N0"], 3), H_L0=round(d["H_L0"], 3),
                    N=dict(tree=canonical(rn[0]), passes=[e2e_pass(p) for p in rn[1]], stop=rn[2]),
                    L=dict(tree=canonical(rl[0]), passes=[e2e_pass(p) for p in rl[1]], stop=rl[2]),
                    path=d["path"], H=round(d["H"], 3), H_N=round(d["H_N"], 3), H_L=round(d["H_L"], 3), tree=tree)
        certs = dict({k: day[k] for k in OUTCOME_KEYS if k in day}, false_certified=sorted(day["false_certified"]))
        return dual, certs, real_clock(MINE), {}
    return e2e("topo", run)


MINE = ("topo", "alg1", "alg2")                     # --e2e: the modules on the Frozen clock here
THEIRS = ("ptid", "day_replay", "leader_fixed", "probed_baselines", "wrong_cert_check")    # and in the study's process
OUTCOME_KEYS = ("tree", "found", "certified", "node_certified", "meter_gap", "extra_big", "wrong", "wrong_node",
                "missing_laterals", "split", "f1", "load")                  # node_probe2.outcome's fields


def e2e_study(starts, case):
    """--e2e in the study's process: PROP's day as the study runs it (day_replay.job with --arm VAL0 and D3's
    overrides, from the start row; its day end runs too, which DUAL replaces), then DUAL (leader_fixed.job_dual with
    arms D, loop arm WG, limits WGT, certificates, whole tree) on the row it made; extra: a digest of the data DUAL
    rebuilds from the logged orders (probed_baselines.probed_data) and where the end tree's certificates come from."""
    import day_replay
    import leader_fixed
    import probed_baselines
    import wrong_cert_check  # noqa: F401
    from ptid.method import model as model_module
    from ptid.runs import main_cases as mc, node_probe2
    row = e2e_row(starts, case)
    e2e_imports("ptid")
    S0 = row["splits"]["1"]

    def run(P):
        freeze(THEIRS)
        overrides = [[name, str(int(value))] for name, value in DAY_OVERRIDES]
        model_module.ETA_HOURS = S0["hours"]-24                     # PTID_ETA_HOURS = the passive hours
        node_probe2.ST = mc.arm_settings(mc.limits(mc.PROBE_LIMITS))[DAY_ARM]       # day_replay --arm VAL0
        try:
            day_replay.settings_of(row, overrides)                  # day_replay main: the settings before the jobs
            x5 = day_replay.job(row, 1, S0["hours"], overrides, DAY_ARM, None, None)
            S = x5["splits"]["1"]
            f = probed_baselines.case(row["feeder"], S["hours"]//24, mc.pf_of(S))
            rebuilt = digest(probed_baselines.probed_data(f, S))
            rec = leader_fixed.job_dual(x5, True, ("D",), LOOP_ARM, True, False, DUAL_LIMITS)
        finally:
            model_module.ETA_HOURS = None
        w, runs, trees = rec["why"]["D"], rec["runs"], rec["trees"]
        path = lambda p: dict(tree=trees[f"{p}:every"], passes=[e2e_pass(x) for x in runs[f"{p}:every"]["passes"]],
                              stop=runs[f"{p}:every"]["stop"])
        dual = dict(N0=trees["N0"], L0=trees["L0"], H_N0=rec["start"]["H_N0"], H_L0=rec["start"]["H_L0"],
                    N=path("N"), L=path("L"), path=w["path"], H=w["H"], H_N=w["H_N"], H_L=w["H_L"], tree=trees["D"])
        src = rec["cert_source"]["D"]
        o, full = (S["days"][0], src["full"]) if src["logged"] else rec["outcomes"]["D"]
        certs = dict({k: o[k] for k in OUTCOME_KEYS if k in o}, false_certified=sorted(x["line"] for x in full["full"]))
        return dual, certs, real_clock(THEIRS), dict(rebuilt=rebuilt, cert_source=src)
    return e2e("ptid", run)


def check_e2e(starts, cases=E2E_CASES):
    """--e2e (OF's point 8): PROP's whole 5 + 1 day, here and in the study's process, from PROP's stored 5-day trees."""
    import hashlib
    import alg2
    if not SRC.exists() or not DIAG.exists():
        return "skipped (the repository's ptid/ or experiments/ is not next to this directory)"
    out = [f"implementation equivalence, not production wall-clock performance (every timed solve stopped by "
           f"{E2E_WORK:g} work units, the clock frozen); starts {Path(starts).name} md5 "
           f"{hashlib.md5(Path(starts).read_bytes()).hexdigest()}"]
    for case in cases:
        mine = e2e_mine(starts, case)
        theirs = study("e2e", alg2.BUDGET, [str(Path(starts).resolve()), case])
        rebuilt, source = theirs.pop("rebuilt"), theirs.pop("cert_source")
        bad = differ(mine, theirs) + ([] if rebuilt == theirs["data"] else
                                      ["the study's data rebuilt from the logged orders are not the day's own"])
        if bad:
            raise AssertionError(f"{case}: "+"; ".join(x[:300] for x in bad[:6]))
        orders = [o for o in mine["orders"] if o]
        d, t, dual, c = mine["delivery"], mine["targets"], mine["dual"], mine["certs"]
        offered = sum(len(o) for m in mine["menus"] for o in m.values())
        kept = sum(len(g)-1 for k in mine["kept"] for g in k.values())
        out.append(f"{case} s{AM_SEED} 5 + 1 from PROP's stored start tree: the same 24 hours ({offered} offers in the "
                   f"participants' menus, {kept} kept by the operator in the order hours, {len(orders)} orders at "
                   f"{sum(map(len, orders))} meters, {sum(mine['committed']):.1f} CNY committed, "
                   f"{sum(x.get('settled', 0.) for x in d):.1f} settled, "
                   f"{sum(x.get('kwh_delivered', 0.) for x in d):.2f} kWh delivered, the devices' states, "
                   f"{len(mine['kappa'])} kappa_R, {sum(map(len, mine['w_R']))} w_R with their p_R, "
                   f"{t['asks']} question rebuilds, the day's leader {t['lead']}), the same data (the study's rebuilt "
                   f"from its logged orders too), the same DUAL (T_N^0 {len(dual['N0'])} and T_L^0 {len(dual['L0'])} "
                   f"lines; paths N and L in {len(dual['N']['passes'])} and {len(dual['L']['passes'])} passes; "
                   f"T_{dual['path']} kept, H {dual['H']}) and the same certificates (found {sum(c['found'])}, "
                   f"certified {sum(c['certified'])}, wrong {c['wrong']}, {len(c['false_certified'])} false cabinet "
                   f"lines certified; the study's {'reused from its day end' if source['logged'] else 'made by DUAL'})")
    return "; ".join(out)


def study(*args):
    """study_side(*args) in a separate process that imports ptid (this one never does), with the study's PROP
    environment: PTID_PENALTY=p2, no PTID_ETA_HOURS or PTID_P_S (set per step)."""
    import os
    import subprocess
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([str(HERE.parent), str(HERE), str(DIAG)]), PTID_PENALTY="p2")
    for k in ("PTID_ETA_HOURS", "PTID_P_S"):
        env.pop(k, None)
    r = subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), "--study", json.dumps(args)], cwd=HERE,
                       env=env, capture_output=True, text=True)
    if r.returncode:
        raise AssertionError("the study's process failed: "+(r.stderr.strip().splitlines() or ["?"])[-1])
    return json.loads(r.stdout.strip().splitlines()[-1])


_VALUES = {}


def study_values():
    import alg2
    if not _VALUES:
        _VALUES.update(study("values", alg2.BUDGET))
    return _VALUES


def differ(a, b, path=""):
    """Where two JSON values differ: ['path: a != b', ...] (lists of the same length item by item)."""
    if isinstance(a, dict) and isinstance(b, dict):
        return [x for k in sorted(set(a) | set(b)) for x in differ(a.get(k), b.get(k), f"{path}.{k}" if path else k)]
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b) and a != b:
        return [x for k, (u, v) in enumerate(zip(a, b)) for x in differ(u, v, f"{path}[{k}]")]
    return [] if a == b else [f"{path}: {a!r} != {b!r}"]


def check_same_code():
    import ast
    if not SRC.exists():
        return "skipped (the repository's ptid/ is not next to this directory)"
    from make_topo import FILES, folded
    bad, kept, total = [], 0, 0
    same_import = lambda a, b: (type(a) is type(b) and getattr(a, "module", None) == getattr(b, "module", None)
                                and getattr(a, "level", 0) == getattr(b, "level", 0)
                                and {(x.name, x.asname) for x in a.names} <= {(x.name, x.asname) for x in b.names})
    for rel in FILES:
        if not (HERE/"topo"/rel).exists():              # a module nothing uses (make_topo.py leaves it out)
            continue
        mine = ast.parse((HERE/"topo"/rel).read_text(encoding="utf-8")).body
        theirs = ast.parse(folded(rel)).body
        total += len(theirs)
        j = 0
        for node in mine:
            if isinstance(node, (ast.Import, ast.ImportFrom)):
                if not any(same_import(node, t) for t in theirs):
                    bad.append(f"{rel}: an import not in the study's module, line {node.lineno}")
                kept += 1
                continue
            while j < len(theirs) and ast.dump(theirs[j]) != ast.dump(node):
                j += 1
            if j == len(theirs):
                bad.append(f"{rel}: line {node.lineno} is not the study's statement (or is out of order)")
            else:
                j, kept = j+1, kept+1
    if bad:
        raise AssertionError("; ".join(bad[:6]))
    return (f"every statement of topo/ is the study's own as folded ({kept} of the {total} top-level statements "
            f"kept)")


def check_names():
    import ast
    import builtins
    import symtable
    from make_topo import module_of
    known = set(dir(builtins)) | {"__file__", "__name__", "__doc__", "__spec__", "__package__", "__loader__",
                                  "__builtins__", "__path__"}
    bad = []
    for f in sorted((HERE/"topo").rglob("*.py")):
        text = f.read_text(encoding="utf-8")
        table = symtable.symtable(text, str(f), "exec")
        defined = {s.get_name() for s in table.get_symbols() if s.is_assigned() or s.is_imported() or s.is_namespace()}

        def walk(t):
            for s in t.get_symbols():
                name = s.get_name()
                used = s.is_global() or (t.get_type() == "module" and s.is_referenced())
                if used and name not in defined and name not in known:
                    bad.append(f"{f.relative_to(HERE).as_posix()}: '{name}' in {t.get_name()}")
            for c in t.get_children():
                walk(c)
        walk(table)
        rel = f.relative_to(HERE/"topo").as_posix()       # every topo module an import names is here (inside
        for node in ast.walk(ast.parse(text)):              # functions too)
            if not isinstance(node, ast.ImportFrom) or not (node.level or (node.module or "").startswith("topo")):
                continue
            here = "/".join(rel.split("/")[:-1][:len(rel.split("/"))-node.level]+(node.module or "").split("."))
            target = f"{here}.py" if node.level else "/".join(node.module.split(".")[1:])+".py"
            if module_of(node.module or "", rel, node.level) is None or not (HERE/"topo"/target).exists() \
                    and not (HERE/"topo"/target.replace(".py", "/__init__.py")).exists():
                bad.append(f"topo/{rel}: line {node.lineno} imports {target}, which is not in topo/")
    if bad:
        raise AssertionError("; ".join(bad[:8]))
    return "every global name used in topo/ is defined or imported there, and every module imported is there"


def check_settings():
    import alg1
    from make_topo import SETTINGS
    if not SRC.exists():
        return "skipped (the repository's ptid/ is not next to this directory)"
    theirs = study_values()["proposed"]
    bad = differ(as_json(alg1.settings()), theirs)
    bad += [f"folded {k}: {v!r}, the study has {theirs[k]!r}" for k, v in SETTINGS.items() if theirs[k] != v]
    if bad:
        raise AssertionError("; ".join(bad))
    return (f"alg1.settings() are the study's PROP settings ({STUDY_ARM}) in all {len(theirs)} fields; so are the "
            f"{len(SETTINGS)} folded on/off settings")


def check_alg2_settings():
    import alg1
    import alg2
    from make_topo import SWITCHES
    if not SRC.exists():
        return "skipped (the repository's ptid/ is not next to this directory)"
    from topo.runs import probe_cert
    theirs = study_values()
    alg2.configure(budget=alg2.BUDGET)
    targets = [tuple(t) for t in theirs["targets"]]
    mine = values_of("topo", targets)
    st = "runs/node_probe2.py ST"
    bad = differ({k: v for k, v in mine.items() if k != st}, {k: theirs["day"][k] for k in mine if k != st})
    bad += differ(mine.get(st), theirs["start"][st], "ST (the start's)")
    bad += differ(as_json(alg1.settings()), theirs["dual"], "DUAL's searches")
    bad += differ({k: v for k, v in as_json(probe_cert.run_switches()).items() if k != "refit"},
                  {k: v for k, v in theirs["run_switches"].items() if k != "refit"}, "run_switches")
    bad += [f"folded {rel} {k}: {v!r}, the study has {theirs['switches'][rel][k]!r}"
            for rel, sw in SWITCHES.items() for k, v in sw.items()
            if (rel, k) not in LOG_ONLY and as_json(v) != theirs["switches"][rel][k]]
    if bad:
        raise AssertionError("; ".join(bad[:8]))
    gone = [(rel, name) for rel, name in targets if f"{rel} {name}" not in mine]
    folded = sorted(f"{rel.split('/')[-1][:-3]}.{name}" for rel, name in gone if name in SWITCHES.get(rel, {}))
    trimmed = sorted(f"{rel.split('/')[-1][:-3]}.{name}" for rel, name in gone if name not in SWITCHES.get(rel, {}))
    return (f"the {len(mine)} day inputs PROP's path reads are the study's (of the {len(targets)} probe_settings sets; "
            f"folded: {', '.join(folded)}; not in topo/, as PROP's path never reads them: {', '.join(trimmed)}); ST "
            f"is the study's start's ({STUDY_ARM}); DUAL's searches "
            f"run alg1.settings() ({LOOP_ARM} with {DUAL_LIMITS}'s limits); run_switches is the study's day's but its "
            f"refit record; the {sum(map(len, SWITCHES.values()))} folded switches have the study's values")


def check_independent():
    leaked = sorted(m for m in sys.modules if m == "ptid" or m.startswith("ptid."))
    if leaked:
        raise AssertionError(f"repository modules imported: {leaked}")
    return "no ptid module imported"


def check_alg1_as_written():
    import alg1
    import alg2_smoke
    from topo.method import model as model_module
    from topo.method.identify import identify
    from topo.method.sets import canonical
    from topo.runs.node_probe2 import end_margin, finish, off_root
    from topo.runs.node_study import Feeder, LoadFeeder, Simulator, model_of
    out = []
    model_module.ETA_HOURS = None                                           # x + 0: eta_s from all hours
    feeders = (Feeder(**alg2_smoke.FEEDER),
               Feeder(blocks=14, per=2, shared=(0, 3, 5, 9), r_shared=.012, excitation=.32, hours=192, seed=5),
               LoadFeeder(**alg2_smoke.FEEDER, hidden=alg2_smoke.LOAD))   # the second: a root of 11 children (node
    st = alg1.settings()                                                    # MIQP); the third: an unmetered load
    for f in feeders:
        data = Simulator(f).history()
        model, load = model_of(data)
        a = alg1.algorithm1(data)
        r = identify(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"], st)
        if r["gate"]["load"] != load or (a["load"] is not None) != load:
            raise AssertionError(f"the gate differs (alg1 {a['load'] is not None}, identify {r['gate']['load']})")
        start = r["lines"] if load else r["tree"]          # with the load, its lines over n + 1 leaves
        T = [tuple(C) for C in finish(model, [tuple(g) for g in start], st.node_seconds, end_margin(st),
                                      gamma=st.root_gamma, **off_root(st.root_swap))[0]]   # main_cases.one's end steps
        same = set(canonical(map(tuple, a["lines"]))) == set(canonical(T))
        passes = len([x for x in r["rounds"] if "trees" in x])
        if not same or passes != len(a["passes"]):
            raise AssertionError(f"alg1 {sorted(map(tuple, a['lines']))} ({len(a['passes'])} passes) vs the study's "
                                 f"path {sorted(canonical(T))} ({passes} passes)")
        where = "" if not load else (f", the load's path {a['load']['path']} (true {[list(C) for C in f.source_lines()]}"
                                     f", place gap {a['load']['gap']:.1f})")
        out.append(f"{f.n} meters{' + a load' if load else ''}: same tree ({len(a['lines'])} lines), same {passes} "
                   f"passes, stop '{a['stop']}'{where}")
    return "; ".join(out)


def check_alg2_as_tested():
    import alg2
    import alg2_smoke
    from topo.runs.node_study import Feeder, LoadFeeder
    if not SRC.exists() or not DIAG.exists():
        return "skipped (the repository's ptid/ or experiments/ is not next to this directory)"
    out = []
    for load in (False, True):
        f = LoadFeeder(**alg2_smoke.FEEDER, hidden=alg2_smoke.LOAD) if load else Feeder(**alg2_smoke.FEEDER)
        mine, theirs = alg2_smoke.fingerprint(f), study("smoke", alg2.BUDGET, load)
        rebuilt = theirs.pop("data_rebuilt_same")
        bad = differ(mine, theirs) + ([] if rebuilt else ["the study's data rebuilt from the logged orders is not the "
                                                          "day's own data"])
        if bad:
            raise AssertionError(f"{'with' if load else 'without'} the load: "+"; ".join(bad[:4]))
        out.append(f"{'with' if load else 'without'} the load: the same day ({len(mine['end'])} lines at its end, "
                   f"DUAL took T_{mine['path']}, {sum(1 for o in mine['orders'] if o)} order hours, "
                   f"{mine['cost']:.0f} CNY; the rebuilt data are the day's own)")
    return "; ".join(out)


def check_closed_loop(hours=AM_HOURS):
    import alg2
    if not SRC.exists():
        return "skipped (the repository's ptid/ is not next to this directory)"
    out = []
    for layout, draw in AM_CASES:
        alg2.configure(budget=alg2.BUDGET)
        mine, theirs = closed_loop("topo", layout, draw, hours), study("closed", alg2.BUDGET, (layout, draw, hours))
        bad = differ(mine, theirs)
        if bad:
            raise AssertionError(f"{layout}_{draw}: "+"; ".join(x[:300] for x in bad[:4]))
        orders = [o for o in mine["orders"] if o]
        if not orders:
            raise AssertionError(f"{layout}_{draw}: no order in the first {hours} hours (nothing compared)")
        d = mine["delivery"]
        offered = sum(len(o) for m in mine["menus"] for o in m.values())
        kept = sum(len(g)-1 for k in mine["kept"] for g in k.values())     # at the order hours' budgets
        out.append(f"{layout}_{draw} s{AM_SEED}: the same {hours} hours ({offered} offers in the participants' "
                   f"menus at {sum(map(len, mine['menus']))} participant-hours, {kept} kept by the operator in the "
                   f"order hours, {len(orders)} orders at {sum(map(len, orders))} meters, "
                   f"{sum(mine['committed']):.1f} CNY committed, "
                   f"{sum(x.get('settled', 0.) for x in d):.1f} settled, "
                   f"{sum(x.get('kwh_delivered', 0.) for x in d):.2f} kWh delivered, {len(mine['kappa'])} kappa_R, "
                   f"{sum(map(len, mine['w_R']))} w_R with their p_R; the same data"
                   f"{'' if hours < 24 else ' and the same leader at the end of the day'})")
    return "; ".join(out)


def main():
    quick = "--quick" in sys.argv
    checks = [("same code", check_same_code), ("names", check_names), ("Algorithm 1 settings", check_settings),
              ("Algorithm 2 settings", check_alg2_settings)]
    if "--e2e" in sys.argv:                             # check 9 alone (OF's point 8), from PROP's stored starts
        starts = sys.argv[sys.argv.index("--e2e")+1]
        cases = sys.argv[sys.argv.index("--cases")+1].split(",") if "--cases" in sys.argv else E2E_CASES
        checks = [(f"end to end, 5 + 1 with DUAL ({', '.join(cases)})", lambda: check_e2e(starts, cases))]
    elif "--hours" in sys.argv:                         # check 8 alone, over the first N hours
        hours = int(sys.argv[sys.argv.index("--hours")+1])
        if not 1 <= hours <= 24:
            sys.exit(f"--hours {hours}: give 1 to 24")
        checks = [(f"A and M closed loop ({hours} hours)", lambda: check_closed_loop(hours))]
    elif not quick:
        checks += [("Algorithm 1 as written", check_alg1_as_written), ("Algorithm 2 as tested", check_alg2_as_tested),
                   ("A and M closed loop", check_closed_loop)]
    checks.append(("independent", check_independent))
    failed = skipped = 0
    for name, fn in checks:              # a check that could not run says "skipped": [skip], not [ok] (a code review,
        try:                             # 2026-12-05: a copy without the repository's ptid/ printed four [ok] lines)
            res = fn()
            if str(res).startswith("skipped"):
                skipped += 1
                print(f"[skip] {name}: {res}", flush=True)
            else:
                print(f"[ok]   {name}: {res}", flush=True)
        except Exception as e:
            failed += 1
            print(f"[FAIL] {name}: {e}", flush=True)
    print(f"{len(checks)-failed-skipped} passed, {skipped} skipped, {failed} failed", flush=True)
    sys.exit(1 if failed else 2 if skipped and "--allow-skip" not in sys.argv else 0)


def comparison_threads():
    """Match probe_order_exact before either side imports NumPy, including the standalone parent.

    Changing the environment after BLAS initializes only changes the settings inherited by the child.
    """
    import os
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[name] = "1"


if __name__ == "__main__":
    comparison_threads()
    sys.path.insert(0, str(HERE))
    if "--study" in sys.argv:                          # the study's side, in its own process (`study`)
        print(json.dumps(study_side(*json.loads(sys.argv[sys.argv.index("--study")+1]))))
    else:
        main()
