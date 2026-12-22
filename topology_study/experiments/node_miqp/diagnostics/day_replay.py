"""Paired check of a probing-day version (2026-12-01: does the simplified Algorithm 2 hold up? does a new question
type help?). For each ladder row of ROWS, rerun the first probing day of split K (1: 7 + 1; 2 in an extra_split row:
6 + 1) with the current probe_cert from the row's own start tree (the same data, the same start: only the day
differs), then the end of the day as the ladder does it, and write the row with splits[K]["days"] replaced (and
"replay" set), so ladder_accuracy.py reads old and new files alike. Longest first.

The case's length: the rung's own `hours` (rows since 2026-12-06), else --days (the run's main_cases --days; E4's
5 + 1 rows: 6). A row with neither is refused: until 2026-12-06 the replay always made the 8-day case, so a 5 + 1
row was replayed at hours 168-191 after 7 passive days (e4_x5P, e4_x3P: those replays are invalid).
With ATTACH on, a start without its `undecided` field (rows before 2026-12-06) is missing data: it is not replayed
(until 2026-12-06 it was replayed with no attached line, which reads as ATTACH inactive).

starts (FLEX_MODEL.md section 7; the user, 2026-12-06: "Rebuild each 5+1 start from exactly 120 passive hours"):
Algorithm 1 (node_probe2.refit, as the rung runs it) on the first hours of each row's case before its K probing
days, saved as the rung's start with its `undecided` lines (an empty list when there are none), the hours it used,
and each undecided line's fate as a question at the day's start (probe_cert.ask: asked, held, crossing, duplicate,
out of reach). Its rows replay like any other (their start has the field). ROWS may instead name the cases,
cases:POOL:LAYOUTS:SEEDS:PER_SEED (e.g. cases:test:M1,M2s,M2p,M0:91,92:2, E7's), each run with the registered
budget (12 homes, 2000 / 30000 CNY, 20000 per question) and Algorithm 1's arm X240, without reading any row.

Run from topology_study:
    python -B experiments/node_miqp/diagnostics/day_replay.py ROWS OUT WORKERS [K [FEEDER,...|all [NAME=VALUE,...]]]
        [--days D] [--arm ARM] [--random PLAN:REP | --baseline RULE:PLAN:REP [--basis settled|committed]
        [--fill repair|largest]]
    python -B experiments/node_miqp/diagnostics/day_replay.py starts ROWS OUT WORKERS [K [FEEDER,...|all]] [--days D]
(NAME=VALUE: probe_cert switches for the replay, e.g. STAKES=1; probe.NAME=VALUE for ptid.method.probe, e.g.
probe.RB_MAX=0.1; +SWITCH adds a main_cases probing switch to the row's, e.g. +flat_world, and the row records it;
a replay runs in the "battery" world (D20, 2026-12-18: the M set's batteries carry their charge) unless +menus_world
or +flat_world: a row made before it replays in the corrected world, its own world only with the switch; the replay
prints how many M rows change world and records both, the start's in start_switches and its own in switches)

Phase O (2026-12-14): a sixth field with several arms joined by "+" (cases:dev:L8:81:2:XD+VR+VP+VA) makes each case's
starts for every arm in one job, and arms that differ only in their end steps (identify.END_ONLY) share one search:
the first such arm's identify output, seconds and solves are reused, so their starts differ in the end steps alone
(`search_shared` names the arm searched; `seconds` includes the shared search's). OUT then holds "{arm}", one file
per arm. Every start logs its end steps (`end_trace`) and its solves (`solve_log`). --arm NAME replays the days under
another arm's settings than the start's (the phase O arms Vn from V's starts: they differ only at a day's end); the
row's refit_arm becomes NAME and start_arm keeps the start's.
Phase Q (2026-12-16): --random PLAN:REP replays each day as the budget-matched random baseline (probe_cert.RANDOM):
PLAN holds the proposed day's rows of the same cases (split K), whose order hours and the CNY committed in each set the
plan; REP numbers the repetition (its own random stream). A case without a plan row is not replayed. The split records
random = {rep, plan (the file's name), plan_hours, plan_cny}. With --arm VAL0 the day ends as the frozen method's.
P0 (2026-12-18, D6 and D22; labelled baselines, registered in EXPERIMENTS.md before any row): --baseline RULE:PLAN:REP
replays each day as RAND-H (the proposed day's order hours), RAND-F (as many hours drawn at random, plan_f) or EXC (the
most sum |u|, then the most CNY) with probe_cert.RANDOM = dict(rule, plan, rep, basis): PLAN holds the proposed day's
rows of the same cases (split K), whose order hours and the CNY each settled (--basis committed: committed) set the
plan; REP numbers the repetition from 1 (RAND-H 1-5, RAND-F 1-2, EXC 1). RAND's fill (probe_cert.FILLS): "repair",
registered and the default (each drawn participant's largest eligible offer, then the spend repair, then the fill
again; the main session's A2, 2026-12-18, before any row); --fill largest (the fill alone) only as the labelled spend
comparison, never a reported baseline; EXC has no fill (--fill refused). Every RAND row records its fill (the split's
baseline and the day's targets["baseline"]). A case is not replayed without a single
proposed day of the same start (tree and budget) in the same world (an A plan of "menus" serves "battery"), nor from
a plan row that is itself a NOORD, baseline or random day. The split records baseline = {rule, rep, basis, fill (RAND),
source (the file's name), plan ({hour: CNY}), plan_hours, plan_cny, proposed (the plan day's committed, settled, hours,
homes, kWh, world), seed, mode, exc}; each hour's "baseline" entry its target, carry and spend, and the day's
targets["baseline"] the unspent carry. diagnostics/baseline_ratio.py reads them. The other P0 controls need no flag:
NOORD replays diagnostics/noord_starts.py's copies of the starts (cap_day 0), FQ is FREEZE_QUESTIONS=1 and UW STAKES=0
(NAME=VALUE).
Resuming (OUT already holds rows): a day already in OUT is not replayed again, and OUT must hold only rows of this run
(the same baseline rule, repetition, basis, fill and plan file, or random repetition and plan, and the same NAME=VALUE
and +SWITCH settings); a row of another run in OUT stops the replay before any work (one file per rule and repetition).
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
from pathlib import Path
import sys
import time

from ptid.method import probe
from ptid.method.sets import laminar
from ptid.runs import households, main_cases as mc, node_probe2, probe_cert as P
from ptid.runs.node_study import Simulator, model_of, read_rows, write_row


def added(settings):
    """The main_cases probing switches a replay adds (+SWITCH)."""
    return [x[0][1:] for x in settings if len(x) == 1 and x[0].startswith("+")]


def settings_of(row, settings=()):
    b = row["budget"]
    mc.probe_settings((b["homes"], b["cap_hour"], b["cap_day"], b["value"]),
                      (*(row.get("switches") or ()), *added(settings)),
                      row.get("refit_arm", "D"))     # Algorithm 1 inside the day as the row ran it (E4: X240; until
                                                     # 2026-12-04 the replays always ran arm D, as the stage-0 rows did)
    for x in settings:                          # probe_cert switches for this replay, e.g. STAKES=1
        if len(x) == 2:
            name, value = x
            mod, name = (probe, name[6:]) if name.startswith("probe.") else (P, name)     # or probe.RB_MAX=0.1
            setattr(mod, name, type(getattr(mod, name))(float(value)))


def penalty_of(passive):
    """The P2 study (2026-12-17): the line price's kind (model.PENALTY), its eta hours and eta_s of the passive history."""
    from ptid.method import model as model_module
    h = model_module.ETA_HOURS or len(passive["P"])
    return dict(kind=model_module.PENALTY, eta_hours=model_module.ETA_HOURS,
                eta=model_module.information_ratio(passive["P"][:h], passive["Q"][:h]))


def hours_of(row, k, days):
    """The case's hours: the rung's own (rows since 2026-12-06), else --days; None when neither says."""
    h = row["splits"][str(k)].get("hours")
    return h if h else (24*days if days else None)


def case(row, hours, pf=None):
    """The row's case with `hours`; pf: the data's power factors (main_cases.pf_of), None: make_main's (a new start)."""
    pool, layout, draw, _, seed = row["feeder"].replace("main_edp_", "").split("_")
    f = replace(mc.make_main(layout, int(seed[1:]), int(draw), pool), hours=hours)
    f = f if pf is None else replace(f, pf=pf)
    assert f.name == row["feeder"], (f.name, row["feeder"])
    return f


def plan_of(row, k, basis="committed"):
    """{hour: CNY} of the proposed day's order hours (split k's first day): the CNY each hour committed (basis
    "committed": phase Q's random baseline) or settled ("settled": P0's RAND-H, RAND-F and EXC, D6; the hour's delivery
    log's settled CNY, its committed cost where the world logs no settlement)."""
    assert basis in ("committed", "settled"), basis
    day = row["splits"][str(k)]["days"][0]
    if basis == "committed":
        return {int(e["hour"]): float(e["cost"]) for e in day["hourly"] if e.get("order")}
    return {int(e["hour"]): float((e.get("delivery") or {}).get("settled", e["cost"])) for e in day["hourly"]
            if e.get("order")}


def plan_f(plan, name, rep):
    """RAND-F (P0, D6): the proposed day's hourly amounts on as many hours drawn uniformly from the day's 24 without
    replacement, assigned in a random order (stream probe_cert.baseline_seed(case, rep, 3, 24)); the daily total and the
    set of hourly amounts are the proposed day's."""
    if not plan:
        return {}
    rng = P.baseline_seed(name, rep, 3, 24)
    hours = sorted(int(h) for h in rng.choice(24, size=len(plan), replace=False))
    amounts = [plan[h] for h in sorted(plan)]
    return {h: amounts[j] for h, j in zip(hours, rng.permutation(len(amounts)).tolist())}


def proposed_of(row, k):
    """The proposed day's spend (split k's first day): committed and settled CNY, order hours, the hours."""
    day = row["splits"][str(k)]["days"][0]
    return dict(committed=day["cost"], settled=day["settled"], hours=day["hours"], homes=day["homes"],
                kwh=day["kwh"], kwh_delivered=day.get("kwh_delivered"))


def plan_row_problem(p, k):
    """Why a row cannot be a P0 plan (a proposed day of split k), or None: a NOORD copy (noord true or cap_day 0), a
    baseline's or a random plan's day, or no day."""
    S = p["splits"].get(str(k)) or {}
    if p.get("noord") or (p.get("budget") or {}).get("cap_day") == 0:
        return "the plan row is a NOORD day"
    if "baseline" in S or "random" in S:
        return "the plan row is a baseline's or a random day"
    if not S.get("days"):
        return "no proposed day in the plan row"
    return None


def model_versions(switches):
    """(the microgrids' version, the power cap's version) a day's switches record; the cap's is 1 when not recorded
    (rows before 2026-12-19), the microgrids' None."""
    sw = switches or {}
    return ((sw.get("world") or {}).get("battery_world") or {}).get("version"), (sw.get("cap") or {}).get("version", 1)


def plans_of(rows, plan_rows, k, rule, rep, basis, settings=(), fill=P.FILLS[0]):
    """P0's baselines: ({feeder: dict(rule, rep, basis, fill, plan, proposed)}, {why: [feeders refused]}) for the start
    rows `rows` from the proposed day's rows `plan_rows` (split k): the plan of the same case (plan_of on `basis`;
    RAND-F's hours drawn by plan_f), refused when the case has no proposed day or several, when the plan row is no
    proposed day (plan_row_problem: NOORD, a baseline's or a random day), when that day started from another tree or
    under another budget than the replayed start, or when it ran in another world than the replay (households.kind_of
    of the plan day's switches against main_cases.world_kind of the replay's; the A set's homes are the same in "menus"
    and "battery", so an A plan of either serves both), or, on the M set in "battery", under another version of the
    microgrids or of the power cap than this code's (model_versions; the 2026-12-22 review: only the kind was
    compared, so a version-1 plan would have been replayed at version 2)."""
    by, refused, out = {}, {}, {}
    for p in plan_rows:
        by.setdefault(p["feeder"], []).append(p)
    for r in rows:
        name, mine = r["feeder"], by.get(r["feeder"], [])
        S = r["splits"][str(k)]
        why = "no plan" if not mine else "several plan rows" if len(mine) > 1 else plan_row_problem(mine[0], k)
        if why is None:
            Q = mine[0]["splits"][str(k)]
            layout = name.replace("main_edp_", "").split("_")[1]
            ran, runs = households.kind_of(Q.get("switches")), mc.world_kind((*(r.get("switches") or ()),
                                                                              *added(settings)))
            if [list(C) for C in Q["start"]["tree"]] != [list(C) for C in S["start"]["tree"]]:
                why = "the plan's day starts from another tree"
            elif mine[0].get("budget") != r.get("budget"):
                why = "the plan's day ran under another budget"
            elif ran != runs and (layout.startswith("M") or not {ran, runs} <= {"menus", "battery"}):
                why = "the plan's day ran in another world"
            elif layout.startswith("M") and ran == "battery" and model_versions(Q.get("switches")) != (
                    households.BATTERY_VERSION, P.CAP_VERSION):
                why = "the plan's day ran under another resource-model version"
        if why is not None:
            refused.setdefault(why, []).append(name)
            continue
        plan = plan_of(mine[0], k, basis)
        out[name] = dict(rule=rule, rep=rep, basis=basis, plan=plan_f(plan, name, rep) if rule == "RAND-F" else plan,
                         proposed=dict(proposed_of(mine[0], k), world=ran), **({} if rule == "EXC" else {"fill": fill}))
    return out, refused


def job(row, k, hours, settings=(), arm=None, random=None, baseline=None):
    if arm:                                     # phase O: the day under another arm than the start's
        row = dict(row, refit_arm=arm, start_arm=row.get("refit_arm", "D"))
    settings_of(row, settings)
    P.RANDOM = None if random is None else dict(plan=random["plan"], rep=random["rep"])    # phase Q (None: the day)
    if baseline is not None:                    # P0's RAND-H, RAND-F, EXC (D6, D22)
        P.RANDOM = dict(rule=baseline["rule"], plan=baseline["plan"], rep=baseline["rep"], basis=baseline["basis"],
                        **({"fill": baseline["fill"]} if "fill" in baseline else {}))
    f = case(row, hours, mc.pf_of(row["splits"][str(k)]))  # the start's data (its power factors)
    t0 = time.perf_counter()
    sim = Simulator(f)
    start = f.hours-24*k
    S = row["splits"][str(k)]["start"]       # its undecided lines (rows since 2026-12-06) are attached (P.ATTACH)
    assert "undecided" in S or not P.ATTACH, f"{row['feeder']}: start without undecided lines (missing data)"
    _, _, day = P.probing_day(f, sim, sim.hours(0, start), S["tree"], start, 1,
                              attached=[u["line"] for u in S.get("undecided", [])])
    split = dict(row["splits"][str(k)], days=[day], seconds=time.perf_counter()-t0, switches=P.run_switches(),
                 start_switches=row["splits"][str(k)].get("switches"), hours=f.hours)  # the replay's own switches
    split["penalty"] = penalty_of(sim.hours(0, start))   # the P2 study: eta_s of the passive history
    over = {x[0]: float(x[1]) for x in settings if len(x) == 2}
    if over or added(settings):                 # phase R: the replay's own probe_cert values (m's roles) and switches
        split["overrides"] = dict(over, added=added(settings))
    if random is not None:                      # phase Q: the random baseline's plan and repetition
        split["random"] = dict(rep=random["rep"], plan=random["source"], plan_hours=len(random["plan"]),
                               plan_cny=round(sum(random["plan"].values()), 1))
        P.RANDOM = None
    if baseline is not None:                    # P0: the baseline's rule, plan (its file, hours and CNY) and stream
        split["baseline"] = dict(rule=baseline["rule"], rep=baseline["rep"], basis=baseline["basis"],
                                 **({"fill": baseline["fill"]} if "fill" in baseline else {}), source=baseline["source"],
                                 plan={str(h): c for h, c in sorted(baseline["plan"].items())},
                                 plan_hours=len(baseline["plan"]), plan_cny=float(sum(baseline["plan"].values())),
                                 proposed=baseline["proposed"], seed=P.BASELINE_SEED,
                                 mode=P.BASELINE_MODES.get(baseline["rule"]),
                                 exc=dict(tol_kw=P.EXC_TOL_KW, gap_cny=P.EXC_GAP_CNY, solver_tol=P.SOLVER_TOL,
                                          cuts=P.EXC_CUTS, seconds=P.ORDER_SECONDS)
                                 if baseline["rule"] == "EXC" else None)
        P.RANDOM = None
    return dict(row, splits={str(k): split}, switches=[*(row.get("switches") or ()), *added(settings)],
                replay=f"probing day of split {k} with probe_cert as of this run (one-edit "
                                                    f"rivals, new lines {P.NEW_LINES}, steady {P.STEADY}, stakes "
                                                    f"{P.STAKES}, attach {P.ATTACH}, world {households.WORLD}) from "
                                                    f"the logged start")


def start_job(row, k, hours, search=None, shared=None):
    """The rung's start rebuilt from the passive hours before its K days (split_rung's first step), with its
    undecided lines and their fates as questions at the day's start. search, shared: phase O's shared search (the
    output of an earlier refit on this case, and the arm that ran it)."""
    from ptid.method import solvelog
    settings_of(row)
    f = case(row, hours)
    t0 = time.perf_counter()
    sim = Simulator(f)
    start = f.hours-24*k
    data = sim.hours(0, start)
    undecided = []
    solvelog.LOG.clear()
    solvelog.STAGE[:] = ["other", None]
    tree, model, moves, _ = node_probe2.refit(data, P.SECONDS, undecided=undecided, search=search)
    end_trace = dict(node_probe2.LAST_REFIT)
    with solvelog.stage("certificate"):         # phase O (logging only): the certificate's solves apart
        S = dict(**P.outcome(model, tree, f, P.SECONDS), moves=moves, undecided=P.rises(undecided), hours=start,
                 end_trace=end_trace, search_shared=shared)
    m, load = model_of(data)                            # the day's start as probe_day makes it
    if not load and any(max(C) >= m.n for C in tree):
        m, _ = model_of(data, load=True)
    fates = []
    up = households.world(f, sim, start).rating()[0]
    with solvelog.stage("questions"):
        trees = P.ask(m, node_probe2.on_leaves(tree, m), P.SECONDS, up=up, attached=[C for C, _ in undecided],
                      status=fates)
    S["solve_log"] = list(solvelog.LOG)         # the start's solves: search (shared or not), end steps, certificate
    S["attached_status"] = fates
    S["questions"] = len(trees)-1
    S["penalty"] = penalty_of(data)              # the P2 study: the line price's kind and eta_s
    split = dict(start=S, days=[], switches=P.run_switches(), hours=f.hours, pf=list(f.pf),
                 seconds=time.perf_counter()-t0+(search[1] if search is not None else 0.))
    old = row["splits"][str(k)]["start"]
    keep = dict(old_start=dict(tree=old["tree"], found=old.get("found"), certified=old.get("certified")))         if old.get("tree") else {}
    return dict(row, splits={str(k): split}, **keep,
                replay=f"start of split {k} rebuilt from the first {start} passive hours (day_replay.py starts)")


def start_multi(row, k, hours, arms):
    """Phase O: the starts of several arms on one case in a row; arms that differ only in identify.END_ONLY share the
    first one's search. Returns one row per arm, in the order of `arms`."""
    from dataclasses import asdict
    from ptid.method.identify import END_ONLY
    searches, rows = {}, []
    for a in arms:
        r = dict(row, refit_arm=a)
        settings_of(r)                          # node_probe2.ST = arm a's settings (start_job sets them again)
        key = tuple((n, v) for n, v in sorted(asdict(node_probe2.ST).items()) if n not in END_ONLY)
        got = searches.get(key)
        rows.append(start_job(r, k, hours, *((None, None) if got is None else (got[1], got[0]))))
        if got is None:
            searches[key] = (a, tuple(node_probe2.LAST_SEARCH))
    return rows


def case_rows(spec, k):
    """Stub rows for cases:POOL:LAYOUTS:SEEDS:PER_SEED[:ARM]: the registered budget and arm (X240; ARM: Algorithm 1's
    arm in the start and the day, e.g. XSF of phase L; as the study branch's day_replay since 2026-12-08), no logged
    start."""
    _, pool, layouts, seeds, per_seed, *arm = spec.split(":")
    return [dict(feeder=f.name, budget=dict(homes=12., cap_hour=2000., cap_day=30000., value=20000.),
                 refit_arm=arm[0] if arm else "X240", switches=[], splits={str(k): dict(start={})})
            for f in mc.main_instances([int(s) for s in seeds.split(",")], layouts.split(","), int(per_seed), pool)]


BASELINES = {"RAND-H": 5, "RAND-F": 2, "EXC": 1}   # P0's baselines and their registered repetitions (1, 2, ...)


def reps_of(rule):
    """The registered repetitions of a P0 baseline (numbered from 1: RAND-H 1-5, RAND-F 1-2, EXC 1)."""
    return list(range(1, BASELINES[rule]+1))


def baseline_arg(text):
    """--baseline RULE:PLAN:REP (P0): (rule, the plan rows' file, repetition); PLAN may hold ':' (C:/...)."""
    rule, rest = text.split(":", 1)
    plan_file, rep = rest.rsplit(":", 1)
    assert rule in BASELINES, f"--baseline: unknown rule {rule!r} (one of {', '.join(BASELINES)})"
    assert int(rep) in reps_of(rule), f"--baseline {rule}: repetition {rep} not in {reps_of(rule)}"
    return rule, plan_file, int(rep)


def run_of(S):
    """What makes a day row's run (the resume check): its baseline (rule, rep, basis, fill, plan file), its random plan
    (rep, plan file) and its NAME=VALUE and +SWITCH settings, from its split S."""
    b, q, over = S.get("baseline"), S.get("random"), dict(S.get("overrides") or {})
    added_ = list(over.pop("added", []))
    return (None if b is None else (b["rule"], b["rep"], b["basis"], b.get("fill"), b["source"]),
            None if q is None else (q["rep"], q["plan"]), {x: float(v) for x, v in over.items()}, added_)


def main(argv):
    days, arm, random, baseline, basis, fill = 0, None, None, None, "settled", None
    if "--random" in argv:                      # phase Q: PLAN:REP, the budget-matched random baseline
        i = argv.index("--random")
        plan_file, rep = argv[i+1].rsplit(":", 1)
        random, argv = (plan_file, int(rep)), argv[:i]+argv[i+2:]
    if "--baseline" in argv:                    # P0: RULE:PLAN:REP, RAND-H, RAND-F or EXC (D6, D22)
        i = argv.index("--baseline")
        baseline, argv = baseline_arg(argv[i+1]), argv[:i]+argv[i+2:]
    if "--basis" in argv:                       # P0: the plan's and the carry's spend, settled (default) or committed
        i = argv.index("--basis")
        basis, argv = argv[i+1], argv[:i]+argv[i+2:]
        assert basis in ("settled", "committed"), f"--basis {basis}"
        assert baseline is not None, "--basis is P0's baselines' (with --baseline)"
    if "--fill" in argv:                        # P0: RAND's fill, "repair" (registered, the default) or "largest" (the
                                                # labelled spend comparison)
        i = argv.index("--fill")
        fill, argv = argv[i+1], argv[:i]+argv[i+2:]
        assert fill in P.FILLS, f"--fill {fill} (one of {', '.join(P.FILLS)})"
        assert baseline is not None and baseline[0] != "EXC", "--fill is RAND-H's and RAND-F's (with --baseline)"
    if baseline is not None and baseline[0] != "EXC":
        fill = fill or P.FILLS[0]               # the registered fill, "repair"
    assert random is None or baseline is None, "--random (phase Q) and --baseline (P0) are separate runs"
    if "--days" in argv:
        i = argv.index("--days")
        days, argv = int(argv[i+1]), argv[:i]+argv[i+2:]
    if "--arm" in argv:                         # phase O: the days under this arm (the start's own by default)
        i = argv.index("--arm")
        arm, argv = argv[i+1], argv[:i]+argv[i+2:]
        node_probe2.ST = mc.arm_settings(mc.limits(mc.PROBE_LIMITS))[arm]      # an unknown arm fails here, at once
    starts = argv[0] == "starts"
    argv = argv[1:] if starts else argv
    rows_file, out, workers = argv[0], argv[1], int(argv[2])
    k = int(argv[3]) if len(argv) > 3 else 1
    only = argv[4].split(",") if len(argv) > 4 and argv[4] != "all" else None
    settings = [x.split("=") for x in argv[5].split(",")] if len(argv) > 5 else []
    source = case_rows(rows_file, k) if rows_file.startswith("cases:") else read_rows(rows_file)
    assert starts or not rows_file.startswith("cases:"), "cases: names starts only (a replay needs logged starts)"
    if settings:                                # the switches as the replay will run them (ATTACH=0 and the like)
        settings_of(source[0], settings)
    multi = [x for x in (source[0].get("refit_arm") or "").split("+")] if starts and source and \
        "+" in (source[0].get("refit_arm") or "") else None
    if multi:                                   # phase O: one file per arm; a case is done when every file has it
        assert "{arm}" in out, "several arms: OUT must hold {arm}"
        had = {a: {r["feeder"] for r in read_rows(out.format(arm=a))} for a in multi}
        done = set.intersection(*had.values())
    else:
        assert not starts or "{arm}" not in out
        had = read_rows(out)
        done = {r["feeder"] for r in had}
        if not starts:                          # a resumed OUT holds only this run's days (the P0 review, A4)
            mine = (None if baseline is None else (baseline[0], baseline[2], basis, fill, Path(baseline[1]).name),
                    None if random is None else (random[1], Path(random[0]).name),
                    {x[0]: float(x[1]) for x in settings if len(x) == 2}, added(settings))
            other = [r["feeder"] for r in had if run_of(r["splits"].get(str(k)) or {}) != mine]
            if other:
                raise SystemExit(f"{out} holds {len(other)} rows of another run (e.g. {other[0]}: "
                                 f"{run_of(next(r for r in had if r['feeder'] == other[0])['splits'].get(str(k)) or {})}"
                                 f", this run {mine}); give each rule, repetition and setting its own OUT")
    rows = [r for r in source if r["feeder"] not in done and str(k) in r["splits"]
            and (only is None or any(x in r["feeder"] for x in only))]
    unknown = [r["feeder"] for r in rows if hours_of(r, k, days) is None]
    if unknown:
        raise SystemExit(f"the case's length is not in the rows: give --days ({', '.join(unknown[:3])} ...)")
    if not starts:
        crossing = [r["feeder"] for r in rows if not laminar(r["splits"][str(k)]["start"]["tree"])]
        if crossing:                            # a start tree made before 79ba0b8 can cross: no network, so its day
            print("abandoned (crossing start tree):", ", ".join(crossing), flush=True)  # and questions are not replayed
            rows = [r for r in rows if r["feeder"] not in crossing]
        missing = [r["feeder"] for r in rows if P.ATTACH and "undecided" not in r["splits"][str(k)]["start"]]
        if missing:                             # ATTACH on, the start's undecided lines not recorded: missing data
            print("missing data (start without undecided lines; rebuild it with `starts`):", ", ".join(missing),
                  flush=True)
            rows = [r for r in rows if r["feeder"] not in missing]
    plans = {}
    if random is not None:                      # phase Q: each case's plan from the proposed day's row
        assert not starts, "--random replays days, not starts"
        plans = {r["feeder"]: plan_of(r, k) for r in read_rows(random[0])}
        missing = [r["feeder"] for r in rows if r["feeder"] not in plans]
        if missing:
            print("no plan (not replayed):", ", ".join(missing), flush=True)
            rows = [r for r in rows if r["feeder"] in plans]
    rnd = lambda r: None if random is None else dict(plan=plans[r["feeder"]], rep=random[1],
                                                       source=Path(random[0]).name)
    bases = {}
    if baseline is not None:                    # P0: each case's plan from the proposed day's row of the same case,
        rule, plan_file, rep = baseline         # its start and its world
        assert not starts, "--baseline replays days, not starts"
        bases, refused = plans_of(rows, read_rows(plan_file), k, rule, rep, basis, settings, fill or P.FILLS[0])
        for why, names in refused.items():
            print(f"{why} (not replayed):", ", ".join(names), flush=True)
            rows = [r for r in rows if r["feeder"] not in names]
        empty = [r["feeder"] for r in rows if not bases[r["feeder"]]["plan"]]
        if empty:                               # replayed (a day with no order), left out of the spend ratios
            print("the proposed day ordered nothing (an empty plan):", ", ".join(empty), flush=True)
        for b in bases.values():
            b["source"] = Path(plan_file).name
    bas = lambda r: bases.get(r["feeder"])
    rows.sort(key=lambda r: -int(r["feeder"].split("_n")[1].split("_")[0]))
    print(f"{len(rows)} {'starts to rebuild' if starts else 'days to replay'} (split {k}) -> {out}", flush=True)
    if not starts:                              # D20 (the review of 4538c48, F7): an M row of another world replays in
        moved = world_changes(rows, k, settings)    # this run's world; say so (the A set's homes are the same)
        for (old, new), names in sorted(moved.items()):
            print(f"world: {len(names)} M rows ran in {old!r} and replay in {new!r} (e.g. {names[0]})", flush=True)
    with ProcessPoolExecutor(workers) as pool:
        jobs = [pool.submit(start_multi, r, k, hours_of(r, k, days), multi) if multi else
                pool.submit(start_job, r, k, hours_of(r, k, days)) if starts else
                pool.submit(job, r, k, hours_of(r, k, days), settings, arm, rnd(r), bas(r)) for r in rows]
        for job_ in as_completed(jobs):
            res = job_.result()
            for r in res if multi else [res]:
                if multi:                       # each arm's start in its own file (once: a resumed case keeps a
                    if r["feeder"] not in had[r["refit_arm"]]:      # file's earlier row)
                        write_row(Path(out.format(arm=r["refit_arm"])), r)
                    print(f"[{r['refit_arm']}] ", end="")
                else:
                    write_row(Path(out), r)
                report(r, k, starts)


def world_changes(rows, k, settings=()):
    """{(the world a row's rung ran in, the world its replay runs in): [M feeders]} for the M rows whose world changes
    (households.kind_of of the rung's switches; main_cases.world_kind of the row's switches and the replay's +SWITCHes)."""
    out = {}
    for r in rows:
        layout = r["feeder"].replace("main_edp_", "").split("_")[1]
        old = households.kind_of(r["splits"][str(k)].get("switches"))
        new = mc.world_kind((*(r.get("switches") or ()), *added(settings)))
        if layout.startswith("M") and old != new:
            out.setdefault((old, new), []).append(r["feeder"])
    return out


def report(r, k, starts):
    """A finished row's log line."""
    S = r["splits"][str(k)]
    if starts:
        s = S["start"]
        print(f"{r['feeder']}: {s['hours']} h, found {s['found']} certified {sum(map(bool, s['certified']))}, "
              f"undecided {[u['line'] for u in s['undecided']]} -> {s['attached_status']}, "
              f"{S['seconds']/60:.0f} min", flush=True)
        return
    d = S["days"][0]
    b = S.get("baseline")
    print(f"{r['feeder']}: found {d['found']} certified {d['certified']} wrong {d['wrong']} "
          f"{d['cost']:.0f} CNY, asks {d['targets'].get('asks')}, {S['seconds']/60:.0f} min"
          + (f", random rep {S['random']['rep']}, plan {S['random']['plan_cny']:.0f} CNY" if "random" in S else "")
          + (f", {b['rule']} rep {b['rep']}{' fill '+b['fill'] if b.get('fill') else ''}: target {b['plan_cny']:.1f} "
             f"({b['basis']}), committed {d['cost']:.1f}, "
             f"settled {d['settled']:.1f}, unspent {d['targets']['baseline']['unspent']:.1f} CNY" if b else ""),
          flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
