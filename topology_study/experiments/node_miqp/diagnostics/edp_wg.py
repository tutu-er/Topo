"""P0 (D14, track C): the retained EDP feeders through WG's pipeline (8 + 0, 6 + 0, the 5 + 0 starts, the probing day,
DUAL, NOORD, the checks), with no edit to any E15 file (ext_spec 1.4 option (b): runtime registration).

What it does (`install`, in the main process and, through the pools' initializer, in every worker):
  1. registers the three E15 layouts the code branch lacks, with exactly the notes branch's values (edp_feeder
     3ac2c7d, feeder_case a552278): edp_feeder.FEEDERS "37_4", "48_3", "48_4" and feeder_case.LAYOUTS F36, F100, F101;
     a key that exists with another value, or any hold-out feeder among the feeders or layouts, stops it; the
     edp_feeder caches are cleared after the update;
  2. guards feeder_case.make_feeder: only the eight allowed layouts (EDP_LAYOUTS), never a hold-out feeder (HOLD_OUT:
     the seven unused non-Stage-M feeders of e15_feeder_screen.csv, reserved by D14), never a seed above 92; the
     refusal comes before any case is built;
  3. routes main_cases.make_main: a layout "F..." (a name main_edp_feeder_F..._<draw>_n<n>_s<seed>) goes to the guarded
     make_feeder, every other layout to the original make_main, unchanged. day_replay.case, probed_baselines.case
     (and so participants_check.case and leader_fixed's case lookups), wrong_cert_check.feeder and battery_replay.case
     all look make_main up at call time, so each of them builds F cases through this one factory and keeps its own
     checks (day_replay's name assertion, wrong_cert_check's feeder-record comparison) unchanged.
Not at import: importing this module changes nothing (tests, builder_tol.py call install() themselves).
The command line runs a script's own main in this process with install() done and the script's ProcessPoolExecutor
given install as its initializer (spawned workers, Windows; forked workers on the server inherit the patch anyway).
Before a step runs, its preflight (D10): the EDP assertions here (allowed layouts, no hold-out, seeds: 81 for EDP
layouts (D14), never above 92; the feeder records of the 16 cases equal E15's, RECORDS), the command's own checks
(`command_checks`: the starts' arm WG; the day's overrides exactly START_CLIMB=0,SWITCH_CLIMB=0 with --arm VAL0 on WG's
starts; DUAL with --dual --arms D --loop-arm WG --certs, and decision 9's --whole-tree --audit where leader_fixed has
them; the rows' kind, proposed or NOORD (noord_starts.py's copies: noord true, cap_day 0), read from the input rows,
never from a step's output) and the settings assertions: diagnostics/preflight.py settings (track B's common
preflight, run in a subprocess through this wrapper, with --step, --passive-days, --seeds, --layouts (the EDP ones),
--arms (x + 0), --overrides (the day), --kind (day, end), --start-arm, --commit) when that file exists, else this
module's minimal ones (`own_settings`: PTID_PENALTY p2, eta unset at x + 0 and 24 x passive days elsewhere, seeds,
WG as registered, the arms known, the day module's Climb defaults, Gurobi 13.0.0, the commit if given).

Run from topology_study (PYTHONPATH=.):
    python -B experiments/node_miqp/diagnostics/edp_wg.py [--passive-days X] [--commit C] [--no-preflight] COMMAND ...
  cases [--data] [--seeds 81] [--per-seed 2] [--layouts L,...]   build the EDP cases through the factory and through
                     main_cases' instances (no identification), check them against RECORDS; --data also simulates each
                     case's 8 days (shape and md5 of P, Q, Y, V0sq)
  records ROWS ...   the feeder-record digests of E15 rows against RECORDS (an audit; the E15 rows are on the notes
                     branch: e15_3ph_81.jsonl, e15_more_81.jsonl; a name's last row counts, so leave out
                     e15_ieee_81.jsonl: its FIEEE rows are the older single-phase ones, no three_phase, d2d7883)
  preflight STEP     the step's assertions alone (STEP: x0, start, day, end, transfer; with --passive-days X)
  mc ARGS            ptid/runs/main_cases.py ARGS (x0 when ARGS start with run; X = its --days, required)
  day ARGS           day_replay.py ARGS (starts: start, X = --days - K; a replay: day, X from the rows' hours)
  dual ARGS          leader_fixed.py ARGS (end, X from the rows)
  wrong ARGS         wrong_cert_check.py ARGS (x + 0 rows: x0; probing rows: end)
  probed ARGS        probed_baselines.py ARGS (transfer)
  participants ARGS  participants_check.py ARGS (no settings step)
  dual-check END.json [--expect N]   after DUAL: every record ok_a with err_new <= 0.01 (ext_spec 1.6)
  run [--step S] SCRIPT ARGS         another diagnostics script in this process (track A's noord_starts.py and
                     noord_check.py; SCRIPT relative to diagnostics/ unless a path); a step only with --step
--passive-days X overrides the derived X (a mismatch with a derivable one stops the step).

The P1.4 chain (D14, decision 7; PTID_PENALTY=p2 throughout; W = this script, O = the run folder, @W@ workers):
    EDP=F397,F34,F95,F83,F36,F100,F101,FIEEE; B="--limits mid --budget 12,2000,30000,20000"
    (PTID_ETA_HOURS unset)  W mc run --loads edp --layouts $EDP --per-seed 2 $B --days 8 --seeds 81 --arms WG,SB
                                --out O/edp_d8_s81.jsonl --workers @W@   (and --days 6 -> edp_d6_s81.jsonl)
    (PTID_ETA_HOURS=120)    W day starts cases:dev:$EDP:81:2:WG O/edp_starts_WG_s81.jsonl @W@ 1 all --days 6
                            W day O/edp_starts_WG_s81.jsonl O/edp_x5_WG_s81.jsonl @W@ 1 all
                                START_CLIMB=0,SWITCH_CLIMB=0 --arm VAL0
                            W participants O/edp_x5_WG_s81.jsonl --expect 16
                            W dual O/edp_end_WG_s81.json O/edp_x5_WG_s81.jsonl --dual --arms D --loop-arm WG --certs
                                --whole-tree --audit --workers @W@;  W dual-check O/edp_end_WG_s81.json --expect 16
    NOORD (same starts):    W run noord_starts.py O/edp_starts_WG_s81.jsonl O/edp_starts_WGnoord_s81.jsonl
                            W day O/edp_starts_WGnoord_s81.jsonl O/edp_x5_WGnoord_s81.jsonl @W@ 1 all
                                START_CLIMB=0,SWITCH_CLIMB=0 --arm VAL0
                            W run noord_check.py O/edp_x5_WGnoord_s81.jsonl --expect 16
                            W participants O/edp_x5_WGnoord_s81.jsonl --expect 16 --no-orders
                            W dual O/edp_end_WGnoord_s81.json O/edp_x5_WGnoord_s81.jsonl (as above)
    certificates:           W wrong O/edp_d8_s81.jsonl --workers @W@ (d6 apart: one length per call);
                            (PTID_ETA_HOURS=120) W wrong O/edp_x5_WG_s81.jsonl --workers @W@ (and the NOORD x5)
"""
from __future__ import annotations

import functools
import hashlib
import importlib
import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent                 # experiments/node_miqp/diagnostics
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

# the eight layouts D14 runs (seed 81, two draws each): the four of feeder_case at c37c1b0, the three of the notes
# branch's feeder_case (a552278), FIEEE
EDP_LAYOUTS = {"F397": "39_7", "F34": "37_1", "F95": "47_1", "F83": "45_1", "F36": "37_4", "F100": "48_3",
               "F101": "48_4", "FIEEE": "ieee"}
NEW_FEEDERS = {"37_4": dict(pcc="37", head="37_4"),    # TD006563 feeder36 (edp_feeder 3ac2c7d)
               "48_3": dict(pcc="48", head="48_3"),    # TD402085 feeder100
               "48_4": dict(pcc="48", head="48_4")}    # TD402085 feeder101
NEW_LAYOUTS = {"F36": "37_4", "F100": "48_3", "F101": "48_4"}
# D14's reserved hold-out: the seven never-used non-Stage-M feeders with 40-80 customers and a cabinet line
# (e15_feeder_screen.csv; PAPER_PLAN_2026-12-18 row N23): dataset feeder -> edp_feeder head
HOLD_OUT = {"feeder35": "37_3", "feeder48": "39_1", "feeder88": "45_8", "feeder108": "49_8", "feeder120": "51_4",
            "feeder126": "52_6", "feeder130": "53_2"}
HOLD_OUT_LAYOUTS = {"F"+k[len("feeder"):] for k in HOLD_OUT}  # their names in E15's scheme (F34 = feeder34): F35, ...
EDP_SEEDS = (81,)                                      # D14: seed 81 only
MAX_SEED = 92                                          # 93, 94 and above: never built here
PER_SEED = 2
RECORD_FIELDS = ("kids", "roots", "drop", "start", "profiles", "pool", "feeder", "n", "label",       # ext_spec 1.4(b)
                 "three_phase", "seed", "scale", "hours", "name")                                       # and these
# (n, start, md5 of the record fields (canonical JSON, `digest`)) of each case's feeder record in E15's X240 rows
# (notes branch: e15_3ph_81.jsonl, md5 17ab5a00, at 4e0205a for F397, F34, F95, F83, FIEEE; e15_more_81.jsonl, md5
# 16d02410, at 800f6af for F36, F100, F101); `records` recomputes them from the rows, `cases` from the factory (all 16
# equal on 2026-12-18 at c37c1b0 + this file). E15's every-load-three-phase rows (4e0205a), as make_feeder builds the
# cases now (three_phase True); e15_ieee_81.jsonl (d2d7883) holds FIEEE's earlier single-phase rows, which differ
RECORDS = {
    "main_edp_feeder_F397_0_n68_s81": (68, 144, "21f822ec1deb55fe7ea1d0e993b52a3d"),
    "main_edp_feeder_F397_1_n68_s81": (68, 120, "6bcfd9421c41f4174c98c6fdabf88fe5"),
    "main_edp_feeder_F34_0_n78_s81": (78, 216, "0c478971af64e2900e354bae83c93ba3"),
    "main_edp_feeder_F34_1_n78_s81": (78, 24, "c894f496f2617c25e435eddd048d430d"),
    "main_edp_feeder_F95_0_n74_s81": (74, 0, "dc1d9f1dc8b27cd592fb56d885a1c862"),
    "main_edp_feeder_F95_1_n74_s81": (74, 216, "4ac948b2b190953641bebe9aef581d05"),
    "main_edp_feeder_F83_0_n51_s81": (51, 0, "0ce79da24b63805fddbefa9ec2a56c62"),
    "main_edp_feeder_F83_1_n51_s81": (51, 48, "8d45664dba2e10470b80101d2ec88fce"),
    "main_edp_feeder_F36_0_n52_s81": (52, 192, "f1a282f1d27a4048b112f49c8ce8e84b"),
    "main_edp_feeder_F36_1_n52_s81": (52, 144, "0015e59087a3fc0c6ae3d47c6bf566ca"),
    "main_edp_feeder_F100_0_n49_s81": (49, 144, "69f39003cded3217262d8ce81dedd84c"),
    "main_edp_feeder_F100_1_n49_s81": (49, 192, "981e9cbdaca800877419c8cae105301f"),
    "main_edp_feeder_F101_0_n50_s81": (50, 24, "cf75739c187bbc976171e39aa5734c1e"),
    "main_edp_feeder_F101_1_n50_s81": (50, 192, "eecb5f22a00fda9a025352d63dba2910"),
    "main_edp_feeder_FIEEE_0_n55_s81": (55, 240, "40a03940637fc6da5c5035ffb9d4faba"),
    "main_edp_feeder_FIEEE_1_n55_s81": (55, 48, "e1aecb03f2dbd4845a72317dbda68c30")}
RECORDS_HOURS = 192                                    # E15's rows: 8 days
D3 = {"START_CLIMB": 0., "SWITCH_CLIMB": 0.}            # the probing day's overrides (D3): the intraday Climb off
STEPS = ("x0", "start", "day", "end", "transfer")
PREFLIGHT = HERE/"preflight.py"                        # track B's common preflight (D10), when present


class Refused(SystemExit):
    """A refused case or step: the process exits (status 1) with the reason."""

    def __init__(self, why):
        super().__init__(f"EDP WRAPPER REFUSED: {why}")


# ------------------------------------------------------------------ names
def parse(name):
    """(pool, layout, draw, seed) of a case name, as the scripts parse it (main_edp_<pool>_<layout>_<draw>_n<n>_s<seed>;
    the EDP feeders' pool part is "feeder")."""
    parts = name.replace("main_edp_", "").split("_")
    if len(parts) != 5 or not parts[4].startswith("s"):
        raise ValueError(f"not a main-case name: {name}")
    pool, layout, draw, _, seed = parts
    return pool, layout, int(draw), int(seed[1:])


def edp_names(layouts=tuple(EDP_LAYOUTS), seeds=EDP_SEEDS, per_seed=PER_SEED):
    """The names of the EDP cases (the factory builds them)."""
    return [edp_case(f"main_edp_feeder_{x}_{i}_n0_s{s}", check_name=False).name
            for s in seeds for x in layouts for i in range(per_seed)]


def check_case(layout, seed):
    """The factory's guard: an allowed EDP layout (never a hold-out feeder) and a seed of at most 92."""
    if int(seed) > MAX_SEED:
        raise Refused(f"seed {seed}: no case with a seed above {MAX_SEED} is built")
    if layout.startswith("F"):
        from ptid.runs import feeder_case as FC
        head = FC.LAYOUTS.get(layout, EDP_LAYOUTS.get(layout))
        if layout not in EDP_LAYOUTS:
            if head in HOLD_OUT.values() or layout in HOLD_OUT_LAYOUTS or layout.lower() in HOLD_OUT:
                raise Refused(f"{layout} is a reserved hold-out feeder (D14)")
            raise Refused(f"{layout} is not one of the allowed EDP layouts {sorted(EDP_LAYOUTS)}")
        if head != EDP_LAYOUTS[layout]:
            raise Refused(f"{layout} maps to {head}, not {EDP_LAYOUTS[layout]}")


# ------------------------------------------------------------------ the registration and the factory
def register():
    """Option (b): the notes branch's three layouts, checked; idempotent (equal values are accepted)."""
    from ptid.cases import edp_feeder as E
    from ptid.runs import feeder_case as FC
    held = set(HOLD_OUT.values())
    bad = sorted(held & set(E.FEEDERS)) + sorted(k for k, v in FC.LAYOUTS.items() if v in held)
    if bad:
        raise Refused(f"hold-out feeders registered: {bad}")
    for table, new in ((E.FEEDERS, NEW_FEEDERS), (FC.LAYOUTS, NEW_LAYOUTS)):
        for k, v in new.items():
            if k in table and table[k] != v:
                raise Refused(f"{k} exists with another value: {table[k]} (registration: {v})")
    for k, v in NEW_FEEDERS.items():
        E.FEEDERS.setdefault(k, dict(v))
    for k, v in NEW_LAYOUTS.items():
        FC.LAYOUTS.setdefault(k, v)
    for fn in (E.spec, E.tree, E.customers, E.profiles, FC.structure):
        fn.cache_clear()
    assert all(FC.LAYOUTS.get(k) == v for k, v in EDP_LAYOUTS.items()), FC.LAYOUTS
    assert all(v in E.FEEDERS for v in EDP_LAYOUTS.values()), sorted(E.FEEDERS)


def install():
    """Register, guard make_feeder and route make_main (once per process; the pools' initializer)."""
    from ptid.runs import feeder_case as FC, main_cases as mc
    if getattr(mc, "_edp_wg", None):
        return
    register()
    make_main, make_feeder = mc.make_main, FC.make_feeder

    def guarded_feeder(layout, seed, index=0, scale=mc.LOAD_SCALE):
        check_case(layout, seed)
        return make_feeder(layout, seed, index, scale)

    def routed_main(layout, seed, index=0, pool="dev", scale=mc.LOAD_SCALE):
        check_case(layout, seed)
        if layout.startswith("F"):
            return FC.make_feeder(layout, seed, index, scale)
        return make_main(layout, seed, index, pool, scale)
    guarded_feeder.__wrapped__, routed_main.__wrapped__ = make_feeder, make_main
    FC.make_feeder, mc.make_main = guarded_feeder, routed_main
    mc._edp_wg = dict(make_main=make_main, make_feeder=make_feeder)


def uninstall():
    """Restore make_main and make_feeder (tests); the registered layouts stay (they are plain data)."""
    from ptid.runs import feeder_case as FC, main_cases as mc
    saved = getattr(mc, "_edp_wg", None)
    if saved:
        mc.make_main, FC.make_feeder = saved["make_main"], saved["make_feeder"]
        mc._edp_wg = None


def edp_case(name, hours=None, pf=None, check_name=True):
    """The case of a name: an F layout from feeder_case.make_feeder (registered and guarded), any other from the
    original make_main, unchanged; `hours` replaced when given, pf only when not None; the name asserted."""
    from dataclasses import replace
    from ptid.runs import feeder_case as FC, main_cases as mc
    install()
    pool, layout, draw, seed = parse(name)
    check_case(layout, seed)
    f = FC.make_feeder(layout, seed, draw) if layout.startswith("F") else mc._edp_wg["make_main"](layout, seed, draw,
                                                                                                    pool)
    if hours is not None and hours != f.hours:
        f = replace(f, hours=hours)
    f = f if pf is None else replace(f, pf=pf)
    if check_name:
        assert f.name == name, (f.name, name)
    return f


def initializer():
    """install, as a reference spawned workers can import (this module by its name)."""
    return importlib.import_module("edp_wg").install


def pools(*modules):
    """Each module's ProcessPoolExecutor with install as its workers' initializer."""
    from concurrent.futures import ProcessPoolExecutor
    init = initializer()
    for m in modules:
        if getattr(m, "ProcessPoolExecutor", None) is ProcessPoolExecutor:
            m.ProcessPoolExecutor = functools.partial(ProcessPoolExecutor, initializer=init)


# ------------------------------------------------------------------ the feeder records
def digest(fd):
    """md5 of a feeder record's RECORD_FIELDS (a row's `feeder` or node_study.feeder_dict of a case), canonical JSON."""
    sub = {k: fd.get(k) for k in RECORD_FIELDS}
    text = json.dumps(json.loads(json.dumps(sub, default=list)), sort_keys=True)
    return hashlib.md5(text.encode()).hexdigest()


def case_digest(f):
    from ptid.runs.node_study import feeder_dict
    return digest(feeder_dict(f))


def check_records(names=None):
    """Every named EDP case (default: the 16) rebuilds to E15's feeder record (RECORDS); returns {name: digest}."""
    names = list(names or RECORDS)
    missing = [x for x in names if x not in RECORDS]
    if missing:
        raise Refused(f"no E15 feeder record for {missing}")
    got = {x: case_digest(edp_case(x)) for x in names}
    bad = {x: (got[x], RECORDS[x][2]) for x in names if got[x] != RECORDS[x][2]}
    if bad:
        raise Refused(f"rebuilt feeders differ from E15's records: {bad}")
    return got


# ------------------------------------------------------------------ the steps (D10)
def rows_of(path):
    with open(path, encoding="utf-8") as fh:
        return [json.loads(x) for x in fh if x.strip()]


def name_of(r):
    return r["feeder"]["name"] if isinstance(r["feeder"], dict) else r["feeder"]


def opt(args, flag, default=None):
    """The value after `flag` in args (argparse's --flag V or --flag=V), else default."""
    for i, a in enumerate(args):
        if a == flag and i+1 < len(args):
            return args[i+1]
        if a.startswith(flag+"="):
            return a[len(flag)+1:]
    return default


def row_files(args, outputs=("--out", "--rows-out")):
    """The existing .jsonl files among args, not the values of the output flags."""
    skip = {opt(args, flag) for flag in outputs} - {None}
    return [a for a in args if a.endswith(".jsonl") and a not in skip and Path(a).is_file()]


def input_rows(cmd, args):
    """The rows a command reads (never its output, which may exist when a step resumes): main_cases run none; a day
    or starts replay its first positional argument (when a rows file); DUAL its rows after the output json; the other
    scripts their row files."""
    if cmd == "mc":
        paths = []
    elif cmd == "day":
        pos = positional(args[1:] if args[:1] == ["starts"] else args)
        paths = row_files(pos[:1])
    elif cmd == "dual":
        paths = row_files(args[1:])
    else:
        paths = row_files(args)
    return [r for p in paths for r in rows_of(p)]


def positional(args, valued=("--random", "--days", "--arm", "--baseline", "--basis")):
    """day_replay's positional arguments: its flags and their values taken out wherever they stand, as it does (P0's
    --baseline RULE:PLAN:REP and --basis B included, track A's)."""
    out, skip = [], False
    for a in args:
        if skip:
            skip = False
        elif a in valued:
            skip = True
        elif not a.startswith("--"):
            out.append(a)
    return out


def passive_of_rows(rows):
    """X of probing rows: each split's hours / 24 minus its probing days (one value for all, else refused)."""
    xs = set()
    for r in rows:
        if "splits" in r:
            for k, S in r["splits"].items():
                if S.get("hours"):
                    xs.add(S["hours"]//24-int(k))
        elif isinstance(r.get("feeder"), dict):
            xs.add(r["feeder"]["hours"]//24)
    if len(xs) != 1:
        raise Refused(f"the rows' passive days are not one value: {sorted(xs)}")
    return xs.pop()


def kind_of_rows(rows):
    """The probing day's kind of start or day rows: "noord" when every row is a NOORD copy (noord_starts.py: noord
    true, budget cap_day 0), "proposed" when none is (cap_day above 0); a mix, or a NOORD flag without cap_day 0, is
    refused. Also the rows' start arm (refit_arm, or start_arm for a day under another arm), one value or None."""
    flags = {bool(r.get("noord")) for r in rows}
    caps = {float((r.get("budget") or {}).get("cap_day", -1)) for r in rows}
    if len(flags) > 1:
        raise Refused("NOORD and proposed rows in one call (two steps); give them apart")
    noord = flags == {True}
    if noord and caps != {0.}:
        raise Refused(f"NOORD rows with cap_day {sorted(caps)}, not 0")
    if not noord and 0. in caps:
        raise Refused("rows with cap_day 0 that are not NOORD copies (noord_starts.py)")
    arms = {r.get("start_arm") or r.get("refit_arm") for r in rows}
    return ("noord" if noord else "proposed"), (arms.pop() if len(arms) == 1 else None)


def step_of(cmd, args):
    """(step, X derived or None, names, seeds, layouts, extra) of a command's arguments; step None: no settings step."""
    names, seeds, layouts, extra = [], set(), set(), {}
    rows = input_rows(cmd, args)
    names = sorted({name_of(r) for r in rows})
    step = X = None
    if rows and all("splits" in r for r in rows) and args[:1] != ["starts"]:     # probing rows (a day, x5)
        extra["kind"], extra["start_arm"] = kind_of_rows(rows)
    if cmd == "mc" and args[:1] == ["run"]:
        step = "x0"
        X = int(opt(args, "--days", "0")) or None
        if X is None:
            raise Refused("mc run needs --days (x + 0 with X passive days)")
        seeds = {int(s) for s in opt(args, "--seeds", "81").split(",")}
        layouts = set((opt(args, "--layouts") or "").split(",")) - {""}
        extra["arms"] = opt(args, "--arms", "B,D")
        extra["per_seed"] = int(opt(args, "--per-seed", "4"))      # main_cases' default: 4
    elif cmd == "day":
        starts = args[:1] == ["starts"]
        pos = positional(args[1:] if starts else args)
        k = int(pos[3]) if len(pos) > 3 else 1
        if starts:
            step = "start"
            days = int(opt(args, "--days", "0"))
            X = days-k if days else None
            spec = pos[0]
            if spec.startswith("cases:"):
                _, _, lay, sd, per, *arm = spec.split(":")
                layouts, seeds = set(lay.split(",")), {int(s) for s in sd.split(",")}
                extra["arm"] = extra["start_arm"] = arm[0] if arm else "X240"
                extra["per_seed"] = int(per)
            elif rows:
                extra["kind"], extra["start_arm"] = kind_of_rows(rows)
                extra["arm"] = extra["start_arm"]
        else:
            step = "day"
            X = passive_of_rows(rows) if rows else None
            extra["overrides"] = pos[5] if len(pos) > 5 else ""
            extra["arm"] = opt(args, "--arm")
    elif cmd == "dual":
        step, X = "end", (passive_of_rows(rows) if rows else None)
        extra.update(dual="--dual" in args, arms=opt(args, "--arms"), loop_arm=opt(args, "--loop-arm"),
                     certs="--certs" in args, whole_tree="--whole-tree" in args, audit="--audit" in args)
    elif cmd == "wrong":
        kinds = {"splits" in r for r in rows}
        if len(kinds) > 1:
            raise Refused("wrong: x + 0 and probing rows in one call (two steps); give them apart")
        step = "end" if kinds == {True} else "x0"
        X = passive_of_rows(rows) if rows else None
    elif cmd == "probed" and args[:1] == ["run"]:
        step, X = "transfer", (passive_of_rows(rows) if rows else None)
    for x in names:
        _, lay, _, s = parse(x)
        layouts.add(lay)
        seeds.add(s)
    if layouts & HOLD_OUT_LAYOUTS:
        raise Refused(f"{sorted(layouts & HOLD_OUT_LAYOUTS)}: reserved hold-out feeders (D14)")
    return step, X, names, seeds, layouts, extra


def edp_asserts(names, seeds, layouts, per_seed=PER_SEED):
    """Allowed layouts only (refusing the hold-out by name), seeds 81 for EDP layouts and never above 92, at most two
    draws per EDP layout (D14; per_seed: the run's draws), and the EDP cases' feeder records equal to E15's."""
    for s in seeds:
        if s > MAX_SEED:
            raise Refused(f"seed {s} above {MAX_SEED}")
    for x in layouts:
        if x.startswith("F"):
            check_case(x, min(seeds or {81}))
    feeders = {x for x in layouts if x.startswith("F")}
    if feeders and not seeds <= set(EDP_SEEDS):
        raise Refused(f"EDP layouts run on seeds {sorted(EDP_SEEDS)} only (D14), not {sorted(seeds)}")
    if feeders and not 1 <= int(per_seed) <= PER_SEED:
        raise Refused(f"EDP layouts run {PER_SEED} draws each (D14; give --per-seed {PER_SEED}), not {per_seed}")
    edp = [x for x in names if parse(x)[1].startswith("F")]
    if feeders and not edp:                     # a run from layouts: its names as the factory makes them
        edp = edp_names(sorted(feeders), sorted(seeds))
    if edp:
        check_records(edp)
    return edp


def own_settings(step, X, extra, commit=None, seeds=()):
    """The minimal D10 settings assertions (when diagnostics/preflight.py is absent), the command checks included."""
    from dataclasses import replace
    from ptid.method import model
    from ptid.runs import main_cases as mc, probe_cert as P
    assert os.environ.get("PTID_PENALTY") == "p2" == model.PENALTY, ("PTID_PENALTY", os.environ.get("PTID_PENALTY"))
    if step == "x0":
        assert model.ETA_HOURS is None, ("x + 0 takes eta from all its passive hours: PTID_ETA_HOURS unset",
                                         model.ETA_HOURS)
    else:
        assert X and model.ETA_HOURS == 24*X, (f"{step}: PTID_ETA_HOURS must be 24 x {X}", model.ETA_HOURS)
    assert all(int(s) <= MAX_SEED for s in seeds), ("seeds above 92", sorted(seeds))
    a = mc.arm_settings(mc.limits("mid"))
    assert a["WG"].select_price == "gen" and replace(a["WG"], select_price="") == a["W2"], "WG as registered"
    assert "SB" in a and "VAL0" in a
    unknown = [x for x in (extra.get("arms") or "").split(",") if x and step == "x0" and x not in a]
    assert not unknown, ("unknown arms", unknown)
    assert P.START_CLIMB is True and P.SWITCH_CLIMB is True, "the module defaults (the days turn both off)"
    command_checks(step, extra)
    import gurobipy
    assert gurobipy.gurobi.version()[:3] == (13, 0, 0), gurobipy.gurobi.version()
    if commit:
        from ptid.runs.node_study import code_version
        c = code_version()
        assert c["commit"] and c["commit"].startswith(commit) and not c["dirty"], ("checkout", c, commit)


def dual_flags():
    """leader_fixed's P0 DUAL flags (decision 9, track B: --whole-tree, the certificates reused only for the day's
    whole tree; --audit, the logging) that its parser knows in this checkout; the EDP DUAL must give each of them."""
    src = (HERE/"leader_fixed.py").read_text(encoding="utf-8", errors="replace")
    return tuple(x for x in ("whole_tree", "audit") if f'"--{x.replace("_", "-")}"' in src)


def command_checks(step, extra):
    """What the command line itself must say (checked with either preflight): the starts' arm WG; the day's overrides
    exactly D3 and --arm VAL0 (day_replay's day; a `run --step day` script sets its own) on WG's starts; DUAL's --dual
    --arms D --loop-arm WG --certs, with decision 9's --whole-tree and --audit where leader_fixed has them (dual_flags);
    the rows' kind (proposed or NOORD) is read from the rows (kind_of_rows)."""
    if step == "start" and "arm" in extra:
        assert extra["arm"] == "WG", ("the starts' arm", extra["arm"])
    if step == "day" and "overrides" in extra:
        check_d3(extra["overrides"])
        assert extra.get("arm") == "VAL0", ("the day's arm (--arm VAL0)", extra.get("arm"))
    if step in ("day", "end") and "start_arm" in extra:
        assert extra["start_arm"] == "WG", ("the rows' start arm (WG)", extra["start_arm"])
    if step == "end" and "dual" in extra:
        assert extra["dual"] and extra["arms"] == "D" and extra["loop_arm"] == "WG" and extra.get("certs"), \
            ("DUAL: --dual --arms D --loop-arm WG --certs", extra)
        missing = [x for x in dual_flags() if not extra.get(x)]
        assert not missing, (f"DUAL (decision 9): give --{' --'.join(x.replace('_', '-') for x in missing)}", extra)


def check_d3(overrides):
    """D3: the day's overrides are exactly START_CLIMB=0,SWITCH_CLIMB=0 (as day_replay parses NAME=VALUE)."""
    got = {}
    for x in (y for y in overrides.split(",") if y):
        name, _, value = x.partition("=")
        if not value or name in got:
            raise Refused(f"D3: cannot read the overrides {overrides!r}")
        got[name] = float(value)
    if got != D3:
        raise Refused(f"D3: the day's overrides must be exactly START_CLIMB=0,SWITCH_CLIMB=0, not {overrides!r}")
    return got


def preflight_command(step, X, extra, seeds, layouts=(), commit=None):
    """Track B's settings preflight as this wrapper runs it: in a new process through this file (install() first, so
    that its EDP registry checks see the registered layouts), with the step's own values."""
    cmd = [sys.executable, "-B", str(Path(__file__).resolve()), "--no-preflight", "run", str(PREFLIGHT),
           "settings", "--step", step, "--passive-days", str(X)]
    if seeds:
        cmd += ["--seeds", ",".join(map(str, sorted(seeds)))]
    edp = sorted(x for x in layouts if x.startswith("F"))
    if edp:
        cmd += ["--layouts", ",".join(edp)]
    if step == "x0" and extra.get("arms"):
        cmd += ["--arms", extra["arms"]]
    if step == "day" and "overrides" in extra:
        cmd += ["--overrides", extra["overrides"]]
    if step in ("day", "end", "transfer") and extra.get("kind"):
        cmd += ["--kind", extra["kind"]]
    if step != "x0" and extra.get("start_arm"):
        cmd += ["--start-arm", extra["start_arm"]]
    if commit:
        cmd += ["--commit", commit]
    return cmd


def preflight(step, X, extra, seeds, commit=None, layouts=()):
    """The settings step: track B's diagnostics/preflight.py (in a subprocess, through this wrapper) when it exists,
    else own_settings. Exits on failure."""
    if step is None:
        return "none"
    command_checks(step, extra)
    if PREFLIGHT.exists():
        res = subprocess.run(preflight_command(step, X, extra, seeds, layouts, commit), env=os.environ.copy())
        if res.returncode:
            raise SystemExit(f"PREFLIGHT FAILED ({PREFLIGHT.name} {step}, exit {res.returncode})")
        return "preflight.py"
    own_settings(step, X, extra, commit, seeds)
    return "own"


# ------------------------------------------------------------------ commands
SCRIPTS = {"mc": ("ptid.runs.main_cases", "sys.argv"), "day": ("day_replay", "argv"), "dual": ("leader_fixed", "argv"),
           "wrong": ("wrong_cert_check", "sys.argv"), "probed": ("probed_baselines", "sys.argv"),
           "participants": ("participants_check", "argv")}


def run_script(cmd, args):
    """A script's own main with install() done and its pool's initializer set."""
    from ptid.runs import main_cases as mc
    modname, style = SCRIPTS[cmd]
    m = importlib.import_module(modname)
    pools(m, mc)
    if style == "sys.argv":
        sys.argv = [m.__file__, *args]
        return m.main()
    return m.main(list(args))


def run_path(script, args):
    """Another diagnostics script as __main__ (after install(); its own pool, if any, without the initializer)."""
    import runpy
    path = Path(script)
    if not path.exists():
        path = HERE/script
    if not path.exists():
        raise Refused(f"no such script: {script}")
    sys.argv = [str(path), *args]
    runpy.run_path(str(path), run_name="__main__")


def cases_command(args):
    """Build the EDP cases (factory and main_cases' instances), check the records, optionally simulate the 8 days."""
    import numpy as np
    from ptid.runs import main_cases as mc
    layouts = tuple((opt(args, "--layouts") or ",".join(EDP_LAYOUTS)).split(","))
    seeds = tuple(int(s) for s in (opt(args, "--seeds") or "81").split(","))
    per = int(opt(args, "--per-seed") or PER_SEED)
    edp_asserts([], set(seeds), set(layouts), per)
    via_mc = list(mc.main_instances(seeds, layouts, per, "dev"))
    names = [f.name for f in via_mc]
    print(f"{len(names)} EDP cases ({', '.join(layouts)}; seeds {seeds}, {per} draws)")
    print("| case | n | start (h) | true lines (meters) | cabinet lines (meters) | record |")
    print("| --- | ---: | ---: | --- | --- | --- |")
    for f in via_mc:
        g = edp_case(f.name)
        assert g == f, f.name
        rec = RECORDS.get(f.name)
        ok = "-" if rec is None else ("equal" if case_digest(g) == rec[2] else "DIFFERS")
        true = sorted((len(C) for C in g.truth()[0]), reverse=True)
        cab = sorted((len(C) for C in g.root_lines()), reverse=True)
        print(f"| {f.name} | {g.n} | {g.start} | {true} | {cab} | {ok} |", flush=True)
        if ok == "DIFFERS":
            raise Refused(f"{f.name}: the rebuilt feeder differs from E15's record")
        if "--data" in args:
            from ptid.runs.node_study import Simulator
            d = Simulator(g).history()
            h = hashlib.md5(b"".join(np.ascontiguousarray(d[k], float).tobytes()
                                     for k in ("P", "Q", "Y", "V0sq"))).hexdigest()
            print(f"    data {tuple(d['P'].shape)}, md5 {h}", flush=True)
    print(f"EDP CASES OK: {len(names)} built, {sum(x in RECORDS for x in names)} checked against E15's records")


def records_command(paths):
    """Recompute the digests of rows' feeder records (E15's, or this wrapper's x + 0 rows of any length: hours read
    as E15's 192) and compare them with RECORDS."""
    out, ok = {}, True
    for p in paths:
        for r in rows_of(p):
            fd = r["feeder"]
            out[fd["name"]] = (fd["n"], fd["start"], digest(dict(fd, hours=RECORDS_HOURS)), fd["hours"])
    for x, (*v, hours) in sorted(out.items()):
        same = RECORDS.get(x) == tuple(v)
        ok &= same
        print(f"    {x!r}: {tuple(v)!r},  # {hours} h{'' if same else ', DIFFERS from RECORDS'}")
    print(f"{len(out)} records, {'all equal to RECORDS' if ok and out else 'NOT all equal to RECORDS'}"
          f"{f' ({len(RECORDS)-len(out)} of RECORDS not in the rows)' if ok and len(out) < len(RECORDS) else ''}")
    return 0 if ok and out else 1


def dual_check(args):
    path = args[0]
    expect = opt(args, "--expect")
    out = json.load(open(path, encoding="utf-8"))
    bad = [x for x, r in out.items() if not (r.get("ok_a") and r.get("err_new") is not None
                                             and float(r["err_new"]) <= .01)]
    for x in bad:
        print(f"   {x}: ok_a {out[x].get('ok_a')}, err_new {out[x].get('err_new')}")
    ok = not bad and (expect is None or len(out) == int(expect))
    print(f"{path}: {len(out)} records, {len(bad)} failing check (a)")
    print("DUAL CHECK PASSED" if ok else "DUAL CHECK FAILED")
    return 0 if ok else 1


def main(argv):
    passive = commit = None
    use_preflight = True
    while argv and argv[0].startswith("--"):
        flag = argv.pop(0)
        if flag == "--passive-days":
            passive = int(argv.pop(0))
        elif flag == "--commit":
            commit = argv.pop(0)
        elif flag == "--no-preflight":
            use_preflight = False
        else:
            raise Refused(f"unknown option {flag}")
    if not argv:
        print(__doc__)
        return 2
    cmd, args = argv[0], argv[1:]
    install()
    if cmd == "cases":
        return cases_command(args)
    if cmd == "records":
        return records_command(args)
    if cmd == "dual-check":
        return dual_check(args)
    step_given = None
    if cmd == "run" and args[:1] == ["--step"]:
        step_given, args = args[1], args[2:]
    if cmd == "preflight":
        step_given, args = args[0], args[1:]
    if cmd not in (*SCRIPTS, "run", "preflight"):
        raise Refused(f"unknown command {cmd}")
    if use_preflight:
        if cmd in SCRIPTS:
            step, X, names, seeds, layouts, extra = step_of(cmd, args)
        else:
            step = X = None
            names = sorted({name_of(r) for p in row_files(args) for r in rows_of(p)})
            seeds, layouts, extra = {parse(x)[3] for x in names}, {parse(x)[1] for x in names}, {}
        if step_given:
            if step_given not in STEPS:
                raise Refused(f"unknown step {step_given} ({', '.join(STEPS)})")
            if step not in (None, step_given):
                raise Refused(f"step {step_given} given, the command's is {step}")
            step = step_given
        if passive is not None:
            if X is not None and X != passive:
                raise Refused(f"--passive-days {passive}, the command's rows say {X}")
            X = passive
        if step and not X:
            raise Refused(f"step {step}: the passive days are not known (give --passive-days)")
        edp = edp_asserts(names, seeds, layouts, extra.get("per_seed", PER_SEED))
        how = preflight(step, X, extra, seeds, commit, layouts)
        print(f"EDP PREFLIGHT PASSED {cmd} step={step} X={X} eta_hours={os.environ.get('PTID_ETA_HOURS') or None} "
              f"penalty={os.environ.get('PTID_PENALTY')} settings={how} edp_cases={len(edp)} "
              f"seeds={sorted(seeds)}", flush=True)
    if cmd == "preflight":
        return 0
    if cmd == "run":
        return run_path(args[0], args[1:])
    return run_script(cmd, args)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
