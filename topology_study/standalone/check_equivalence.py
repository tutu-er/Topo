"""Checks that the standalone code is the tested code, fixed to PROP, and that alg1.py / alg2.py run Algorithms 1 and 2
as written.

    python check_equivalence.py              # all checks below; exit code 1 on any failure
    python check_equivalence.py --quick      # checks 1-5 (about a minute)

Checks 1, 3, 4 and 7 compare with the study's code (the repository's ptid/ and experiments/, next to this directory);
they run it in a separate process, so this one imports nothing from it (check 5). Without ptid/ they are skipped:
printed [skip], and the exit code is 2 (0 with --allow-skip); the last line counts passed, skipped and failed checks.
1. Same code: each topo/ module is the study's module as make_topo.py copies and folds it, trimmed: every top-level
   statement is a statement of the folded module, in the same order; an import may keep only some of its names.
2. Every name resolves: no topo/ module uses a global name it does not define or import, and every topo module that
   an import names is in topo/.
3. Algorithm 1's settings: alg1.settings(), PROP's settings, are the study's arm WGT in every field
   (main_cases.arm_settings(limits("mid"))["WGT"]), and so are the on/off settings make_topo.py folds in (SETTINGS).
4. Algorithm 2's settings: after alg2.configure(), every value that main_cases.probe_settings sets and that PROP's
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
    """Where two JSON values differ: ['path: a != b', ...]."""
    if isinstance(a, dict) and isinstance(b, dict):
        return [x for k in sorted(set(a) | set(b)) for x in differ(a.get(k), b.get(k), f"{path}.{k}" if path else k)]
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
    alg2.configure()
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


def main():
    quick = "--quick" in sys.argv
    checks = [("same code", check_same_code), ("names", check_names), ("Algorithm 1 settings", check_settings),
              ("Algorithm 2 settings", check_alg2_settings)]
    if not quick:
        checks += [("Algorithm 1 as written", check_alg1_as_written), ("Algorithm 2 as tested", check_alg2_as_tested)]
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


if __name__ == "__main__":
    sys.path.insert(0, str(HERE))
    if "--study" in sys.argv:                          # the study's side, in its own process (`study`)
        print(json.dumps(study_side(*json.loads(sys.argv[sys.argv.index("--study")+1]))))
    else:
        main()
