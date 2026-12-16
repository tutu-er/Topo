"""Checks that the standalone code is the tested code, fixed to the proposed method, and that alg1.py / alg2.py run
Algorithms 1 and 2 as written.

    python check_equivalence.py              # all checks below (about 20 min); exit code 1 on any failure
    python check_equivalence.py --quick      # checks 1-5 (about a minute)

Checks 1, 3, 4 and 7 compare with the study's code (the repository's ptid/, next to this directory); they run it in a
separate process, so this one imports nothing from it (check 5). Without ptid/ they are skipped: printed [skip], and
the exit code is 2 (0 with --allow-skip); the last line counts passed, skipped and failed checks.
1. Same code: each topo/ module is the study's module as make_topo.py copies and folds it, trimmed: every top-level
   statement is a statement of the folded module, in the same order; an import may keep only some of its names.
2. Every name resolves: no topo/ module uses a global name it does not define or import, and every topo module that
   an import names is in topo/.
3. Algorithm 1's settings: alg1.settings(), the proposed settings, are the study's in every field (its arm VAL0, the
   fourth freeze, main_cases.arm_settings(limits("mid"))["VAL0"]; X240 until 2026-12-16), and so are the on/off
   settings make_topo.py folds in (SETTINGS).
4. Algorithm 2's settings: after alg2.configure() the day's inputs (homes per order, CNY caps, psi and the order's
   limits, the power cap, the keep margin, the end polish, Algorithm 1 inside) and the switches the day records
   (probe_cert.run_switches) are the study's after main_cases.probe_settings(BUDGET, (), STUDY_ARM), and every folded
   switch (make_topo.SWITCHES) has the study's value there (AIM_LOG aside: log only, the day never reads it).
5. Independence: nothing from the repository (ptid) is imported.
6. Algorithm 1 as written: alg1.algorithm1 gives the same tree and passes as the study's path in topo/ (identify with
   the proposed settings, then the end steps as main_cases.one runs them for the arm: finish with or without the root
   swap, prune when end_prune, the decided tree when decided_step; VAL0: the polish alone) on three small simulated
   feeders where every solve finishes (so the runs are deterministic), one of them with an unmetered load.
7. Algorithm 2 as tested: alg2_smoke.py's fingerprint (trees, cost, every hour's order, kept, the recorded switches) is
   the study's own day's on the same feeder, without and with the unmetered load (about 3 min per run).
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE.parent/"ptid"
LOG_ONLY = {("runs/probe_cert.py", "AIM_LOG")}     # folded off; the study logs with it, the day never reads it
STUDY_ARM = "VAL0"                                  # the study's name for the proposed settings (main_cases' arms;
                                                    # X240 until the fourth freeze, 2026-12-16)


def as_json(x):
    return json.loads(json.dumps(x, default=str))


def day_values(pkg):
    """The probing day's inputs as package `pkg`'s modules hold them (after alg2.configure or probe_settings)."""
    import importlib
    from dataclasses import asdict
    run = lambda name: importlib.import_module(f"{pkg}.runs.{name}")
    np2, pc, npb, poe = run("node_probe2"), run("probe_cert"), run("node_probe"), run("probe_order_exact")
    return as_json(dict(homes=poe.HOMES, caps=np2.CAPS[np2.ARM], probe=asdict(npb.PS), agg_share=pc.AGG_SHARE,
                        keep_margin=np2.KEEP_MARGIN, prev_polish=np2.PREV_POLISH, m=np2.M, refit=asdict(np2.ST),
                        switches=pc.run_switches()))


def study_side(what, budget, load=False):
    """In the study's process (--study): its proposed settings, its day after probe_settings and its folded switches'
    values, or its smoke day's fingerprint."""
    import importlib
    from dataclasses import asdict
    from ptid.runs import main_cases as mc
    if what == "values":
        from make_topo import SWITCHES
        proposed = asdict(mc.arm_settings(mc.limits("mid"))[STUDY_ARM])
        mc.probe_settings(tuple(budget), (), STUDY_ARM)
        switches = {rel: {k: getattr(importlib.import_module("ptid."+rel[:-3].replace("/", ".")), k) for k in sw}
                    for rel, sw in SWITCHES.items()}
        return as_json(dict(proposed=proposed, day=day_values("ptid"), switches=switches))
    import alg2_smoke
    from ptid.runs import probe_cert
    from ptid.runs.node_study import Feeder, LoadFeeder
    mc.probe_settings(tuple(budget), (), STUDY_ARM)
    f = LoadFeeder(**alg2_smoke.FEEDER, hidden=alg2_smoke.LOAD) if load else Feeder(**alg2_smoke.FEEDER)
    return alg2_smoke.fingerprint(probe_cert, f)


def study(*args):
    """study_side(*args) in a separate process that imports ptid (this one never does)."""
    import os
    import subprocess
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([str(HERE.parent), str(HERE)]))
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
    from dataclasses import asdict
    from make_topo import SETTINGS
    if not SRC.exists():
        return "skipped (the repository's ptid/ is not next to this directory)"
    theirs = study_values()["proposed"]
    bad = differ(as_json(asdict(alg1.settings())), theirs)
    bad += [f"folded {k}: {v!r}, the study has {theirs[k]!r}" for k, v in SETTINGS.items() if theirs[k] != v]
    if bad:
        raise AssertionError("; ".join(bad))
    return (f"alg1.settings() are the study's proposed settings ({STUDY_ARM}) in all {len(theirs)} fields; so are the "
            f"{len(SETTINGS)} folded on/off settings")


def check_alg2_settings():
    import alg2
    from make_topo import SWITCHES
    if not SRC.exists():
        return "skipped (the repository's ptid/ is not next to this directory)"
    theirs = study_values()
    alg2.configure()
    bad = differ(day_values("topo"), theirs["day"])
    bad += [f"folded {rel} {k}: {v!r}, the study has {theirs['switches'][rel][k]!r}"
            for rel, sw in SWITCHES.items() for k, v in sw.items()
            if (rel, k) not in LOG_ONLY and as_json(v) != theirs["switches"][rel][k]]
    if bad:
        raise AssertionError("; ".join(bad[:8]))
    return (f"the day's inputs and recorded switches are the study's ({', '.join(sorted(theirs['day']))}); the "
            f"{sum(map(len, SWITCHES.values()))} folded switches have the study's values")


def check_independent():
    leaked = sorted(m for m in sys.modules if m == "ptid" or m.startswith("ptid."))
    if leaked:
        raise AssertionError(f"repository modules imported: {leaked}")
    return "no ptid module imported"


def check_alg1_as_written():
    import alg1
    import alg2_smoke
    from topo.method.identify import identify
    from topo.method.sets import canonical
    from topo.runs.main_cases import prune
    from topo.runs.node_probe2 import decided, finish, off_root
    from topo.runs.node_study import Feeder, LoadFeeder, Simulator, model_of
    out = []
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
        T = [tuple(C) for C in finish(model, [tuple(g) for g in start], st.node_seconds, gamma=st.root_gamma,
                                      **off_root(st.root_swap))[0]]     # main_cases.one's limit and end steps
        T = prune(model, T, gamma=st.prune_gamma)[0] if st.end_prune else T
        T = decided(model, T)[0] if st.decided_step else T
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
    from topo.runs import probe_cert
    from topo.runs.node_study import Feeder, LoadFeeder
    if not SRC.exists():
        return "skipped (the repository's ptid/ is not next to this directory)"
    out = []
    for load in (False, True):
        alg2.configure()
        f = LoadFeeder(**alg2_smoke.FEEDER, hidden=alg2_smoke.LOAD) if load else Feeder(**alg2_smoke.FEEDER)
        mine, theirs = alg2_smoke.fingerprint(probe_cert, f), study("smoke", alg2.BUDGET, load)
        bad = differ(mine, theirs)
        if bad:
            raise AssertionError(f"{'with' if load else 'without'} the load: "+"; ".join(bad[:4]))
        out.append(f"{'with' if load else 'without'} the load: the same day ({len(mine['end'])} lines at its end, "
                   f"{sum(1 for o in mine['orders'] if o)} order hours, {mine['cost']:.0f} CNY)")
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
