"""Checks that the standalone code is the tested code and that alg1.py / alg2.py run Algorithms 1 and 2 as written.

    python check_equivalence.py              # all checks below (about 15 min); exit code 1 on any failure
    python check_equivalence.py --quick      # skip check 6 (four Algorithm 1 runs on two small feeders)

1. Same code: each topo/ module is the study's ptid/ module trimmed by make_topo.py (when the repository is next to
   this directory): every top-level statement of it is a statement of the study's module, in the same order, after
   the import rewrite (ptid. -> topo.) and the three data-path lines; an import may keep only some of its names.
2. Every name resolves: no topo/ module uses a global name it does not define or import (so the trimming kept every
   definition a kept statement needs, in any branch).
3. Settings of Algorithm 1: the variants S and S2 have exactly the values algorithms.tex states.
4. Settings of Algorithm 2: alg2.configure sets the day's switches (steady, new lines, end climb, stakes) and runs
   Algorithm 1's variant inside the day.
5. Independence: nothing from the repository (ptid) is imported.
6. Algorithm 1 as written: alg1.algorithm1 gives the same tree as the study's path (topo.method.identify with the
   variant's settings, then finish, prune and the decided tree, as main_cases.one runs arms S and S2) on two small
   simulated feeders where every solve finishes (so both runs are deterministic).
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE.parent/"ptid"


def load_feeder():
    """The check feeder with an unmetered load: 12 meters, the load at lateral 1's bus, 10% of the metered power."""
    from topo.runs.node_study import LoadFeeder
    return LoadFeeder(blocks=6, per=2, shared=(0, 2, 3), r_shared=.012, excitation=.32, hours=72, seed=3,
                      hidden=(1, .10))


def check_same_code():
    import ast
    if not SRC.exists():
        return "skipped (the repository's ptid/ is not next to this directory)"
    from make_topo import FILES, copied
    bad, kept, total = [], 0, 0
    same_import = lambda a, b: (type(a) is type(b) and getattr(a, "module", None) == getattr(b, "module", None)
                                and getattr(a, "level", 0) == getattr(b, "level", 0)
                                and {(x.name, x.asname) for x in a.names} <= {(x.name, x.asname) for x in b.names})
    for rel in FILES:
        if not (HERE/"topo"/rel).exists():              # a module nothing uses (make_topo.py leaves it out)
            continue
        mine = ast.parse((HERE/"topo"/rel).read_text(encoding="utf-8")).body
        theirs = ast.parse(copied(rel)).body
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
    return f"every statement of topo/ is the study's own ({kept} of the {total} top-level statements kept)"


def check_names():
    import builtins
    import symtable
    known = set(dir(builtins)) | {"__file__", "__name__", "__doc__", "__spec__", "__package__", "__loader__",
                                  "__builtins__", "__path__"}
    bad = []
    for f in sorted((HERE/"topo").rglob("*.py")):
        table = symtable.symtable(f.read_text(encoding="utf-8"), str(f), "exec")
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
    import ast
    from make_topo import module_of
    left_out = {"method/anchored.py"}                     # arm D's code, which identify imports only for arm D
    for f in sorted((HERE/"topo").rglob("*.py")):         # every topo module an import names is here (inside
        rel = f.relative_to(HERE/"topo").as_posix()       # functions too)
        for node in ast.walk(ast.parse(f.read_text(encoding="utf-8"))):
            if not isinstance(node, ast.ImportFrom) or not (node.level or (node.module or "").startswith("topo")):
                continue
            here = "/".join(rel.split("/")[:-1][:len(rel.split("/"))-node.level]+(node.module or "").split("."))
            wanted = [f"{here}.py" if node.level else "/".join(node.module.split(".")[1:])+".py"]
            for target in wanted:
                if target in left_out:
                    continue
                if module_of(node.module or "", rel, node.level) is None or not (HERE/"topo"/target).exists() \
                        and not (HERE/"topo"/target.replace(".py", "/__init__.py")).exists():
                    bad.append(f"topo/{rel}: line {node.lineno} imports {target}, which is not in topo/")
    if bad:
        raise AssertionError("; ".join(bad[:8]))
    return ("every global name used in topo/ is defined or imported there, and every module imported is there "
            "(except arm D's anchored.py, left out)")


def check_settings():
    import alg1
    expect = dict(labels=False, first_votes=3, first_seconds=900., rounds=8, until_stable=True, select_loop=True,
                  K=9, m=4.6, node_gamma=.5, node_swap=True, node_warm=True, repairs=10, swap_passes=3,
                  node_seconds=60., short_seconds=60., long_seconds=60., wide_node_miqp=True, wide_node_greedy=False,
                  first_extra=0., lam=1.96)
    for variant, prune_in_loop in (("S", False), ("S2", True)):
        st = alg1.settings(variant)
        got = {k: getattr(st, k) for k in expect}
        wrong = {k: (got[k], v) for k, v in expect.items() if got[k] != v}
        if st.loop_prune != prune_in_loop:
            wrong["loop_prune"] = (st.loop_prune, prune_in_loop)
        if wrong:
            raise AssertionError(f"{variant}: {wrong}")
    return "S and S2 settings as stated (S2 differs only by polish and prune in the loop)"


def check_alg2_settings():
    import alg1
    import alg2
    from topo.runs import node_probe2, probe_cert
    for variant in ("S", "S2"):
        info = alg2.configure(variant)
        got = dict(steady=probe_cert.STEADY, new_lines=probe_cert.NEW_LINES, end_climb=probe_cert.END_CLIMB,
                   stakes=probe_cert.STAKES, devices=probe_cert.DEVICES, refit=node_probe2.ST,
                   keep_margin=node_probe2.KEEP_MARGIN, prev_polish=node_probe2.PREV_POLISH, decided=node_probe2.DECIDED)
        want = dict(steady=True, new_lines=True, end_climb=True, stakes=True, devices=0, refit=alg1.settings(variant),
                    keep_margin=4.6, prev_polish=4.6, decided=True)
        wrong = {k: (got[k], v) for k, v in want.items() if got[k] != v}
        if wrong or info["variant"] != variant:
            raise AssertionError(f"{variant}: {wrong}")
        if probe_cert.run_switches()["refit"]["loop_prune"] != (variant == "S2"):
            raise AssertionError(f"{variant}: the recorded switches do not show the variant")
    return ("the day is combined + new lines + stakes + end climb, keeps its tree unless beaten by m, and runs "
            "Algorithm 1's variant (S or S2) inside")


def check_independent():
    leaked = sorted(m for m in sys.modules if m == "ptid" or m.startswith("ptid."))
    if leaked:
        raise AssertionError(f"repository modules imported: {leaked}")
    return "no ptid module imported"


def check_alg1_as_written():
    import alg1
    from topo.method.identify import identify
    from topo.method.sets import canonical
    from topo.runs.main_cases import prune
    from topo.runs.node_probe2 import decided, finish
    from topo.runs.node_study import Feeder, LoadFeeder, Simulator, model_of
    out = []
    feeders = (Feeder(blocks=6, per=2, shared=(0, 2, 3), r_shared=.012, excitation=.32, hours=72, seed=3),
               Feeder(blocks=14, per=2, shared=(0, 3, 5, 9), r_shared=.012, excitation=.32, hours=192, seed=5),
               load_feeder())                 # the second: a root of 11 children (node MIQP); the third: a hidden load
    for f, variant in [(f, v) for f in feeders for v in ("S", "S2")]:
        data = Simulator(f).history()
        model, load = model_of(data)
        a = alg1.algorithm1(data, variant)
        st = alg1.settings(variant)
        r = identify(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"], st)
        if r["gate"]["load"] != load or (a["load"] is not None) != load:
            raise AssertionError(f"{variant}: the gate differs (alg1 {a['load'] is not None}, identify {r['gate']['load']})")
        start = r["lines"] if load else r["tree"]          # with the load, its lines over n + 1 leaves
        T = [tuple(C) for C in finish(model, [tuple(g) for g in start], 60.)[0]]
        T = decided(model, prune(model, T)[0])[0]
        same = set(canonical(map(tuple, a["lines"]))) == set(canonical(T))
        passes = len([x for x in r["rounds"] if "trees" in x])
        if not same or passes != len(a["passes"]):
            raise AssertionError(f"{variant}: alg1 {sorted(map(tuple, a['lines']))} ({len(a['passes'])} passes) vs "
                                 f"the study's path {sorted(canonical(T))} ({passes} passes)")
        where = "" if not load else (f", the load's path {a['load']['path']} (true {[list(C) for C in f.source_lines()]}"
                                     f", place gap {a['load']['gap']:.1f})")
        out.append(f"{f.n} meters{' + a load' if load else ''}, {variant}: same tree ({len(a['lines'])} lines), same "
                   f"{passes} passes, stop '{a['stop']}'{where}")
    return "; ".join(out)


def main():
    quick = "--quick" in sys.argv
    checks = [("same code", check_same_code), ("names", check_names), ("settings", check_settings),
              ("Algorithm 2 settings", check_alg2_settings)]
    if not quick:
        checks.append(("Algorithm 1 as written", check_alg1_as_written))
    checks.append(("independent", check_independent))
    failed = 0
    for name, fn in checks:
        try:
            print(f"[ok]   {name}: {fn()}", flush=True)
        except Exception as e:
            failed += 1
            print(f"[FAIL] {name}: {e}", flush=True)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    sys.path.insert(0, str(HERE))
    main()
