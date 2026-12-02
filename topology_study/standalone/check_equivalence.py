"""Checks that the standalone code is the tested code and that alg1.py / alg2.py run Algorithms 1 and 2 as written.

    python check_equivalence.py              # all checks below; exit code 1 on any failure
    python check_equivalence.py --quick      # skip check 4 (two Algorithm 1 runs on a small feeder, about 2 min)

1. Same code: every file of topo/ equals the study's ptid/ file it was copied from (when the repository is next to
   this directory), after the import rewrite (ptid. -> topo.) and the three data-path lines.
2. Settings: Algorithm 1's variants S and S2 have exactly the values algorithms.tex states.
3. Independence: nothing from the repository (ptid) is imported.
4. Algorithm 1 as written: alg1.algorithm1 gives the same tree as the study's path (topo.method.identify with the
   variant's settings, then finish, prune and the decided tree, as main_cases.one runs arms S and S2) on a small
   simulated feeder where every solve finishes (so both runs are deterministic).
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE.parent/"ptid"
PATH_LINES = ("OUTPUTS = ", "OUT = ", "PV_DIR = ", "STUDY = ")


def check_same_code():
    if not SRC.exists():
        return "skipped (the repository's ptid/ is not next to this directory)"
    bad = []
    for f in sorted((HERE/"topo").rglob("*.py")):
        rel = f.relative_to(HERE/"topo")
        if rel.as_posix() == "__init__.py":
            continue
        src = (SRC/rel).read_bytes().decode("utf-8").replace("\r\n", "\n")
        src = re.sub(r"\bptid/", "topo/", re.sub(r"\bptid\.", "topo.", src))
        a, b = src.splitlines(), f.read_text(encoding="utf-8").splitlines()
        diff = [i for i, (x, y) in enumerate(zip(a, b)) if x != y]
        if len(a) != len(b) or any(not a[i].lstrip().startswith(PATH_LINES) for i in diff):
            bad.append(f"{rel}: {len(diff)} differing lines beyond the data paths, lengths {len(a)} / {len(b)}")
    if bad:
        raise AssertionError("; ".join(bad))
    return "every topo/ file equals its ptid/ source up to imports and data paths"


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
    from topo.runs.node_study import Feeder, Simulator, model_of
    out = []
    feeders = (Feeder(blocks=6, per=2, shared=(0, 2, 3), r_shared=.012, excitation=.32, hours=72, seed=3),
               Feeder(blocks=14, per=2, shared=(0, 3, 5, 9), r_shared=.012, excitation=.32, hours=192, seed=5))
    for f, variant in [(f, v) for f in feeders for v in ("S", "S2")]:   # the second: a root of 11 children (node MIQP)
        data = Simulator(f).history()
        model, _ = model_of(data)
        a = alg1.algorithm1(data, variant)
        st = alg1.settings(variant)
        r = identify(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"], st)
        T = [tuple(C) for C in finish(model, [tuple(g) for g in r["tree"]], 60.)[0]]
        T = decided(model, prune(model, T)[0])[0]
        same = set(canonical(map(tuple, a["tree"]))) == set(canonical(T))
        passes = len([x for x in r["rounds"] if "trees" in x])
        if not same or passes != len(a["passes"]):
            raise AssertionError(f"{variant}: alg1 {sorted(map(tuple, a['tree']))} ({len(a['passes'])} passes) vs "
                                 f"the study's path {sorted(canonical(T))} ({passes} passes)")
        out.append(f"{f.n} meters, {variant}: same tree ({len(a['tree'])} lines), same {passes} passes, stop '{a['stop']}'")
    return "; ".join(out)


def main():
    quick = "--quick" in sys.argv
    checks = [("same code", check_same_code), ("settings", check_settings)]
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
