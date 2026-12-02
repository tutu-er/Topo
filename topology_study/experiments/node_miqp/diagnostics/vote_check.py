"""Quick check of the first solve's vote price (arm P: identify.first_price, each pool line pays 2m more in the first
tree MIQP, less 2m/9 per builder tree holding it; the later steps as before) against the method (arm D), with an
audit of every solver call (the user, 2026-12-02: "check all the solver's results in the procedure: proved or just
quit"). For each (case, arm): one() as main_cases runs it (mid limits), the accuracy measures, the first tree's lines
(true / compatible / crossing, cabinet lines blocked) and every tree MIQP, flip test, node MIQP and node pair solve
with its Gurobi status, time and gap. (Before: arm V, a builder-vote skeleton; dropped, the user: a plain vote can be
wrong.) Run from topology_study:
    python -B experiments/node_miqp/diagnostics/vote_check.py OUT WORKERS ARMS CASE [CASE ...]
(CASE: layout_draw, seed 81, e.g. A1_0; ARMS: e.g. D,P)
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
import sys
import time
from pathlib import Path

STATUS = {2: "optimal (proved)", 3: "infeasible (proved)", 6: "cutoff (proved: none below)", 9: "time limit",
          10: "solution limit", 11: "interrupted", 12: "numeric", 13: "suboptimal", None: "none"}


def audit():
    """Wrap the solvers; returns the list the calls are written to."""
    from ptid.method import identify, labels, miqp, search
    from ptid.runs import node_study
    calls = []
    tree0, node0, multi0 = miqp.tree_miqp, search.node_miqp, search.node_miqp_multi

    def tree(*a, **k):
        t = time.perf_counter()
        r = tree0(*a, **k)
        crit, bound = r.get("crit"), r.get("bound")
        calls.append(dict(kind="flip test (tree MIQP)" if k.get("cutoff") is not None else "tree MIQP",
                          status=STATUS.get(r.get("status"), str(r.get("status"))), limit=a[2] if len(a) > 2 else None,
                          seconds=time.perf_counter()-t, excluded=r.get("threshold_excluded"),
                          gap=None if crit is None or bound is None else (crit-bound)/max(abs(crit), 1e-12)))
        return r

    def node(*a, **k):
        t = time.perf_counter()
        r = node0(*a, **k)
        calls.append(dict(kind="node MIQP, flip (one union excluded)" if k.get("exclude") else "node MIQP",
                          status=STATUS.get(int(r[2]) if r[2] is not None else None, str(r[2])),
                          limit=a[3] if len(a) > 3 else k.get("seconds"), seconds=time.perf_counter()-t,
                          children=len(a[2]) if len(a) > 2 else None))
        return r

    def multi(*a, **k):
        t = time.perf_counter()
        r = multi0(*a, **k)
        calls.append(dict(kind="node MIQP, pair", status=STATUS.get(int(r[2]) if r[2] is not None else None, str(r[2])),
                          seconds=time.perf_counter()-t, children=len(a[2]) if len(a) > 2 else None))
        return r

    miqp.tree_miqp = identify.tree_miqp = labels.tree_miqp = tree
    search.node_miqp = node_study.node_miqp = node
    search.node_miqp_multi = multi
    return calls


def job(case, arm):
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import Simulator, model_of
    calls = audit()
    layout, draw = case.split("_")
    f = mc.make_main(layout, 81, int(draw), "dev")
    t0 = time.perf_counter()
    row = mc.one(f, "mid", 60., arms=(arm,))
    A = row["arms"][arm]
    tree = canonical([tuple(C) for C in A["tree"]])
    true = set(map(tuple, f.truth()[0]))
    behind = sorted({i for rl in f.root_lines() for i in rl})
    out = dict(feeder=f.name, arm=arm, seconds=round(time.perf_counter()-t0), f1=A["f1"],
               right=mc.right_paths(tree, f)[0]/f.n, behind=mc.right_paths(tree, f, behind)[0]/max(len(behind), 1),
               cabinets=sum(tuple(rl) in set(tree) for rl in f.root_lines()), of=len(f.root_lines()),
               extra=len(set(tree)-true), certified=A.get("certified"), calls=calls)
    from ptid.method.anchored import first_price
    from ptid.method.identify import solve
    from ptid.method.builders import builder_trees
    from ptid.runs.node_study import Simulator, model_of
    data = Simulator(f).history()
    model, _ = model_of(data)
    st = mc.arm_settings(mc.limits("mid"))[arm]
    trees = [canonical([tuple(C) for C in t]) for t in row["builder_trees"].values()]
    pool = canonical(C for t in trees for C in t)
    seconds = st.short_seconds if f.n <= st.large_n else st.long_seconds
    extra = first_price(model, trees, pool, st) if st.first_extra else None
    T = canonical(solve(model, pool, list(dict.fromkeys(frozenset(t) for t in trees)), seconds, st, extra=extra)[0])
    cross = lambda C: any(set(C) & set(R) and not set(C) <= set(R) and not set(R) <= set(C) for R in true)
    blocked = sum(tuple(rl) not in set(T) and any(cross(C) and set(C) & set(rl) and not set(C) <= set(rl)
                                                  and not set(rl) <= set(C) for C in T) for rl in f.root_lines())
    out["first"] = dict(lines=len(T), true=sum(C in true for C in T), crossing=sum(cross(C) for C in T if C not in true),
                        cabinets=sum(tuple(rl) in set(T) for rl in f.root_lines()), blocked=blocked)
    return out


if __name__ == "__main__":
    from ptid.runs.node_study import read_rows, write_row
    out, workers, arms, cases = Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3].split(","), sys.argv[4:]
    done = {(r["feeder"], r["arm"]) for r in read_rows(out)}
    todo = [(c, a) for c in cases for a in arms
            if not any(r[1] == a and f"_{c}_" in r[0] for r in done)]
    print(f"{len(todo)} runs -> {out}", flush=True)
    with ProcessPoolExecutor(workers) as pool:
        for j in as_completed([pool.submit(job, c, a) for c, a in todo]):
            r = j.result()
            write_row(out, r)
            from collections import Counter
            kinds = Counter((c["kind"], c["status"]) for c in r["calls"])
            print(f"{r['feeder'].replace('main_edp_dev_', '')} {r['arm']}: right {100*r['right']:.0f}% behind "
                  f"{100*r['behind']:.0f}% cab {r['cabinets']}/{r['of']} F1 {r['f1']:.3f} extra {r['extra']}; "
                  f"first {r.get('first')}; {r['seconds']/60:.0f} min; solver calls {dict(kinds)}", flush=True)
