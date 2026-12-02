"""How much time does the first tree MIQP need? (the user, 2026-12-02: "the tree MIQP contains too many variables;
check how much time it should spend; the first tree MIQP matters, otherwise we rely on local search or votes".) For
each case, Algorithm 1's line 3 as identify.solve runs it (arm D, mid settings: local search from the empty tree and
every builder tree, the best searched to convergence, then the tree MIQP from it, tightened at its level), with the
tree MIQP given 60, 300 and 900 s (each from the same start). Logged per limit: the Gurobi model's size (variables,
binaries, linear constraints, quadratic objective terms), status, the MIQP's score against its local-search start
(H units: how much better the MIQP's tree is), the gap to its bound, and the found tree's accuracy. Run from
topology_study:
    python -B experiments/node_miqp/diagnostics/tree_miqp_time_check.py OUT WORKERS CASE [CASE ...]   (feeder names)
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
import math
import sys
import time
from pathlib import Path

ROWS = ("main_cab_dev_base81", "mg_bal81_base", "a82_base", "mg_bal82_83_base")
LIMITS = (60., 300., 900.)


def job(name):
    import gurobipy as gp
    from ptid.method.identify import local_search
    from ptid.method.miqp import tree_miqp
    from ptid.method.model import Fitter
    from ptid.method.sets import canonical, crossing_map, lines_of
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import Simulator, model_of, read_rows, score
    sizes = []
    optimize0 = gp.Model.optimize

    def optimize(self, *a, **k):            # record the size of every model solved
        self.update()
        sizes.append(dict(vars=self.NumVars, binaries=self.NumBinVars, constraints=self.NumConstrs,
                          quadratic_terms=self.NumQNZs))
        return optimize0(self, *a, **k)

    gp.Model.optimize = optimize
    row = next(r for p in ROWS for r in read_rows(f"experiments/node_miqp/{p}.jsonl") if r["feeder"]["name"] == name)
    f = mc.case_of(row["feeder"])
    model, _ = model_of(Simulator(f).history())
    half = model.N/2
    h_true = score(model, f.truth()[0])
    st = mc.arm_settings(mc.limits("mid"))["D"]
    trees = [canonical([tuple(C) for C in t]) for t in row["builder_trees"].values()]
    pool = canonical(C for t in trees for C in t)
    lines = lines_of(pool, model.leaves)
    fitter, crosses = Fitter(model, lines), crossing_map(lines)
    t0 = time.perf_counter()
    per = st.start_seconds*(1 if model.n <= st.large_n else 2)
    tried = [local_search(fitter, crosses, s, time.perf_counter()+per) for s in [frozenset(), *map(frozenset, trees)]]
    chosen, value = local_search(fitter, crosses, min(tried, key=lambda x: x[1])[0], math.inf)
    ls_seconds = time.perf_counter()-t0
    acc = lambda T: dict(dH=round(score(model, T)-h_true, 2), right=round(mc.right_paths(T, f)[0]/f.n, 3),
                         cabinets=sum(tuple(L) in set(T) for L in f.root_lines()), lines=len(T))
    out = dict(feeder=name, n=f.n, pool_lines=len(lines),
               crossing_pairs=sum(len(v) for v in crosses.values())//2 if isinstance(crosses, dict) else None,
               local_search=dict(seconds=round(ls_seconds), **acc(canonical(lines_of(chosen, model.leaves)))), miqp=[])
    for limit in LIMITS:
        sizes.clear()
        r = tree_miqp(model, lines, limit, seed=st.seed, warm=chosen, known=value,
                      tighten_at=value if st.tighten else None)
        T = canonical(lines_of(r["family"], model.leaves)) if r["family"] is not None else None
        crit = None if T is None else fitter.crit(frozenset(lines_of(T, model.leaves)))
        out["miqp"].append(dict(limit=limit, seconds=round(r["seconds"]), status=int(r["status"]),
                                size=sizes[-1] if sizes else None,
                                better_than_start_H=None if crit is None else round((value-crit)*half, 2),
                                gap=None if r["bound"] is None or r["crit"] is None else
                                round((r["crit"]-r["bound"])/max(abs(r["crit"]), 1e-12), 4),
                                gap_H=None if r["bound"] is None or r["crit"] is None else
                                round((r["crit"]-r["bound"])*half, 1),
                                **({} if T is None else acc(T))))
    return out


if __name__ == "__main__":
    from ptid.runs.node_study import read_rows, write_row
    out, workers, cases = Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3:]
    done = {r["feeder"] for r in read_rows(out)}
    todo = [c for c in cases if c not in done]
    print(f"{len(todo)} cases -> {out}", flush=True)
    with ProcessPoolExecutor(workers) as pool:
        for j in as_completed([pool.submit(job, c) for c in todo]):
            r = j.result()
            write_row(out, r)
            print(r, flush=True)
