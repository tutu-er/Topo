"""How much time does each MIQP of Algorithm 1 need? (the user, 2026-12-02: "test and investigate how much time each
MIQP needs".) For each case (8 passive days), the instances Algorithm 1 solves, each run once with a long limit while
a Gurobi callback logs the best solution and the bound over time:
  tree    the first tree MIQP (identify.solve: from the local-search tree, tightened at its level), 900 s;
  flip    whole-tree flip tests of 6 lines of the first tree (labels.flip_test, cutoff H + m), 300 s each;
  gen     line generation: the node MIQP at every node of the final tree with more than 9 children, 300 s;
  swap    swaps: each line of the first tree at a node over 9 children, out, the node MIQP from its own union, 300 s;
  cert    the certificate's node flip test of each true cabinet line of the final tree (its union excluded), 300 s.
Per instance: model size, status, runtime, the time of the last improvement of the best solution (after it the answer
no longer changes), the time to proof (if any), and the best and bound at 10, 30, 60, 120, 300 (and 900) s. Scores in
H units relative to the start (tree) or to the tree (node solves). Run from topology_study:
    python -B experiments/node_miqp/diagnostics/miqp_time_study.py OUT WORKERS CASE [CASE ...] [--quick]
(CASE: a feeder name; --quick: limits 60 / 20 / 20 for a smoke test)
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
import math
import sys
import time
from pathlib import Path

ROWS = ("main_cab_dev_base81", "mg_bal81_base", "a82_base", "mg_bal82_83_base")
MARKS = (10, 30, 60, 120, 300, 900)
TRAJ = []                       # one record per MIQP solved (models with integer variables only)


def install():
    import gurobipy as gp
    GRB = gp.GRB
    optimize0 = gp.Model.optimize

    def optimize(self, *a, **k):
        self.update()
        if self.NumIntVars == 0 or a or k:
            return optimize0(self, *a, **k)
        rec = dict(vars=self.NumVars, binaries=self.NumBinVars, constraints=self.NumConstrs,
                   quadratic_terms=self.NumQNZs, points=[], last=-1.)

        def cb(model, where):
            if where == GRB.Callback.MIP:
                t = model.cbGet(GRB.Callback.RUNTIME)
                if t-rec["last"] >= 1.:
                    rec["last"] = t
                    rec["points"].append((round(t, 1), model.cbGet(GRB.Callback.MIP_OBJBST),
                                          model.cbGet(GRB.Callback.MIP_OBJBND)))
            elif where == GRB.Callback.MIPSOL:
                t = model.cbGet(GRB.Callback.RUNTIME)
                rec["points"].append((round(t, 1), model.cbGet(GRB.Callback.MIPSOL_OBJ),
                                      model.cbGet(GRB.Callback.MIPSOL_OBJBND)))

        out = optimize0(self, cb)
        rec.update(status=int(self.Status), runtime=round(self.Runtime, 1),
                   best=self.ObjVal if self.SolCount else None, bound=self.ObjBound)
        TRAJ.append(rec)
        return out

    gp.Model.optimize = optimize


def summary(rec, scale, sense=1., ref=None):
    """Times and values of one solve's trajectory, in H units (scale = N/2 per crit unit; sense -1 for maximising)."""
    pts = [(t, b, d) for t, b, d in rec["points"] if b is not None and abs(b) < 1e99]
    best_final = rec["best"]
    t_best = None
    if best_final is not None:
        tol = 1e-6*max(1., abs(best_final))
        t_best = next((t for t, b, _ in pts if abs(b-best_final) <= tol), rec["runtime"])
    at = {}
    for mark in MARKS:
        if mark > rec["runtime"]+1:
            break
        upto = [p for p in pts if p[0] <= mark]
        if upto:
            t, b, d = upto[-1]
            at[str(mark)] = dict(best=None if ref is None else round(sense*(ref-b)*scale, 2),
                                 gap=round(abs(b-d)*scale, 2))
    return dict(vars=rec["vars"], binaries=rec["binaries"], constraints=rec["constraints"],
                quadratic_terms=rec["quadratic_terms"], status=rec["status"], runtime=rec["runtime"],
                proved=rec["status"] == 2, time_to_best=t_best,
                final_gap=None if best_final is None else round(abs(best_final-rec["bound"])*scale, 2), at=at)


def job(name, quick=False):
    import random
    install()
    from ptid.method.identify import local_search
    from ptid.method.labels import flip_test
    from ptid.method.miqp import tree_miqp
    from ptid.method.model import Fitter
    from ptid.method.search import node_miqp
    from ptid.method.sets import basis, canonical, children, crossing_map, lines_of
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import M, Simulator, model_of, read_rows, score, union_search
    L_TREE, L_FLIP, L_NODE = (60., 20., 20.) if quick else (900., 300., 300.)
    row = next(r for p in ROWS for r in read_rows(f"experiments/node_miqp/{p}.jsonl") if r["feeder"]["name"] == name)
    f = mc.case_of(row["feeder"])
    model, _ = model_of(Simulator(f).history())
    half = model.N/2
    st = mc.arm_settings(mc.limits("mid"))["D"]
    trees = [canonical([tuple(C) for C in t]) for t in row["builder_trees"].values()]
    pool = canonical(C for t in trees for C in t)
    lines = lines_of(pool, model.leaves)
    fitter, crosses = Fitter(model, lines), crossing_map(lines)
    per = st.start_seconds*(1 if model.n <= st.large_n else 2)
    tried = [local_search(fitter, crosses, s, time.perf_counter()+per) for s in [frozenset(), *map(frozenset, trees)]]
    chosen, value = local_search(fitter, crosses, min(tried, key=lambda x: x[1])[0], math.inf)
    out = dict(feeder=name, n=f.n, pool_lines=len(lines), instances=[])

    def run(kind, fn, ref=None, sense=1., **info):
        TRAJ.clear()
        t0 = time.perf_counter()
        res = fn()
        rec = TRAJ[-1] if TRAJ else None
        s = summary(rec, half, sense, ref) if rec else dict(status="no MIQP", runtime=round(time.perf_counter()-t0, 1))
        out["instances"].append(dict(kind=kind, **info, **s))
        return res

    # tree: the first tree MIQP
    r = run("tree", lambda: tree_miqp(model, lines, L_TREE, seed=st.seed, warm=chosen, known=value,
                                      tighten_at=value if st.tighten else None), ref=value)
    first = canonical(lines_of(r["family"], model.leaves)) if r["family"] is not None and \
        fitter.crit(frozenset(lines_of(r["family"], model.leaves))) < value else canonical(lines_of(chosen, model.leaves))
    h_first = Fitter(model, first).crit(first)
    # flip: 6 lines of the first tree (the 3 largest, 3 others at random)
    rng = random.Random(81)
    big = sorted(first, key=len, reverse=True)[:3]
    rest = [C for C in first if C not in big]
    for C in big+rng.sample(rest, min(3, len(rest))):
        run("flip", lambda C=C: flip_test(model, canonical([*pool, *first]), C, h_first+M/half, L_FLIP, st.seed,
                                          st.tighten, True, None), ref=h_first, line=len(C))
    # gen, swap, cert: the final tree's wide nodes, the first tree's lines at wide nodes, the true cabinet lines
    final = canonical([tuple(C) for C in row["arms"]["D"]["tree"]])
    h_final = Fitter(model, final).crit(final)
    fam = canonical([*basis(model.leaves), *final])
    for v, kids in children(fam, model.leaves).items():
        kids = list(kids)
        if len(kids) > 9:
            run("gen", lambda kids=kids: node_miqp(model, final, kids, L_NODE, st.seed, return_bound=True,
                                                   start=union_search(model, final, kids)), ref=h_final,
                children=len(kids))
    for X in first:
        rest_ = canonical(C for C in first if C != X)
        fam = canonical([*basis(model.leaves), *rest_])
        parent = min((v for v in fam if set(X) < set(v)), key=len)
        kids = list(children(fam, model.leaves)[parent])
        if len(kids) > 9:
            start = frozenset(a for a, kid in enumerate(kids) if set(kid) <= set(X))
            run("swap", lambda kids=kids, start=start, rest_=rest_: node_miqp(model, rest_, kids, L_NODE, st.seed,
                                                                              return_bound=True, start=start),
                ref=h_first, children=len(kids), line=len(X))
    for L in map(tuple, f.root_lines()):
        if L not in set(final):
            continue
        rest_ = canonical(C for C in final if C != L)
        fam = canonical([*basis(model.leaves), *rest_])
        parent = min((v for v in fam if set(L) < set(v)), key=len)
        kids = list(children(fam, model.leaves)[parent])
        if len(kids) >= 3:
            chosen_ = frozenset(a for a, kid in enumerate(kids) if set(kid) <= set(L))
            run("cert", lambda kids=kids, rest_=rest_, chosen_=chosen_: node_miqp(
                model, rest_, kids, L_NODE, st.seed, return_bound=True, exclude=[chosen_],
                start=union_search(model, rest_, kids, forbid=chosen_)), ref=h_final, children=len(kids), line=len(L))
    return out


if __name__ == "__main__":
    from ptid.runs.node_study import read_rows, write_row
    quick = "--quick" in sys.argv
    args = [a for a in sys.argv[1:] if a != "--quick"]
    out, workers, cases = Path(args[0]), int(args[1]), args[2:]
    done = {r["feeder"] for r in read_rows(out)}
    todo = [c for c in cases if c not in done]
    print(f"{len(todo)} cases -> {out}", flush=True)
    with ProcessPoolExecutor(workers) as pool:
        for j in as_completed([pool.submit(job, c, quick) for c in todo]):
            r = j.result()
            write_row(out, r)
            for x in r["instances"]:
                print(r["feeder"].replace("main_edp_dev_", ""), x["kind"], {k: x.get(k) for k in
                      ("children", "line", "binaries", "vars", "status", "runtime", "time_to_best", "final_gap")},
                      flush=True)
