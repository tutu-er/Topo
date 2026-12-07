"""T3 of the branch audit (phaseH/branch_audit.md, section 6): the split proposal. Development seeds only; the method
code is unchanged and nothing is adopted.

Why: on M2p_1 seed 81 at 8 + 0 the delivered tree's largest root line L (51 meters) is a compromise across two
cabinets. With L out, both true cabinet lines (22 and 31 meters) are unions of the root's children and the pair lowers
H by 28.9; each alone raises it. So only the pair pays, and the free two-line node MIQP (25 children, 2 x 325 product
columns) did not find it in 960 s on 4 threads (T2). The split proposal searches the same two-line problem in a small
exact neighbourhood of L: two disjoint new lines, both used, whose union differs from L in at most d of the root's
children (one linear constraint). Exact within the neighbourhood, like the swaps; not greedy.

For each tree (rows file | case | x + 0 tree, as end_strategies.py's ONLY list) and d = 2, 3, 4 (240 s, 1 thread;
T3b: d = 2 only, 960 s, 4 threads; env SPLIT_D, SPLIT_SECONDS, SPLIT_THREADS):
the pair found, each line judged against the truth, and H(rest + pair) - H(X). When the best pair lowers H, the move
is applied, then identify.passes from it and the end steps (the frozen ones), and the tree is measured: MAST meters,
wrong and missing lines, before and after. Also an oracle: the missing true lines of 10 or more meters that touch L,
whether they are unions of the root's children, their distance d from L, and H with them in place of L.
Run from topology_study (PYTHONPATH set):
    python -B experiments/node_miqp/diagnostics/root_split_probe.py OUT WORKERS ONLY_LIST
ONLY_LIST: one tree per line, "rows file path|case|x + 0 label".
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import os
import sys
import time
from pathlib import Path

import gurobipy as gp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
DISTANCES = tuple(int(x) for x in os.environ.get("SPLIT_D", "2,3,4").split(","))   # T3: 2,3,4; T3b: 2
SECONDS = int(os.environ.get("SPLIT_SECONDS", "240"))                                 # T3: 240; T3b: 960
THREADS = int(os.environ.get("SPLIT_THREADS", "1"))                                   # T3: 1; T3b: 4


def split_miqp(model, tree, kids, seconds, own, dist, gamma=0., seed=7, start=None, fix=None, threads=None):
    """search.node_miqp_multi with lines = 2, both lines used, and the union of the two lines within Hamming distance
    dist of own (a set of child indices): sum over own of (1 - z0 - z1) + sum over the rest of (z0 + z1) <= dist.
    start, fix: two sets of child indices (by smallest child), given as the binaries' start or fixed (for the
    checks only). threads: Gurobi threads (default search.THREADS). Returns (list of two lines or [], objective,
    status, bound)."""
    from ptid.method import search
    from ptid.method.model import BOUND, env, factor_scaled
    from ptid.method.sets import basis, canonical, lines_of
    leaves, c, L = model.leaves, len(kids), 2
    family = canonical([*basis(leaves), *lines_of(tree, leaves)])
    K = len(family)
    pairs = [(a, b) for a in range(c) for b in range(a, c)]
    meters = [[i for i in kid if i < model.n] for kid in kids]
    new = {"p": [], "q": []}
    for a, b in pairs:
        for which in ("p", "q"):
            X = np.zeros((model.T, model.n))
            X[:, meters[a]] += 2*model.flow(kids[b], which)[:, None]
            if a != b:
                X[:, meters[b]] += 2*model.flow(kids[a], which)[:, None]
            X -= model.gamma*X.mean(1, keepdims=True)
            new[which].append(X.ravel()/np.sqrt(model.sigma2))
    F = np.column_stack([search.columns(model, family), *new["p"], *new["q"]])
    y = model.Yt.ravel()/np.sqrt(model.sigma2)
    A, cvec, const, d = factor_scaled(F.T@F, F.T@y, model.yy)
    P = len(pairs)
    du, dv = d[2*K:2*K+P], d[2*K+P:]
    extra = search.node_price(model, c, gamma)
    with gp.Model(env=env()) as m:
        search._params(m, seconds, seed)
        if threads:
            m.Params.Threads = threads
        theta = m.addMVar(2*K, lb=0., ub=BOUND*d[:2*K])
        z = m.addMVar((L, c), vtype=gp.GRB.BINARY)
        for which, given in (("start", start), ("fix", fix)):
            if given is not None:
                order = sorted((set(S) for S in given), key=min)
                Z = np.array([[1. if a in order[l] else 0. for a in range(c)] for l in range(L)])
                if which == "start":
                    z.Start = Z
                else:
                    m.addConstr(z == Z)
        rx = m.addMVar((L, 2), lb=0., ub=BOUND)
        u, v = m.addMVar((L, P), lb=0.), m.addMVar((L, P), lb=0.)
        for a in range(c):
            m.addConstr(z[:, a].sum() <= 1)
        m.addConstr(gp.quicksum(1-z[0, a]-z[1, a] for a in own)
                    + gp.quicksum(z[0, a]+z[1, a] for a in range(c) if a not in own) <= dist)
        for l in range(L):
            m.addConstr(z[l, :].sum() >= 2)
            m.addConstr(z[l, :].sum() <= c-1)
            if l > 0:
                for a in range(c):
                    m.addConstr(z[l, a] <= gp.quicksum(z[l-1, b] for b in range(a)))
            for k, (a, b) in enumerate(pairs):
                for w, coef, s in ((u, rx[l, 0], du[k]), (v, rx[l, 1], dv[k])):
                    m.addConstr(w[l, k] <= s*coef)
                    m.addConstr(w[l, k] <= s*BOUND*z[l, a])
                    m.addConstr(w[l, k] <= s*BOUND*z[l, b])
                    if a == b:
                        m.addConstr(w[l, k] >= s*coef-s*BOUND*(1-z[l, a]))
                    else:
                        m.addConstr(w[l, k] >= s*coef-s*BOUND*(2-z[l, a]-z[l, b]))
        res = m.addMVar(len(cvec), lb=-gp.GRB.INFINITY)
        Au, Av = A[:, 2*K:2*K+P], A[:, 2*K+P:]
        m.addConstr(res == A[:, :2*K]@theta+sum(Au@u[l]+Av@v[l] for l in range(L))-cvec)
        old = sum(1 for C in family if 1 < len(C) < leaves)
        m.setObjective((res@res+const)/model.N+model.alpha*(old+L)+extra*L)
        m.optimize()
        status = int(m.Status)
        try:
            bound = float(m.ObjBound)
        except (gp.GurobiError, AttributeError):
            bound = None
        if not m.SolCount:
            return [], None, status, bound
        return [tuple(sorted(i for a in range(c) if z.X[l, a] > .5 for i in kids[a])) for l in range(L)], \
            float(m.ObjVal), status, bound


def job(path, case, label):
    from ptid.method import mast
    from ptid.method.identify import passes
    from ptid.method.sets import basis, canonical, children, lines_of
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import Simulator, score
    from end_strategies import end_steps, on_meters
    from wrong_cert_check import feeder, model_for, name_of
    r = next(json.loads(x) for x in open(path) if name_of(json.loads(x)) == case)
    f = feeder(r, 8)
    n = f.n
    data = Simulator(f).history()
    xa = r["arms"][mc.proposed_arm(r["arms"])]
    model = model_for(data, xa["tree"], n, r.get("load_modelled"))
    st = mc.arm_settings(mc.limits(r.get("limits", "mid")))["X240"]
    leaves = model.leaves
    Tm = on_meters(canonical(f.truth()[0]), n)
    X = lines_of(xa["tree"], leaves)
    HX = score(model, X)

    def measure(T):
        Xm = on_meters(T, n)
        return dict(mast=n-mast.agreement(sorted(Xm), sorted(Tm), n)[0], wrong=sorted(len(C) for C in Xm-Tm),
                    missing=sorted(len(C) for C in Tm-Xm), dH=round(score(model, T)-HX, 2))

    def judge(C):
        g = tuple(sorted(i for i in C if i < n))
        if g in Tm:
            return "true"
        cross = [len(T) for T in Tm if set(T) & set(g) and not set(T) <= set(g) and not set(g) <= set(T)]
        return "false, crosses true lines of %s meters" % sorted(cross) if cross else "false"

    top = [C for C in X if not any(set(C) < set(D) for D in X)]
    L = max(top, key=len)
    Lm = set(i for i in L if i < n)
    rest = [C for C in X if C != L]
    kids = children(canonical([*basis(leaves), *rest]), leaves)[tuple(range(leaves))]
    km = [set(i for i in k if i < n) for k in kids]
    own = {a for a, kid in enumerate(kids) if set(kid) <= set(L)}
    wide = len(kids) > st.K
    rec = dict(file=Path(path).name, feeder=case, tree=label, n=n, L=len(Lm), L_is=judge(L), children=len(kids),
               before=measure(X))
    # oracle: the missing true lines (10 or more meters) that touch L
    miss = [set(T) for T in Tm if set(T) & Lm and T not in on_meters(X, n) and len(T) >= 10]
    unions = [all(not (k & T) or k <= T for k in km) for T in miss]
    orc = dict(sizes=[len(T) for T in miss], unions=unions)
    if miss and all(unions):
        S = {a for a, k in enumerate(km) if k and any(k <= T for T in miss)}
        orc["distance"] = len(S ^ own)
        idx = [[a for a, k in enumerate(km) if k and k <= T] for T in miss]
        lines = [tuple(sorted(i for a in I for i in kids[a])) for I in idx]
        orc["dH"] = round(score(model, lines_of([*rest, *lines], leaves))-HX, 2)
    rec["oracle"] = orc
    best = None
    rec["found"] = {}
    for dist in DISTANCES:
        t = time.perf_counter()
        pair, value, status, bound = split_miqp(model, rest, kids, SECONDS, own, dist, st.node_gamma if wide else 0.,
                                                threads=THREADS)
        got = dict(status=status, seconds=round(time.perf_counter()-t), objective=value, bound=bound)
        if pair:
            dH = score(model, lines_of([*rest, *pair], leaves))-HX
            got.update(lines=[dict(meters=len([i for i in C if i < n]), what=judge(C)) for C in pair], dH=round(dH, 2))
            if dH < 0 and (best is None or dH < best[0]):
                best = (dH, pair, dist)
        rec["found"]["d = %d" % dist] = got
    if best is None:
        rec["after"] = rec["before"]
        rec["applied"] = None
    else:
        t = time.perf_counter()
        start = lines_of([*rest, *best[1]], leaves)
        tree, _, rounds, stop = passes(model, start, lines_of([*X, *best[1]], leaves), st)
        Y = end_steps(model, tree, st)
        rec["applied"] = dict(d=best[2], dH=round(best[0], 2), passes=len(rounds), stop=stop,
                              seconds=round(time.perf_counter()-t))
        rec["after"] = measure(lines_of(Y, leaves))
    rec["same"] = all(rec["after"][k] == rec["before"][k] for k in ("mast", "wrong", "missing"))
    return rec


def main():
    out, workers, only = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    todo = [line.strip().split("|") for line in open(only) if line.strip()]
    done = set()
    if Path(out).exists():
        done = {(r["file"], r["feeder"], r["tree"]) for r in map(json.loads, open(out))}
    todo = [t for t in todo if (Path(t[0]).name, t[1], t[2]) not in done]
    print("%d jobs" % len(todo), flush=True)
    with ProcessPoolExecutor(workers) as pool:
        futs = {pool.submit(job, f, case, label): (f, case, label) for f, case, label in todo}
        for fu in as_completed(futs):
            f, case, label = futs[fu]
            try:
                rec = fu.result()
            except Exception as e:                      # noqa: BLE001
                print("FAILED %s %s %s: %r" % (f, case, label, e), flush=True)
                continue
            with open(out, "a") as fo:
                fo.write(json.dumps(rec)+"\n")
            print("%s %s %s: MAST %d -> %d (L %d, oracle %s, found %s)" % (
                f, case, label, rec["before"]["mast"], rec["after"]["mast"], rec["L"], rec["oracle"],
                {k: (v.get("dH"), [x["what"][:5] for x in v.get("lines", [])]) for k, v in rec["found"].items()}),
                flush=True)


if __name__ == "__main__":
    main()
