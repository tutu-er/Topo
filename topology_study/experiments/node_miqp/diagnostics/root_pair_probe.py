"""T2 of the branch audit (phaseH/branch_audit.md, section 6): can a proposal step put both side-by-side cabinet lines
in the pool, so that the exact selection can leave the compromise? Development seeds only (M2p cases of seed 81);
the method code is unchanged and nothing is adopted.

For a delivered tree X (the proposed arm's, on the model it was made from) and its largest line L directly under the
root (on the M2p trap cases, the compromise across both cabinets), with L out of the tree the root's children are
searched for new lines in three ways:
  pair      the two-line node MIQP (search.node_miqp_multi, started from L, as the pair swap and RS do), at 240 s and 1
            thread, and at 960 s and 4 threads;
  diverse   the one-line node MIQP with Hamming balls excluded: the best union that differs from L, and from every
            line found before it, in more than d children (one linear constraint each); up to 4 lines in turn, for
            d = 2 and d = 3, 240 s each;
and every line found is checked against the truth (true, or which true lines it crosses). Then the exact selection
(identify.solve, the tree MIQP, 900 s) over X, the vote pool and all the lines found, warm from X; when it changes the
tree, the passes from it and the end steps. Reported: MAST meters, wrong and missing lines, H - H(X), before and after.
Run from topology_study (PYTHONPATH set):
    python -B experiments/node_miqp/diagnostics/root_pair_probe.py OUT ROWS CASE [CASE ...]
"""
from collections import Counter
import json
import sys
import time
from pathlib import Path

import gurobipy as gp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))


def node_miqp_balls(model, tree, kids, seconds, balls, seed=7):
    """search.node_miqp (eq. (10) at one node, the best union of 2 to c-1 children), with Hamming balls excluded:
    for each (S, d) in balls, the union must differ from S (a set of child indices) in more than d children. Returns
    (line or None, objective, status)."""
    from ptid.method import search
    from ptid.method.model import BOUND, env, factor_scaled
    from ptid.method.sets import basis, canonical, lines_of
    leaves, c = model.leaves, len(kids)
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
    with gp.Model(env=env()) as m:
        search._params(m, seconds, seed)
        theta = m.addMVar(2*K, lb=0., ub=BOUND*d[:2*K])
        rx = m.addMVar(2, lb=0., ub=BOUND)
        z = m.addMVar(c, vtype=gp.GRB.BINARY)
        u, v = m.addMVar(P, lb=0., ub=BOUND*du), m.addMVar(P, lb=0., ub=BOUND*dv)
        m.addConstr(z.sum() >= 2)
        m.addConstr(z.sum() <= c-1)
        for S, dist in balls:                       # Hamming distance to S more than dist
            S = set(S)
            m.addConstr(gp.quicksum(1-z[a] for a in S)+gp.quicksum(z[a] for a in range(c) if a not in S) >= dist+1)
        for k, (a, b) in enumerate(pairs):
            for w, coef, s in ((u, rx[0], du[k]), (v, rx[1], dv[k])):
                m.addConstr(w[k] <= s*coef)
                m.addConstr(w[k] <= s*BOUND*z[a])
                m.addConstr(w[k] <= s*BOUND*z[b])
                if a == b:
                    m.addConstr(w[k] >= s*coef-s*BOUND*(1-z[a]))
                else:
                    m.addConstr(w[k] >= s*coef-s*BOUND*(2-z[a]-z[b]))
        res = m.addMVar(len(cvec), lb=-gp.GRB.INFINITY)
        m.addConstr(res == A[:, :2*K]@theta+A[:, 2*K:2*K+P]@u+A[:, 2*K+P:]@v-cvec)
        lines = sum(1 for C in family if 1 < len(C) < leaves)
        m.setObjective((res@res+const)/model.N+model.alpha*(lines+1))
        m.optimize()
        status = int(m.Status)
        if not m.SolCount:
            return None, None, status
        return tuple(sorted(i for a in range(c) if z.X[a] > .5 for i in kids[a])), float(m.ObjVal), status


def main():
    from ptid.method import mast, search
    from ptid.method.identify import passes, solve, with_load
    from ptid.method.sets import basis, canonical, children, lines_of
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import Simulator, score
    from end_strategies import end_steps, on_meters
    from wrong_cert_check import feeder, model_for, name_of
    out, rows, cases = sys.argv[1], sys.argv[2], sys.argv[3:]
    for x in open(rows):
        r = json.loads(x)
        name = name_of(r)
        if not any(c in name for c in cases):
            continue
        f = feeder(r, 8)
        n = f.n
        data = Simulator(f).history()
        xa = r["arms"][mc.proposed_arm(r["arms"])]
        model = model_for(data, xa["tree"], n, r.get("load_modelled"))
        st = mc.arm_settings(mc.limits(r.get("limits", "mid")))["X240"]
        leaves = model.leaves
        Tm = on_meters(canonical(f.truth()[0]), n)
        X = lines_of(xa["tree"], leaves)

        def measure(T):
            Xm = on_meters(T, n)
            return dict(mast=n-mast.agreement(sorted(Xm), sorted(Tm), n)[0], wrong=sorted(len(C) for C in Xm-Tm),
                        missing=sorted(len(C) for C in Tm-Xm), H=round(score(model, T), 2))

        def judge(C):
            g = tuple(sorted(i for i in C if i < n))
            if g in Tm:
                return "true"
            cross = [len(T) for T in Tm if set(T) & set(g) and not set(T) <= set(g) and not set(g) <= set(T)]
            return "false, crosses true lines of %s meters" % sorted(cross) if cross else "false"

        top = [C for C in X if not any(set(C) < set(D) for D in X)]
        L = max(top, key=len)
        rest = [C for C in X if C != L]
        family = canonical([*basis(leaves), *rest])
        kids = children(family, leaves)[tuple(range(leaves))]
        own = {a for a, kid in enumerate(kids) if set(kid) <= set(L)}
        rec = dict(feeder=name, n=n, L=len([i for i in L if i < n]), L_is=judge(L), children=len(kids),
                   before=measure(X), found={})
        print(f"{name}: L {rec['L']} meters ({rec['L_is']}), root children with L out {len(kids)}", flush=True)
        found = []
        for label, secs, threads in (("pair 240 s, 1 thread", 240, 1), ("pair 960 s, 4 threads", 960, 4)):
            search.THREADS = threads
            t = time.perf_counter()
            lines, value, status, bound = search.node_miqp_multi(model, rest, kids, secs, lines=2,
                                                                 gamma=st.node_gamma if len(kids) > st.K else 0.,
                                                                 start=[own])
            rec["found"][label] = [dict(meters=len([i for i in C if i < n]), what=judge(C)) for C in lines] + \
                [dict(status=status, seconds=round(time.perf_counter()-t))]
            found += [tuple(C) for C in lines]
            print(f"  {label}: {rec['found'][label]}", flush=True)
        search.THREADS = 1
        for dist in (2, 3):
            balls, got = [(own, dist)], []
            for k in range(4):
                t = time.perf_counter()
                C, value, status = node_miqp_balls(model, rest, kids, 240, balls)
                if C is None:
                    break
                S = {a for a, kid in enumerate(kids) if set(kid) <= set(C)}
                balls.append((S, dist))
                got.append(dict(meters=len([i for i in C if i < n]), what=judge(C), status=status,
                                seconds=round(time.perf_counter()-t)))
                found.append(tuple(C))
            rec["found"][f"diverse, d = {dist}"] = got
            print(f"  diverse d={dist}: {got}", flush=True)
        # the exact selection over X, the vote pool and every line found
        from ptid.method.builders import builder_trees
        from ptid.method.model import balance
        u = balance(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"]) if leaves > n else None
        trees = builder_trees(data["P"], data["Q"], data["Y"], data["V0sq"], u)
        votes = Counter(C for T in trees for C in set(canonical(T)))
        groupings = canonical(C for C in canonical(C for T in trees for C in T) if votes[C] >= st.first_votes)
        pool = with_load(groupings, n) if leaves > n else groupings
        cands = lines_of([*X, *pool, *found], leaves)
        t = time.perf_counter()
        sel, info = solve(model, cands, [frozenset(X)], st.first_seconds, st)
        rec["selection"] = dict(candidates=len(cands), status=info["status"], gap_closed=info["gap_closed"],
                                seconds=round(time.perf_counter()-t), tree=measure(sel))
        Y = X
        if set(canonical(sel)) != set(canonical(X)):
            tree, _, rounds, stop = passes(model, sel, cands, st)
            Y = end_steps(model, tree, st)
            rec["passes"] = len(rounds)
        rec["after"] = measure(lines_of(Y, leaves))
        print(f"  before {rec['before']}\n  selection {rec['selection']}\n  after {rec['after']}", flush=True)
        with open(out, "a") as fo:
            fo.write(json.dumps(rec)+"\n")


if __name__ == "__main__":
    main()
