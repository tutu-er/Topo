"""Optional independent finite reformulation: Topo Gram, direct shared paths and Gurobi.

Do not use this result as a stopping bound. The primary intervals are
checked with exact arithmetic in probe/certificates.py.
"""
import argparse
from pathlib import Path
from time import perf_counter

import probe
import gurobipy as gp
import numpy as np
from threadpoolctl import threadpool_limits

from prepare import HERE, digest
from probe.model import CFG, EFF, PS, actions, build, make_case, roles
from probe.run import stamp, write_json
from stress import stress_case
from verify import lines, read, require


def direct_game(env, h, mode, layout, budget, samples):
    """Model r and x in milliohms, without using F, QR or a cutting plane."""
    t0 = perf_counter()
    cap = min(tree.score(tree.fit) for tree in h.trees) + h.allowance(mode)
    ids = roles(h.inputs)
    obs = [ids["ABC".index(j)] for j in layout]
    m = len(obs)
    size = sum(len(t.lo) for t in h.trees)
    menu = actions(h.inputs)
    # Source noise is common within each read. Invert I+11' analytically.
    s2 = 2*(2*PS.sigma_v*1.02**2)**2/samples
    precision = (np.eye(m) - np.ones((m, m))/(m+1)) / s2
    prices = (0., 3.6, 3.6, 15.6)
    with gp.Model(env=env) as opt:
        for k, v in dict(OutputFlag=0, Threads=1, NonConvex=0, BarQCPConvTol=1e-10,
                         FeasibilityTol=1e-9, OptimalityTol=1e-9,
                         TimeLimit=CFG["solver_seconds"]).items():
            opt.setParam(k, v)
        x = opt.addMVar(size, lb=np.concatenate([t.lo for t in h.trees])/EFF,
                       ub=np.concatenate([t.hi for t in h.trees])/EFF)
        nu = opt.addVar(lb=-gp.GRB.INFINITY)
        lam = opt.addVar(lb=0)
        P = np.zeros((len(menu), m, size))
        start = 0
        for tree, sign in zip(h.trees, (-1, 1)):
            end = start + len(tree.lo)
            y = x[start:end]
            G, b = h.model.gram(tree.family)
            charge = h.beta * sum(1 < len(z) < h.model.n for z in tree.family)
            # A scaled Cholesky factor of Topo's Gram, independent of the
            # QR in the cutting model. Explicit residuals avoid subtracting
            # two large, nearly equal numbers inside a barrier constraint.
            norms = np.sqrt(np.diag(G))
            chol = np.linalg.cholesky(G / np.outer(norms, norms))
            rhs = np.linalg.solve(chol, b/norms)
            radius2 = 2*(cap-charge) - h.model.yy + rhs @ rhs
            residual = opt.addMVar(end-start, lb=-gp.GRB.INFINITY)
            opt.addConstr(residual == (chol.T * (norms*EFF)) @ y - rhs)
            opt.addConstr(residual @ residual <= radius2)
            for j, group in enumerate(tree.family):
                for i, meter in enumerate(obs):
                    if meter in group:
                        P[:, i, start+j] = sign * EFF * menu[:, list(group)].sum(axis=1)
            start = end
        for U, price in zip(P, prices):
            contrast = opt.addMVar(m, lb=-gp.GRB.INFINITY)
            opt.addConstr(contrast == (U/np.sqrt(s2)) @ x)
            opt.addConstr(contrast @ (.5 * precision * s2) @ contrast <= nu + price*lam)
        opt.setObjective(nu + budget*lam)
        attempts = []
        # Degenerate epigraphs may stop early. Retain all attempts. The
        # retry condition uses only Gurobi's status, never the other solver.
        for options in ({}, dict(NumericFocus=3, Presolve=0, BarQCPConvTol=1e-9),
                        dict(NumericFocus=2, Presolve=1, BarQCPConvTol=1e-8)):
            if attempts:
                opt.reset()
            for key, val in options.items():
                opt.setParam(key, val)
            opt.optimize()
            row = dict(status=opt.Status, seconds=perf_counter()-t0, barrier=opt.BarIterCount,
                       available=bool(opt.SolCount), options=options)
            if opt.SolCount:
                row.update(value=opt.ObjVal, max_violation=opt.MaxVio)
            if opt.Status == gp.GRB.OPTIMAL:
                break
            attempts.append(row.copy())
        return dict(row, retries=attempts[:2])


def inputs(folder, stress, control=None):
    gates = {g["id"]: g for g in lines(folder / "gates.jsonl")}
    old_key = None
    for row in lines(folder / "designs.jsonl.gz"):
        gate = gates[row["gate_id"]]
        key = (gate["case"], gate["floor"])
        if key != old_key:
            family, seed, r = gate["case"].split("-")
            h = build(make_case(family, int(seed), int(r)).inputs, gate["floor"])
            old_key = key
        require(len(gate["screen"]) == 4 and all(x["accepted"] for x in gate["screen"]),
                "This optional comparison assumes the four planned bids")
        yield row, h, gate["mode"]
    for path, linear in ((stress, False), (control, True)):
        if path is None:
            continue
        output = read(path)
        require(output["status"] == "completed" and output.get("linear", False) == linear,
                "Mismatched historical source")
        for rec in output["rows"]:
            h = build(stress_case(rec["hours"], rec["r"], linear).inputs, CFG["r_min_mohm"])
            for row in rec["designs"]:
                yield row, h, "broad"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run", type=Path)
    ap.add_argument("--stress", type=Path)
    ap.add_argument("--control", type=Path, help="optional matched linear history")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    if args.out.exists():
        ap.error("Use a fresh output file")
    args.out.parent.mkdir(exist_ok=True, parents=True)
    meta = dict(start=stamp(), solver=gp.gurobi.version(), rows=[], status="partial",
                code_sha=digest((HERE / "independent.py").read_bytes().replace(b"\r\n", b"\n")))
    with threadpool_limits(limits=1), gp.Env(empty=True) as env:
        env.setParam("OutputFlag", 0)
        env.start()
        for result, h, mode in inputs(args.run, args.stress, args.control):
            try:
                chk = direct_game(env, h, mode, result["layout"], result["budget_per_pair"],
                                  result["samples"])
                if chk["available"]:
                    chk.update(distance=max(0., result["lower"]-chk["value"], chk["value"]-result["upper"]),
                               vs_cvxpy=abs(chk["value"]-result["reference"]["value"]))
            except gp.GurobiError as e:
                chk = dict(status=e.errno, available=False, message=str(e))
            meta["rows"].append(dict(id=result["id"], **chk))
            if not chk["available"] or chk.get("distance", 1.) > CFG["absolute_tolerance"]:
                print("Inspect:", result["id"], chk)
    rows = meta["rows"]
    valid = [r for r in rows if r["available"] and r["status"] == gp.GRB.OPTIMAL]
    meta.update(end=stamp(), optimal=len(valid), status="checked" if len(valid)==len(rows) else "partial",
                max_distance=max((r["distance"] for r in valid), default=None),
                max_vs_cvxpy=max((r["vs_cvxpy"] for r in valid), default=None))
    write_json(args.out, meta)
    print({k: v for k, v in meta.items() if k != "rows"})
    require(meta["status"] == "checked" and meta["max_distance"] <= CFG["absolute_tolerance"],
            "Incomplete Gurobi comparison")


if __name__ == "__main__":
    main()
