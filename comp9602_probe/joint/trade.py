"""Constrain the original minimum KL while reducing the samples needed for 95%.

Let z* be the true maximum of min F. To exclude all designs with
min F >= gamma z*, relax z* to an achieved lower bound. For the reverse
direction enforce gamma times a certified upper bound on z*. At gamma=1
only the universal exclusion is used, since an arbitrary numerical
maximin allocation might miss the exact optimal face.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from math import ceil
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from threadpoolctl import threadpool_limits

from multi.algebra import require
from multi.records import read, save, inputs
from multi.solve import as_lower, WEIGHT, design_grid
from .balance import Decisions, OPTIONS
from .benchmark import CODE
from .design import Cut, optimize, unique_binary
from .grid_check import all_inputs
from .newton import accelerate
from .proof import (E, W, dual, dual_record, fixed, integers, primal, quantile, quantized_cut,
                    verify, witness)

FILES = CODE+["../joint/trade.py"]
# First N6 flat history and the largest face gain observed on the initial grid.
FOCUS = {("n6-61-0", 36, 2), ("n6-64-4", 80, 1)}


def exclusion(p, b, k, a, j, zlo, zhi, gamma):
    lower = gamma*zlo
    upper = gamma*zhi
    target = float(lower)-1.e-9
    edges = list(unique_binary(a["proof"][1]))
    plans = [c for c in j["proof"][1] if c.index < 0]
    dec = Decisions(p.graph)
    inc = 0.
    cost = np.inf
    for step in range(1, 161):
        left = np.vstack((p.price/36, p.meters, *[-c.price for c in plans+edges]))
        n, m = len(plans), len(edges)
        sol = linprog(np.r_[np.zeros(p.m), -1.],
                      A_ub=np.column_stack((left, np.r_[0., 0., np.ones(n), np.zeros(m)])),
                      b_ub=np.r_[b/36, k, np.zeros(n), np.full(m, -target)],
                      A_eq=np.r_[np.ones(p.m), 0.][None, :], b_eq=[1.],
                      bounds=[(0., None)]*p.m+[(None, None)], method="highs-ds", options=OPTIONS)
        require(sol.success, f"KL floor LP {sol.message}")
        if -sol.fun < cost:
            y = np.maximum(0., -sol.ineqlin.marginals)
            proof = dual_record((y[0]/36, y[1], y[2:2+n]), plans)
            proof["face"] = [[ceil(x*W), quantized_cut(c)]
                             for x, c in zip(y[2+n:], edges, strict=True) if x > 0]
            cost = -sol.fun
        w = design_grid(p, sol.x[:-1], b, k)/WEIGHT
        f, rows, ds = p.project(w)
        bad = np.flatnonzero(f < target-1.e-9)
        edges.extend(Cut(rows[l], ds, None, int(l)) for l in bad)
        if min(f) >= .5*target:
            t = dec.optimize(f)
            plans.append(Cut(t.support@rows, ds, t, -1, np.sqrt(f)))
            if gamma < 1:
                # Concavity gives an explicit repair toward a feasible plan.
                # Reserve 4e-10 before final integer arithmetic verifies the floor.
                gap = float(upper)+4.e-10-min(f)
                if gap > 0:
                    z = gap/(float(zlo)-min(f))
                    require(0 < z < 1, "Infeasible floor repair")
                    w = design_grid(p, (1-z)*w+z*a["w"], b, k)/WEIGHT
                    t = dec.optimize(p.project(w)[0])
                if t.rate > inc:
                    best, inc = w, t.rate
            elif not len(bad):
                inc = max(inc, t.rate)
        if cost <= inc*(1+2.e-7):
            break
    point = None if gamma == 1 else integers(np.rint(best*WEIGHT))
    return dict(gamma=str(gamma), weights=point, dual=proof, iterations=step)


def test(p, b, k, zlo, zhi, rec):
    gamma = F(rec["gamma"])
    u = dual(p, b, k, .05, "joint", rec["dual"], gamma*zlo)
    require(0 < gamma <= 1 and u > 0, "Invalid tradeoff")
    result = dict(fraction=float(gamma), k_low=as_lower(4*quantile(.05)[0]**2/(E*u)))
    if gamma < 1:
        f = primal(p, rec["weights"], .05, "distance", b=b, k=k)
        require(f >= gamma*zhi, "Feasible witness misses floor")
        hi = fixed(p, rec["weights"])[0]["k_high"]
        require(hi >= result["k_low"], "Frontier crossed")
        result.update(k_high=hi, achieved=as_lower(f/zhi))
    else:
        require(rec["weights"] is None, "Cannot assume exact primal attainment")
    return result


def entry(name, p, b, k, saved=None):
    levels = [F(99, 100), F(1)]
    if (name, b, k) in FOCUS:
        levels = [F(x, 1000) for x in range(920, 1000, 4)]+[F(99, 100), F(999, 1000), F(1)]
        levels = sorted(set(levels))
    if saved is None:
        a = optimize(p, b, k, mode="distance", tol=2.e-8)
        j = accelerate(p, b, k)
        base = witness(a)
    else:
        require([F(x["gamma"]) for x in saved["curve"]] == levels, "Wrong KL levels")
        base = saved["base"]
    verify(p, b, k, .05, "distance", base)
    lo = primal(p, base["n"], .05, "distance", b=b, k=k)
    hi = dual(p, b, k, .05, "distance", base["dual"])
    rows = []
    for i, gamma in enumerate(levels):
        v = (exclusion(p, b, k, a, j, lo, hi, gamma)
             if saved is None else saved["curve"][i])
        check = test(p, b, k, lo, hi, v)
        if saved is not None:
            require(v["test"] == check, "Invalid tradeoff proof")
        rows.append(dict(v, test=check))
    return dict(b=b, k=k, base=base, curve=rows)


def trade(base, check=False):
    target = base/"trade"
    if not check:
        target.mkdir(exist_ok=False)
    before = inputs(FILES)
    count = 0
    for name, p, g in all_inputs(base/"grid"):
        if name.startswith("all"):
            continue
        file = target/(name+".json.gz")
        data = read(file) if check else []
        for j, v in enumerate(g["rows"]):
            r = entry(name, p, v["b"], v["k"], data[j] if check else None)
            count += len(r["curve"])
            if check:
                require(r == data[j], "Record replaced")
            else:
                data.append(r)
        if not check:
            save(file, data)
        print(name, count, max(x["iterations"] for t in data for x in t["curve"]), flush=True)
    require(before == inputs(FILES), "Input drift")
    stat = dict(software=before, points=count)
    if check:
        require(stat == read(target/"status.json"), "Tradeoff version")
    else:
        save(target/"status.json", stat)


if __name__ == "__main__":
    cmd = ArgumentParser(description=__doc__)
    cmd.add_argument("runs", type=Path)
    cmd.add_argument("--verify", action="store_true")
    a = cmd.parse_args()
    with threadpool_limits(limits=1):
        trade(a.runs, a.verify)
