"""Lower-bound K after giving every maximin optimizer its best thresholds.

Allow any allocation with F_p at least the *achieved* maximin value
for all pairs. The LP may contain only a subset of these inequalities.
Its bound therefore covers every tie, even if the LP point is infeasible.
"""
from math import ceil

import numpy as np
from scipy.optimize import linprog

from multi.algebra import require
from multi.solve import WEIGHT, design_grid, as_lower, as_upper
from .balance import Decisions, OPTIONS
from .design import Cut, unique_binary
from .proof import W, E, dual, dual_record, integers, quantile, quantized_cut, primal


def bound(p, b, k, eps, baseline, joint, tol=5e-5, cap=120):
    n = integers(np.rint(baseline["w"]*WEIGHT))
    target = primal(p, n, eps, "distance", b=b, k=k)
    # The float LP gets a little room. Its dual is then evaluated at the
    # exact original target, requiring no solver feasibility guarantee.
    zmin = float(target)-5e-10
    graph = [c for c in joint["proof"][1] if c.index == -1]
    edges = list(unique_binary(baseline["proof"][1]))
    d = Decisions(p.graph, eps)
    rate = d.optimize(p.project(baseline["w"])[0]).rate
    upper = np.inf
    hist = []
    for step in range(1, cap+1):
        q, r = len(graph), len(edges)
        data = np.vstack((p.price/36., p.meters, *[-c.price for c in graph+edges]))
        h = linprog(np.r_[np.zeros(p.m), -1.],
                    A_ub=np.column_stack((data, np.r_[0., 0., np.ones(q), np.zeros(r)])),
                    b_ub=np.r_[b/36., k, np.zeros(q), np.full(r, -zmin)],
                    A_eq=np.r_[np.ones(p.m), 0.][None, :], b_eq=[1.],
                    bounds=[(0., None)]*p.m+[(None, None)], method="highs-ds", options=OPTIONS)
        require(h.success, f"Tie LP: {h.message}")
        if -h.fun < upper:
            u = np.maximum(-h.ineqlin.marginals, 0.)
            proof = dual_record((u[0]/36, u[1], u[2:2+q]), graph)
            proof["face"] = [[ceil(x*W), quantized_cut(c)]
                             for x, c in zip(u[q+2:], edges, strict=True) if x > 0.]
            upper = -h.fun
        w = design_grid(p, h.x[:-1], b, k)/WEIGHT
        f, rows, delta = p.project(w)
        bad = np.flatnonzero(f < zmin-2e-9)
        edges.extend(Cut(rows[i], delta, None, int(i)) for i in bad)
        trial = 0.
        if min(f) > .5*zmin:
            resp = d.optimize(f)
            trial = resp.rate
            graph.append(Cut(resp.support @ rows, delta, resp, -1, np.sqrt(f)))
        hist.append([upper, min(f), trial])
        if upper <= (1+tol)*rate or (not len(bad) and upper <= (1+tol)*trial):
            break
    record = dict(base=n, dual=proof)
    return record, check(p, b, k, eps, record), hist


def check(p, b, k, eps, record):
    target = primal(p, record["base"], eps, "distance", b=b, k=k)
    rate = dual(p, b, k, eps, "joint", record["dual"], target)
    require(rate > 0, "Invalid tie upper rate")
    return dict(face_threshold=as_lower(target), upper=as_upper(rate),
                k_low=as_lower(4*quantile(eps)[0]**2/(E*rate)))
