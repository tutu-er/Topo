"""Outer support algorithm. LP variables are only design proportions and rate."""
from dataclasses import dataclass
from time import perf_counter

import numpy as np
from scipy.optimize import linprog

from multi.algebra import require
from multi.solve import design_grid, WEIGHT
from .balance import Decisions, OPTIONS


@dataclass(frozen=True)
class Cut:
    price: np.ndarray
    shift: np.ndarray
    test: object
    index: int      # binary bound for this pair, or -1 for a graph cut
    length: np.ndarray = None


def solve_lp(panel, b, k, cuts):
    m = panel.m
    cost, read = panel.price/36, panel.meters
    rows = np.vstack((cost, read, *[-cut.price for cut in cuts]))
    res = linprog(np.r_[np.zeros(m), -1.],
                  A_ub=np.column_stack((rows, np.r_[0., 0., np.ones(len(cuts))])),
                  b_ub=np.r_[b/36, k, np.zeros(len(cuts))],
                  A_eq=np.r_[np.ones(m), 0.][None, :], b_eq=[1.],
                  method="highs-ds", bounds=[(0., None)]*m+[(None, None)], options=OPTIONS)
    require(res.success, f"Master LP status: {res.message}")
    weights = np.maximum(0., -res.ineqlin.marginals)
    lam, nu = weights[:2]
    alpha = weights[2:]/weights[2:].sum()
    upper = max(-alpha @ rows[2:]+lam*(b/36-cost)+nu*(k-read))
    require(abs(upper+res.fun) < 1e-7, "LP dual check")
    return res.x[:-1], float(upper), (lam/36, nu, alpha)


def optimize(p, b, k, eps=.05, mode="joint", tol=1e-4, cap=500, initial=None):
    require(mode in ("distance", "plain", "stars", "joint"), "Unrecognized design criterion")
    start = perf_counter()
    dec = Decisions(p.graph, eps)
    zeros = np.zeros(p.graph.p)
    cuts = [Cut(a, zeros, None, j) for j, a in enumerate(p.A)]
    lo, hi, best, hist, proof = 0., np.inf, None, [], None
    if initial is not None and mode != "distance":
        cuts.extend(unique_binary(initial["proof"][1], start=p.graph.p))
        w0 = initial["w"]
        f, rows, shift = p.project(w0)
        t = dec.optimize(f, mode)
        cuts.append(Cut(t.support @ rows, shift, t, -1, np.sqrt(f)))
        lo, best = t.rate, (w0, t)
    for it in range(1, cap+1):
        raw, up, dual = solve_lp(p, b, k, cuts)
        if up < hi:
            hi = up
            proof = dual, tuple(cuts)
        w = design_grid(p, raw, b, k)/WEIGHT
        f, rows, shift = p.project(w)
        t = None
        val = float(min(f))
        if hi > 0 and mode != "distance" and val > max(.45*lo, .001*hi):
            t = dec.optimize(f, mode)
            val = t.rate
            cuts.append(Cut(t.support @ rows, shift, t, -1, np.sqrt(f)))
        elif mode != "distance":
            val = 0.
        if best is None or val > lo:
            lo, best = val, (w, t)
        for j in np.flatnonzero(f < up-.1*tol*max(hi, 1e-10)):
            cuts.append(Cut(rows[j], shift, None, int(j)))
        require(hi+2e-9 >= lo, "Master interval inverted")
        hist.append((lo, hi, len(cuts), t.iterations if t else 0, perf_counter()-start,
                     t.max_residual if t else 0., float(t.support@f/t.rate-1) if t else 0.))
        if hi-lo <= tol*max(hi, 1e-12):
            break
    return dict(mode=mode, rate=lo, upper=hi, w=best[0], decision=best[1], proof=proof,
                trace=hist, relative=(hi-lo)/hi if hi else 0., it=len(hist),
                reason="gap" if hi-lo <= tol*max(hi, 1e-12) else "cap",
                seconds=perf_counter()-start)


def unique_binary(cuts, start=0):
    seen = set()
    for cut in cuts[start:]:
        if cut.index >= 0:
            key = cut.index, float(cut.shift[cut.index])
            if key not in seen:
                seen.add(key)
                yield cut
