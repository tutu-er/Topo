"""A close prior-art control, adapted to *the same* feeder and resource constraints.

Proposition 3.3 of Goldenshluger, Juditsky and Nemirovski (2015)
optimizes exponential bounds by Perron shifts. We also optimize the
probe design for that criterion, then distinguish changing the bound,
the decision thresholds and the allocation. The cone solves only propose
witnesses. The dual uses symmetric edge flows and conditional entropy.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from math import log, floor, ceil
from pathlib import Path
from time import perf_counter
import warnings

import cvxpy as cp
import numpy as np
from scipy.sparse import coo_matrix
from threadpoolctl import threadpool_limits

from multi.algebra import require
from multi.records import inputs, read, save
from multi.reliability_check import S
from multi.solve import WEIGHT, design_grid, as_lower, as_upper
from .balance import Decisions, SCALE
from .grid import CORE
from .grid_check import all_inputs
from .proof import (E, D, W, exact_values, primal, exact_row, multipliers, integers,
                    fixed, divup)
from .converse import root, tails

FILES = CORE+["../joint/grid_check.py", "../joint/exponential.py", "../joint/converse.py"]
GRID = 10**10


@lru_cache(maxsize=250000)
def decay(x):
    """Outward enclosure of exp(-x) on a 1/S grid."""
    require(x >= 0, "Negative exponent")
    if x >= 100:
        # e^100 > 2.7^100 > S.
        return 0, 1
    n, d = x.numerator, x.denominator*256
    a = b = lo = hi = S
    for j in range(1, 32):
        a = (a*n)//(d*j)
        b = divup(b*n, d*j)
        if j % 2:
            lo -= b
            if j < 31:
                hi -= a
        else:
            lo += a
            hi += b
    for _ in range(8):
        lo, hi = lo*lo//S, divup(hi*hi, S)
    return lo, hi


def ln_low(x):
    """Guess log(x) and verify the lower bound by monotonicity."""
    require(x >= 1, "Invalid entropy argument")
    a = F(max(0, floor(log(float(x))*GRID)-2), GRID)
    require(decay(a)[0]*x >= S, "Unproven logarithm")
    return a


def conic(p, b, k):
    """Minimize EK/8 with an exponential cone per directed edge."""
    g = p.graph
    x = cp.Variable(p.m, nonneg=True)
    h = cp.Variable(g.p, nonneg=True)
    y = cp.Variable(g.n)
    z = p.A@x-h
    c = p.C@x
    i, j, m = g.arcs()
    incidence = coo_matrix((m, (i, np.arange(len(i)))), shape=(g.n, 2*g.p)).tocsr()
    tail = cp.exp(y[j]-y[i]-cp.hstack((z, z)))
    model = cp.Problem(cp.Minimize(cp.sum(x)), [
        (p.price-b)@x/36 <= 0, (p.meters-k)@x <= 0, y[0] == 0.,
        cp.SOC(c+h, cp.vstack((2*(p.B@x), c-h)), axis=0),
        incidence@tail <= .05])
    with warnings.catch_warnings(record=True) as notices:
        val = model.solve(solver="CLARABEL", canon_backend="SCIPY", max_threads=1, max_iter=250,
                          time_limit=45., tol_gap_rel=1.e-9, tol_gap_abs=1.e-9, tol_feas=1.e-9)
    require(model.status in ("optimal", "optimal_inaccurate") and val > 0., "Exponential cone")
    n = design_grid(p, x.value/val, b, k)
    logs = [round(GRID*float(q)) for q in y.value]
    info = dict(estimate=8*val/SCALE, status=model.status, iterations=model.solver_stats.num_iters,
                warnings=[str(x.message) for x in notices])
    return n, logs, val, info


def flow_prices(p, b, k, mass):
    """A valid upper price for max_w sum_e mass_e F_e(w)."""
    a = np.array(mass)/W
    d = cp.Variable(p.graph.p)
    lam, nu = cp.Variable(2, nonneg=True)
    price = cp.Variable()
    h = cp.sum_squares(cp.multiply(np.sqrt(a), d))
    v = a@p.A+2*cp.multiply(a, d)@p.B+h*p.C
    problem = cp.Problem(cp.Minimize(price), [d >= -1., d <= 1.,
                         v+lam*(b-p.price)/36+nu*(k-p.meters) <= price])
    with warnings.catch_warnings(record=True) as notices:
        problem.solve(solver="CLARABEL", canon_backend="SCIPY", max_threads=1, max_iter=250,
                      time_limit=40., tol_gap_abs=1.e-10, tol_gap_rel=1.e-10, tol_feas=1.e-10)
    require(problem.status in ("optimal", "optimal_inaccurate"), "Flow price cone")
    return dict(mass=mass, shifts=integers(np.rint(D*np.clip(d.value, -1, 1))),
                lam=max(0, round(W*float(lam.value)/36)), nu=max(0, round(W*float(nu.value))),
                status=problem.status, warnings=[str(t.message) for t in notices])


def entropy_bound(p, b, k, flow):
    # A mass a_e on an orbit with c_e unordered pairs means a_e/(2c_e)
    # on each directed original comparison. Both marginals are equal.
    g = p.graph
    mass = flow["mass"]
    require(sum(mass) == W and min(mass) >= 0 and len(mass) == g.p, "Not a flow")
    incident = [0]*g.n
    for a, i, j in zip(mass, g.left, g.right):
        incident[i] += a
        incident[j] += a
    lam, nu = flow["lam"], flow["nu"]
    require(min(lam, nu) >= 0, "Negative resource price")
    v = [W*(lam*(b-int(c))+nu*(k-int(m))) for c, m in zip(p.price, p.meters)]
    entropy = F(0)
    for l, a in enumerate(mass):
        if not a:
            continue
        for i in [g.left[l], g.right[l]]:
            ratio = F(incident[i]*int(g.count[l]), a*int(g.size[i]))
            entropy += F(a, 2*W)*ln_low(ratio)
        row = exact_row(p, dict(pair=l, shift=flow["shifts"][l]), .05, "distance")
        v = [u+a*t for u, t in zip(v, row)]
    bound = F(max(v), W**2)
    require(bound > 0, "Nonpositive price")
    return (ln_low(F(20))+entropy)/bound


def make_proof(p, b, k):
    n, y, t, info = conic(p, b, k)
    g = p.graph
    d = Decisions(g)
    w = n/WEIGHT
    v = np.array(y, dtype=float)/GRID
    f = p.project(w)[0]
    require(min(f) > 0, "Blind exponential plan")
    both = np.tile(f, 2)
    diff = v[d.i]-v[d.j]
    while max(d.sum(np.exp(-t*both-diff))) > .05:
        t *= 1.0000001
    t = ceil(t*(1+1e-8)*GRID)
    # The Perron vector suggests a reversible flow. The certificate only
    # needs a nonnegative symmetric flow, with no stationarity tolerance.
    logw = v[g.left]+v[g.right]-f*(t/GRID)
    mass = multipliers(g.count*np.exp(logw-max(logw)))
    flow = flow_prices(p, b, k, mass)
    e = (t/GRID)*both
    # Preserve the physical offset when changing precision. The margin
    # (4 e + 2 log(v_i/v_j))/sqrt(8 e) scales with sqrt(K).
    a = (4*e+2*diff)/np.sqrt(8*e)
    scale = d.fixed_direction(a, 0.)[0]
    needed = (t/GRID)*8/(scale**2*SCALE)
    return dict(n=integers(n), y=y, exposure=t, flow=flow,
                fixed_K=[floor(needed*(1-2e-8)*GRID), ceil(needed*(1+2e-8)*GRID)]), info


def evaluate(p, b, k, proof):
    n, y, t = proof["n"], proof["y"], F(proof["exposure"], GRID)
    g = p.graph
    require(sum(n) == WEIGHT and primal(p, n, .05, "distance", b=b, k=k) > 0
            and len(y) == g.n, "PF primal")
    f = exact_values(p, n)
    low, high = entropy_bound(p, b, k, proof["flow"]), t
    require(low <= high, "Reversed exponential interval")
    risks = [[0]*g.n for _ in range(3)]
    left, right = [F(x, GRID) for x in proof["fixed_K"]]
    for h, (i, j, copies) in enumerate(zip(g.left, g.right, g.count)):
        a = f[h]*t
        for u, v in [(i, j), (j, i)]:
            ratio = F(y[u]-y[v], GRID)
            risks[0][u] += int(copies)*decay(a+ratio)[1]
            require(4*a+2*ratio > 0, "Negative margin")
            margin2 = (4*a+2*ratio)**2/(8*a)*E/(8*t)
            risks[1][u] += int(copies)*tails(root(margin2*left)[1])[0]*S
            risks[2][u] += int(copies)*tails(root(margin2*right)[0])[1]*S
    signs = [all(x*20 <= S*int(m) for x, m in zip(r, g.size)) for r in risks]
    require(signs == [True, False, True], f"Invalid fixed-threshold or exponential bound {signs}")
    bounds = fixed(p, n)[0]
    require(bounds["k_low"] <= right, "Retuning inconsistent")
    return dict(lower=as_lower(8*low/E), upper=as_upper(8*high/E), width=as_upper(high/low-1),
                same_low=as_lower(left), same_high=as_upper(right), tuned=bounds)


def study(base, check=False):
    out = base/"exponential"
    if not check:
        out.mkdir(exist_ok=False)
    original = inputs(FILES)
    summaries = []
    for name, p, g in all_inputs(base/"grid"):
        if name.startswith("all"):
            continue
        path = out/(name+".json.gz")
        data = read(path) if check else []
        for j, r in enumerate(g["rows"]):
            b, k = r["b"], r["k"]
            if check:
                v = data[j]
                require((b, k) == (v["b"], v["k"]) and
                        evaluate(p, b, k, v["proof"]) == v["result"], "Exponential validation")
            else:
                start = perf_counter()
                proof, ctl = make_proof(p, b, k)
                v = dict(b=b, k=k, proof=proof, model=ctl, result=evaluate(p, b, k, proof),
                         seconds=perf_counter()-start)
                data.append(v)
            require(v["result"]["tuned"]["k_high"] >= r["targets"][0]["joint"]["k_low"],
                    "Better than optimized Gaussian lower bound")
            summaries.append(v["result"]["width"])
        if not check:
            save(path, data)
        print(name, max(t["result"]["width"] for t in data), flush=True)
    require(len(summaries) == 192 and inputs(FILES) == original, "Study coverage")
    status = dict(software=original, cases=len(summaries), max_width=max(summaries))
    if check:
        require(read(out/"status.json") == status, "Comparison version")
    else:
        save(out/"status.json", status)


if __name__ == "__main__":
    args = ArgumentParser(description=__doc__)
    args.add_argument("base", type=Path)
    args.add_argument("--verify", action="store_true")
    a = args.parse_args()
    with threadpool_limits(limits=1):
        study(a.base, a.verify)
