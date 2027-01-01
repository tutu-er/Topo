"""The best tree over a pool of lines: local search, then the tree MIQP from its answer."""
from __future__ import annotations

from itertools import combinations
import math
import time

import gurobipy as gp
import numpy as np

from .. import config
from .model import BOUND_PU, Fitter, env, factor_scaled
from .sets import basis, canonical, compatible, crossing_map, lines_of
from .solvelog import note, record


def local_search(fitter, crosses, start, deadline):
    """Take the best single step (remove a line, or add one and drop what it crosses) while one lowers the score.
    crosses: {line of the pool: the lines it crosses}. Returns (the lines, crit)."""
    S = frozenset(C for C in start if C in crosses)
    best = fitter.crit(S)
    while time.perf_counter() < deadline:
        move, move_value = None, best-config.SEARCH_TOL
        for C in crosses:
            T = S-{C} if C in S else (S-crosses[C]) | {C}
            value = fitter.crit(T)
            if value < move_value:
                move, move_value = T, value
            if time.perf_counter() > deadline:
                break
        if move is None:
            break
        S, best = move, move_value
    return S, best


def response_bounds(model, supports, A, c, const, d, level, seconds):
    """Upper bounds on each meter's total r and total x (2 x n) over every fit, tree or not, that scores at most `level`
    with no price: each the maximum of a linear function over an ellipsoid. None when no fit scores that low."""
    K, n = len(supports), model.n
    member = np.array([[i in C for i in range(n)] for C in supports], float)
    out = np.tile(BOUND_PU*member.sum(0), (2, 1))
    rhs = model.N*level-const
    roundoff = 1e-9*(1.+abs(model.N*level)+abs(const))
    if rhs < -roundoff:
        return None
    if rhs <= roundoff:                               # only the exact fit would pass: keep the plain bounds
        return out[0], out[1]
    t0 = time.perf_counter()
    deadline = t0+seconds
    with gp.Model(env=env()) as m:
        for key, value in dict(Threads=1, OutputFlag=0, NumericFocus=2).items():
            m.setParam(key, value)
        phi = m.addMVar(2*K, lb=0., ub=BOUND_PU*d)
        inv = np.where(d > 0, 1./np.where(d > 0, d, 1.), 0.)
        res = m.addMVar(len(c), lb=-gp.GRB.INFINITY)
        m.addConstr(res == A@phi-c)
        m.addConstr(res@res <= rhs)
        for block in (0, 1):
            for i in range(n):
                left = deadline-time.perf_counter()
                if left <= 0:
                    note("bounds", 9, 2*n, time.perf_counter()-t0, reached=block*n+i)
                    return out[0], out[1]
                m.setParam("TimeLimit", left)
                ks = [block*K+k for k in np.flatnonzero(member[:, i]) if d[block*K+k] > 0]
                m.setObjective(gp.quicksum(inv[k]*phi[k] for k in ks), gp.GRB.MAXIMIZE)
                m.optimize()
                if m.Status == gp.GRB.INFEASIBLE:
                    note("bounds", 3, 2*n, time.perf_counter()-t0, reached=block*n+i)
                    return None
                if m.Status == gp.GRB.OPTIMAL:
                    try:
                        upper = m.ObjBound
                    except gp.GurobiError:
                        continue
                    if np.isfinite(upper) and upper >= 0.:
                        out[block, i] = min(out[block, i], config.BOUND_SLACK*upper+1e-9)
    note("bounds", 2, 2*n, time.perf_counter()-t0, reached=2*n)
    return out[0], out[1]


def _claim(status, bound, known):
    """The MIQP's status and lower bound after a check against the known tree's score: a claim that the known tree
    contradicts (no tree at all, or a higher bound) is a numerical failure (NUMERIC, no bound)."""
    if (status in (gp.GRB.NUMERIC, gp.GRB.INFEASIBLE, gp.GRB.CUTOFF)
            or bound is not None and bound > known+config.CLAIM_TOL*(1.+abs(known))):
        return gp.GRB.NUMERIC, None
    return status, None if bound is None else min(bound, known)


def tree_miqp(model, pool, seconds, warm, known, extra=None):
    """min over the laminar subsets T of `pool` of ||A phi - c||^2 / N + sum over C in T of (alpha + extra_C), phi the
    scaled r and x of the lines, each at most its bound times the line's binary. It starts from the tree `warm`, whose
    score `known` (crit) tightens the bounds first. Returns dict(family, status, bound, seconds)."""
    started, leaves, extra = time.perf_counter(), model.leaves, extra or {}
    lines = list(lines_of(pool, leaves))
    supports = canonical([*basis(leaves), *lines])
    pos = {C: k for k, C in enumerate(supports)}
    K = len(supports)
    A, c, const, d = factor_scaled(*model.gram(supports), model.yy)
    inv = np.where(d > 0, 1./np.where(d > 0, d, 1.), 0.)
    level = known+1e-9*(1.+abs(known))
    chosen = set(lines_of(warm, leaves)) & set(lines)
    fam = canonical([*basis(leaves), *chosen])
    fit = Fitter(model, fam, extra)
    _, theta = fit.rss(fam)
    if all(compatible(C, D) for C, D in combinations(chosen, 2)):
        known = min(known, fit.crit(chosen))
    rbar, xbar = np.full(K, BOUND_PU), np.full(K, BOUND_PU)
    sums = response_bounds(model, supports, A, c, const, d, level, .25*seconds)
    if sums is not None:                                    # None: contradicted by the known tree, so solve without them
        for k, C in enumerate(supports):
            meters = [i for i in C if i < model.n]
            if meters:
                rbar[k], xbar[k] = min(BOUND_PU, sums[0][meters].min()), min(BOUND_PU, sums[1][meters].min())
    with gp.Model(env=env()) as m:
        for key, value in dict(Threads=1, TimeLimit=max(.01, seconds-(time.perf_counter()-started)),
                               MIPGap=config.TREE_GAP, MIPGapAbs=config.TREE_GAP_ABS, Seed=config.SOLVER_SEED).items():
            m.setParam(key, value)
        ub = np.r_[rbar, xbar]*d                                    # scaled r of every support, then x
        phi = m.addMVar(2*K, lb=0., ub=ub)
        on = {C: m.addVar(vtype=gp.GRB.BINARY) for C in lines}
        for C, v in on.items():
            m.addConstr(phi[pos[C]] <= ub[pos[C]]*v)
            m.addConstr(phi[K+pos[C]] <= ub[K+pos[C]]*v)
        for C, D in combinations(lines, 2):
            if not compatible(C, D):
                m.addConstr(on[C]+on[D] <= 1)
        for W in [*lines, tuple(range(leaves))]:                    # a node of w leaves holds at most w - 2 lines
            inside = [on[C] for C in lines if set(C) < set(W)]
            if inside:
                m.addConstr(gp.quicksum(inside) <= len(W)-2)
        if sums is not None:
            for i in range(model.n):
                rows = [k for k, C in enumerate(supports) if i in C]
                m.addConstr(gp.quicksum(inv[k]*phi[k] for k in rows) <= sums[0][i])
                m.addConstr(gp.quicksum(inv[K+k]*phi[K+k] for k in rows) <= sums[1][i])
        res = m.addMVar(len(c), lb=-gp.GRB.INFINITY)
        m.addConstr(res == A@phi-c)
        if any(x < 0. for x in extra.values()):
            raise ValueError("a line's extra price is negative")
        m.setObjective((res@res+const)/model.N+gp.quicksum((model.alpha+extra.get(C, 0.))*v for C, v in on.items()))
        start = np.zeros(2*K)
        for k, C in enumerate(fam):
            start[pos[C]], start[K+pos[C]] = theta[k], theta[len(fam)+k]
        phi.Start = np.minimum(start*d, ub)
        for C, v in on.items():
            v.Start = float(C in chosen)
        m.optimize()
        record("tree", m, len(lines), model.N/2)
        try:
            bound = float(m.ObjBound)
        except gp.GurobiError:
            bound = None
        if bound is not None and (not np.isfinite(bound) or abs(bound) >= gp.GRB.INFINITY):
            bound = None
        status, bound = _claim(int(m.Status), bound, known)
        family = canonical([*basis(leaves), *(C for C in lines if on[C].X > .5)]) if m.SolCount else None
    return dict(status=status, bound=bound, family=family, seconds=time.perf_counter()-started)


def solve(model, pool, starts, seconds, extra=None):
    """The best tree found over `pool`: a timed local search from the empty tree and from each start, the best of them to
    convergence; the tree MIQP from it; its tree, when better, to convergence too. Returns (lines, dict(status, bound,
    crit, seconds, closed)): bound the MIQP's over this pool, closed whether it meets the tree's score to the MIQP's gap.
    An "optimum" that one local step still improves is a numerical failure."""
    lines = lines_of(pool, model.leaves)
    fitter, crosses = Fitter(model, lines, extra), crossing_map(lines)
    per = config.START_SECONDS*(1 if model.n <= config.LARGE_N else 2)
    tried, stopped, t0 = [], 0, time.perf_counter()
    for s in [frozenset(), *starts]:
        deadline = time.perf_counter()+per
        tried.append(local_search(fitter, crosses, s, deadline))
        stopped += time.perf_counter() >= deadline
    note("local", 9 if stopped else 2, len(tried), time.perf_counter()-t0, stopped=stopped)
    chosen, value = local_search(fitter, crosses, min(tried, key=lambda x: x[1])[0], math.inf)
    r = tree_miqp(model, lines, seconds, chosen, value, extra)
    status, bound = r["status"], r["bound"]
    if r["family"] is not None:
        found = frozenset(lines_of(r["family"], model.leaves))
        found_value = fitter.crit(found)
        if found_value < value:
            chosen, value = local_search(fitter, crosses, found, math.inf)
            if status == gp.GRB.OPTIMAL and value < found_value-config.TREE_GAP*abs(found_value):
                status, bound = gp.GRB.NUMERIC, None
    if bound is not None and bound > value+config.CLAIM_TOL*(1.+abs(value)):
        status, bound = gp.GRB.NUMERIC, None
    if bound is not None:
        bound = min(bound, value)
    tolerance = max(config.TREE_GAP_ABS, config.TREE_GAP*abs(value))
    return lines_of(chosen, model.leaves), dict(
        status=int(status), bound=bound, crit=value, pool=len(lines), seconds=r["seconds"],
        closed=status in (gp.GRB.OPTIMAL, gp.GRB.TIME_LIMIT) and bound is not None and value-bound <= tolerance)
