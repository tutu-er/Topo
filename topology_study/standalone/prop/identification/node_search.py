"""One node of a tree: the best line that joins two or more of its children.

Up to config.ENUMERATE_UP_TO children every union is scored; beyond it the node MIQP chooses the children. Line
generation (`best_new_line`) and the swaps (`swap_lines`) use both; so do the questions and the line test."""
from __future__ import annotations

from itertools import combinations
import math

import gurobipy as gp
import numpy as np

from .. import config
from .model import BOUND_PU, Fitter, env, factor_scaled
from .sets import basis, canonical, children, lines_of, unions
from .solvelog import record

CHUNK = 200                     # unions scored with one Gram matrix


def columns(model, family):
    """The fit's columns of the lines in `family`, one value per reading, divided by sigma: every r, then every x."""
    cols = {"p": [], "q": []}
    for C in family:
        w = np.array([float(i in C) for i in range(model.n)])
        w -= model.gamma*w.mean()
        for which in ("p", "q"):
            cols[which].append(np.outer(2*model.flow(C, which), w).ravel())
    return np.column_stack(cols["p"]+cols["q"])/np.sqrt(model.sigma2)


def node_miqp(model, tree, kids, seconds, start=None, exclude=()):
    """The best line above 2 to len(kids) - 1 of a node's children `kids`, the tree's other lines refitted: a binary z_a
    per child, the new line's r and x, and their products with z_a z_b by McCormick's inequalities (exact at binary z).
    start: children to begin from; exclude: sets of children that are not allowed. Returns (line, crit, Gurobi's status, its
    lower bound or None)."""
    leaves, c = model.leaves, len(kids)
    family = canonical([*basis(leaves), *lines_of(tree, leaves)])
    K = len(family)
    pairs = [(a, b) for a in range(c) for b in range(a, c)]
    meters = [[i for i in kid if i < model.n] for kid in kids]
    new = {"p": [], "q": []}
    for a, b in pairs:                                     # the response when children a and b are both behind the line
        for which in ("p", "q"):
            X = np.zeros((model.T, model.n))
            X[:, meters[a]] += 2*model.flow(kids[b], which)[:, None]
            if a != b:
                X[:, meters[b]] += 2*model.flow(kids[a], which)[:, None]
            X -= model.gamma*X.mean(1, keepdims=True)
            new[which].append(X.ravel()/np.sqrt(model.sigma2))
    F = np.column_stack([columns(model, family), *new["p"], *new["q"]])
    y = model.Yt.ravel()/np.sqrt(model.sigma2)
    A, cvec, const, d = factor_scaled(F.T@F, F.T@y, model.yy)
    n_pairs = len(pairs)
    du, dv = d[2*K:2*K+n_pairs], d[2*K+n_pairs:]
    with gp.Model(env=env()) as m:
        for key, value in dict(Threads=config.SOLVER_THREADS, TimeLimit=max(.01, seconds), MIPGap=config.TREE_GAP,
                               Seed=config.SOLVER_SEED).items():
            m.setParam(key, value)
        theta = m.addMVar(2*K, lb=0., ub=BOUND_PU*d[:2*K])
        rx = m.addMVar(2, lb=0., ub=BOUND_PU)
        z = m.addMVar(c, vtype=gp.GRB.BINARY)
        u, v = m.addMVar(n_pairs, lb=0., ub=BOUND_PU*du), m.addMVar(n_pairs, lb=0., ub=BOUND_PU*dv)
        m.addConstr(z.sum() >= 2)
        m.addConstr(z.sum() <= c-1)
        for E in exclude:                                  # differ from E in at least one child
            E = set(E)
            m.addConstr(gp.quicksum(1-z[a] for a in E)+gp.quicksum(z[a] for a in range(c) if a not in E) >= 1)
        if start is not None:
            z.Start = np.array([1. if a in set(start) else 0. for a in range(c)])
        for k, (a, b) in enumerate(pairs):
            for w, coef, s in ((u, rx[0], du[k]), (v, rx[1], dv[k])):     # w = s r z_a z_b
                m.addConstr(w[k] <= s*coef)
                m.addConstr(w[k] <= s*BOUND_PU*z[a])
                m.addConstr(w[k] <= s*BOUND_PU*z[b])
                if a == b:
                    m.addConstr(w[k] >= s*coef-s*BOUND_PU*(1-z[a]))
                else:
                    m.addConstr(w[k] >= s*coef-s*BOUND_PU*(2-z[a]-z[b]))
        res = m.addMVar(len(cvec), lb=-gp.GRB.INFINITY)
        m.addConstr(res == A[:, :2*K]@theta+A[:, 2*K:2*K+n_pairs]@u+A[:, 2*K+n_pairs:]@v-cvec)
        lines = sum(1 for C in family if 1 < len(C) < leaves)
        m.setObjective((res@res+const)/model.N+model.alpha*(lines+1))
        m.optimize()
        record("node", m, c, model.N/2)
        status, line, value, bound = int(m.Status), None, None, None
        if m.SolCount:
            line = tuple(sorted(i for a in range(c) if z.X[a] > .5 for i in kids[a]))
            value = float(m.ObjVal)
        if status in (gp.GRB.OPTIMAL, gp.GRB.TIME_LIMIT):
            try:
                bound = float(m.ObjBound) if abs(float(m.ObjBound)) < gp.GRB.INFINITY else None
            except (gp.GurobiError, AttributeError):
                pass
    return line, value, status, bound


def quick_union(model, tree, kids, tol, forbid=None):
    """A start for the node MIQP: the best pair of children, then one child more or fewer while that lowers the score by
    more than tol (crit). `forbid` is never returned. A set of children, or None."""
    tree = lines_of(tree, model.leaves)
    family = canonical([*basis(model.leaves), *tree])
    there, d = set(family), len(kids)
    line = lambda S: tuple(sorted(i for a in S for i in kids[a]))

    def best_of(cands):
        cands = [S for S in cands if 2 <= len(S) <= d-1 and S != forbid and line(S) not in there]
        if not cands:
            return None, math.inf
        fit = Fitter(model, [*family, *(line(S) for S in cands)])
        return min(((S, fit.crit([*tree, line(S)])) for S in cands), key=lambda x: x[1])

    S, value = best_of([frozenset(p) for p in combinations(range(d), 2)])
    while S is not None:
        T, v = best_of([S ^ {a} for a in range(d)])
        if T is None or v >= value-tol:
            break
        S, value = T, v
    return S


def best_new_line(model, tree):
    """Line generation: the line whose addition lowers the score most over all nodes, or None. The node price is not
    charged here but in the Re-selection, so a line that explains the readings is always found."""
    leaves, tol = model.leaves, config.PRICING_TOL
    tree = lines_of(tree, leaves)
    family = canonical([*basis(leaves), *tree])
    there, current = set(family), Fitter(model, family).crit(tree)
    best, gain = None, 0.
    for kids in children(family, leaves).values():
        if len(kids) < 3:
            continue
        if len(kids) > config.ENUMERATE_UP_TO:
            line, *_ = node_miqp(model, tree, kids, config.NODE_SECONDS, start=quick_union(model, tree, kids, tol))
            candidates = [] if line is None else [line]
        else:
            candidates = [U for U in unions(kids) if U not in there]
        for k in range(0, len(candidates), CHUNK):
            part = candidates[k:k+CHUNK]
            fit = Fitter(model, [*family, *part])
            for U in part:
                g = current-fit.crit([*tree, U])
                if g > max(gain, tol):
                    best, gain = U, g
    return best


def swap_lines(model, tree):
    """One sweep: each line, the largest first, is taken out and replaced by the best line of the same node when that scores
    lower. Returns (tree, [dict(old, new, gain in H, children)])."""
    leaves, swaps = model.leaves, []
    tree = list(lines_of(tree, leaves))
    current = Fitter(model, tree).crit(tree)
    for L in sorted(tree, key=lambda C: (-len(C), C)):
        if L not in tree:                                  # an earlier swap of this sweep replaced it
            continue
        rest = [C for C in tree if C != L]
        family = canonical([*basis(leaves), *rest])
        parent = min((v for v in family if set(L) < set(v)), key=len)
        kids = children(family, leaves)[parent]
        if len(kids) > config.ENUMERATE_UP_TO:
            line, *_ = node_miqp(model, rest, kids, config.NODE_SECONDS,
                                 start={a for a, kid in enumerate(kids) if set(kid) <= set(L)})
            candidates = [] if line is None else [line]
        else:
            candidates = unions(kids)
        best, value = L, current
        for k in range(0, len(candidates), CHUNK):
            part = candidates[k:k+CHUNK]
            fit = Fitter(model, [*family, *part])
            for U in part:
                v = fit.crit([*rest, U])
                if v < value-config.PRICING_TOL:
                    best, value = U, v
        if best != L:
            tree = [*rest, best]
            swaps.append(dict(old=list(L), new=list(best), gain=(current-value)*model.N/2, children=len(kids)))
            current = value
    return lines_of(tree, leaves), swaps
