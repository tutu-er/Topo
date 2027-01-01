"""Local search, and node pricing (draft v17: the incumbent of eq. (9), and eq. (10) with Lemma 2).

Pricing asks, at every node of a tree, for the best new line: a union of 2 to c-1 of its c children. Nodes with at most
`max_children` children (K = 9 in identify.Settings) are enumerated (every union fitted); wider nodes are solved by
`node_miqp`, which uses the same feasible lines. The certificate is
for single lines only (two lines can pay together when neither pays alone: draft Remark 1), and it is complete only when
every node was enumerated or its lower bound excludes an improvement larger than the stated tolerance.
"""
from __future__ import annotations

import math
import time

import gurobipy as gp
import numpy as np

from . import solvelog
from .model import BOUND, Fitter, env, factor_scaled
from .sets import basis, canonical, children, lines_of, unions


PRICING_TOL = 1e-7     # absolute improvement in crit; H improves by N/2 times this amount
THREADS = 1            # Gurobi threads per node MIQP (identify and main_cases.one set it from Settings.node_threads)
SOLVES = []            # every node MIQP of this process: (children, seconds, status, relative gap), for the rows;
                       # main_cases.one empties it before each arm (2026-12-03: does the node MIQP converge?)
LOG = None             # a file for Gurobi's log of every node MIQP (diagnostics only)


def _record(m, c):
    """Note a finished node MIQP in SOLVES: its children, seconds, status (2 proved, 9 time limit) and gap."""
    gap = None
    if m.SolCount:
        try:
            gap = float(m.MIPGap)
        except (gp.GurobiError, AttributeError):
            pass
    SOLVES.append((c, round(float(m.Runtime), 1), int(m.Status), None if gap is None else round(gap, 6)))


def _params(m, seconds, seed):
    """The node MIQP's Gurobi settings: THREADS threads, the time limit, gap 1e-4, the seed; LOG when set."""
    for key, value in dict(Threads=THREADS, TimeLimit=max(.01, seconds), MIPGap=1e-4, Seed=seed).items():
        m.setParam(key, value)
    if LOG:
        m.setParam("OutputFlag", 1)
        m.setParam("LogFile", LOG)


def local_search(fitter, crosses, start, deadline, require=()):
    """Best-improvement search over trees made of the lines in `crosses` (a crossing_map). A move removes one line, or
    adds one and removes the lines it crosses; it must keep a line of every `require` group. With deadline = inf it
    runs until no move lowers the score: the value of every candidate line is checked (converged). Returns (lines,
    crit)."""
    ok = lambda S: all(any(C in S for C in group) for group in require)
    S = frozenset(C for C in start if C in crosses)
    best = fitter.crit(S)
    while time.perf_counter() < deadline:
        move, move_value = None, best-1e-12
        for C in crosses:
            T = S-{C} if C in S else (S-crosses[C]) | {C}
            if ok(T):
                value = fitter.crit(T)
                if value < move_value:
                    move, move_value = T, value
            if time.perf_counter() > deadline:
                break
        if move is None:
            break
        S, best = move, move_value
    return S, best


def columns(model, family):
    """Explicit columns (N x 2K) of the supports, under M and divided by sigma: r columns, then x columns, each twice
    the line's flow (LinDistFlow on V^2: 2 P_C r_C + 2 Q_C x_C, as Model.gram)."""
    cols = {"p": [], "q": []}
    for C in family:
        w = np.array([float(i in C) for i in range(model.n)])
        w -= model.gamma*w.mean()
        for which in ("p", "q"):
            cols[which].append(np.outer(2*model.flow(C, which), w).ravel())
    return np.column_stack(cols["p"]+cols["q"])/np.sqrt(model.sigma2)


def node_miqp(model, tree, kids, seconds, seed=7, *, return_bound=False, exclude=(), start=None):
    """Eq. (10) at one node as an MIQP: the best union of 2 to c-1 of the node's children `kids`, with every
    coefficient of the tree refitted. z_a = 1 when child a is in the new line. The new line's coefficient r enters as
    u_ab = r z_a z_b (a <= b): meter rows of child a see the flow of child b and vice versa. McCormick inequalities make
    u_ab equal to r z_a z_b at binary z, so the fit stays linear; x likewise with v_ab. The columns enter scaled
    (model.factor_scaled), as in the tree MIQP: phi = d theta, and u_ab, v_ab likewise, so each McCormick inequality
    carries its column's d.
    exclude: unions (as sets of child indices) the solve may not pick, one no-good cut each; with the best union
    excluded, the solve is the node's flip test: the best other union and a lower bound on every other union.
    start: a union (set of child indices) given to Gurobi as the binaries' start; it changes no result, only speed.
    Returns (line or None, objective or None, status). With return_bound=True, append the
    lower bound for the best single addition at this node, also when no incumbent was found."""
    leaves, c = model.leaves, len(kids)
    family = canonical([*basis(leaves), *lines_of(tree, leaves)])
    K = len(family)
    pairs = [(a, b) for a in range(c) for b in range(a, c)]
    meters = [[i for i in kid if i < model.n] for kid in kids]
    new = {"p": [], "q": []}
    for a, b in pairs:                                     # column of u_ab (and of v_ab), under M, divided by sigma
        for which in ("p", "q"):
            X = np.zeros((model.T, model.n))
            X[:, meters[a]] += 2*model.flow(kids[b], which)[:, None]          # 2 P r, 2 Q x (as Model.gram)
            if a != b:
                X[:, meters[b]] += 2*model.flow(kids[a], which)[:, None]
            X -= model.gamma*X.mean(1, keepdims=True)
            new[which].append(X.ravel()/np.sqrt(model.sigma2))
    F = np.column_stack([columns(model, family), *new["p"], *new["q"]])
    y = model.Yt.ravel()/np.sqrt(model.sigma2)
    A, cvec, const, d = factor_scaled(F.T@F, F.T@y, model.yy)
    P = len(pairs)
    du, dv = d[2*K:2*K+P], d[2*K+P:]
    with gp.Model(env=env()) as m:
        _params(m, seconds, seed)
        theta = m.addMVar(2*K, lb=0., ub=BOUND*d[:2*K])    # the tree's r and x, scaled
        rx = m.addMVar(2, lb=0., ub=BOUND)                 # the new line's r and x
        z = m.addMVar(c, vtype=gp.GRB.BINARY)
        u, v = m.addMVar(P, lb=0., ub=BOUND*du), m.addMVar(P, lb=0., ub=BOUND*dv)
        m.addConstr(z.sum() >= 2)
        m.addConstr(z.sum() <= c-1)
        for E in exclude:                                  # no-good cut: differ from E in at least one child
            E = set(E)
            m.addConstr(gp.quicksum(1-z[a] for a in E)+gp.quicksum(z[a] for a in range(c) if a not in E) >= 1)
        if start is not None:
            z.Start = np.array([1. if a in set(start) else 0. for a in range(c)])
        for k, (a, b) in enumerate(pairs):
            for w, coef, s in ((u, rx[0], du[k]), (v, rx[1], dv[k])):     # w = s * (r z_a z_b)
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
        _record(m, c)
        solvelog.record("node", m, c, model.N/2)       # phase N: step, incumbent, bound, gap in H (logging only)
        status = int(m.Status)
        line, value = None, None
        if m.SolCount:
            line = tuple(sorted(i for a in range(c) if z.X[a] > .5 for i in kids[a]))
            value = float(m.ObjVal)
        if not return_bound:
            return line, value, status
        bound = None
        if status in (gp.GRB.OPTIMAL, gp.GRB.TIME_LIMIT):
            try:
                raw_bound = float(m.ObjBound)
                if abs(raw_bound) < gp.GRB.INFINITY:
                    bound = raw_bound
            except (gp.GurobiError, AttributeError):
                pass
        return line, value, status, bound


def node_miqp_multi(model, tree, kids, seconds, lines=2, seed=7, *, gamma=0., exclude=(), start=None):
    """Up to `lines` new sibling lines at one node in one solve: disjoint unions, each of 2 to c-1 of the node's
    children (or unused), with every coefficient of the tree refitted. Lines that pay only together (draft Remark 1),
    such as several root lines leaving one junction, are found jointly; one line at a time, the union of all of them
    can be the best single line and block them.
    Because the new lines are disjoint, each product column (pair of children a, b) belongs to at most one line, so the
    columns are those of node_miqp and the response is sum_l w^l_ab with w^l_ab = r_l z^l_a z^l_b (McCormick, as there).
    Each used line pays the line price and, with gamma > 0, node_price. Symmetry: line l+1 is used only if line l is,
    and its smallest child comes after line l's. exclude: sets of lines (each a set of child indices) that the solve
    may not return, one no-good cut each (the two-line flip test of node_study.pair_test). start: the lines (sets of
    child indices, by smallest child) given to Gurobi as the binaries' start; it changes no result, only speed.
    Returns (list of new lines, objective in crit units, status, lower bound or None)."""
    leaves, c, L = model.leaves, len(kids), lines
    family = canonical([*basis(leaves), *lines_of(tree, leaves)])
    K = len(family)
    pairs = [(a, b) for a in range(c) for b in range(a, c)]
    meters = [[i for i in kid if i < model.n] for kid in kids]
    new = {"p": [], "q": []}
    for a, b in pairs:
        for which in ("p", "q"):
            X = np.zeros((model.T, model.n))
            X[:, meters[a]] += 2*model.flow(kids[b], which)[:, None]          # 2 P r, 2 Q x (as Model.gram)
            if a != b:
                X[:, meters[b]] += 2*model.flow(kids[a], which)[:, None]
            X -= model.gamma*X.mean(1, keepdims=True)
            new[which].append(X.ravel()/np.sqrt(model.sigma2))
    F = np.column_stack([columns(model, family), *new["p"], *new["q"]])
    y = model.Yt.ravel()/np.sqrt(model.sigma2)
    A, cvec, const, d = factor_scaled(F.T@F, F.T@y, model.yy)
    P = len(pairs)
    du, dv = d[2*K:2*K+P], d[2*K+P:]
    extra = node_price(model, c, gamma)
    with gp.Model(env=env()) as m:
        _params(m, seconds, seed)
        theta = m.addMVar(2*K, lb=0., ub=BOUND*d[:2*K])
        z = m.addMVar((L, c), vtype=gp.GRB.BINARY)
        used = m.addMVar(L, vtype=gp.GRB.BINARY)
        rx = m.addMVar((L, 2), lb=0., ub=BOUND)
        u, v = m.addMVar((L, P), lb=0.), m.addMVar((L, P), lb=0.)
        m.addConstr(used.sum() >= 1)
        for a in range(c):
            m.addConstr(z[:, a].sum() <= 1)                                  # disjoint lines
        for l in range(L):
            m.addConstr(z[l, :].sum() >= 2*used[l])
            m.addConstr(z[l, :].sum() <= (c-1)*used[l])
            m.addConstr(rx[l, 0] <= BOUND*used[l])
            m.addConstr(rx[l, 1] <= BOUND*used[l])
            if l > 0:
                m.addConstr(used[l] <= used[l-1])
                for a in range(c):                                           # min child of line l > min of l-1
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
        if start is not None:
            order = sorted((set(Sx) for Sx in start), key=min)[:L]
            z.Start = np.array([[1. if l < len(order) and a in order[l] else 0. for a in range(c)] for l in range(L)])
            used.Start = np.array([1. if l < len(order) else 0. for l in range(L)])
        for config in exclude:                       # in the solve's order (by smallest child); lines beyond it unused
            order = sorted((set(Sx) for Sx in config), key=min)
            m.addConstr(gp.quicksum((1-z[l, a]) if l < len(order) and a in order[l] else z[l, a]
                                    for l in range(L) for a in range(c)) >= 1)
        res = m.addMVar(len(cvec), lb=-gp.GRB.INFINITY)
        Au, Av = A[:, 2*K:2*K+P], A[:, 2*K+P:]
        m.addConstr(res == A[:, :2*K]@theta+sum(Au@u[l]+Av@v[l] for l in range(L))-cvec)
        old = sum(1 for C in family if 1 < len(C) < leaves)
        m.setObjective((res@res+const)/model.N+model.alpha*(old+used.sum())+extra*used.sum())
        m.optimize()
        _record(m, c)
        solvelog.record("node", m, c, model.N/2)       # phase N: step, incumbent, bound, gap in H (logging only)
        status = int(m.Status)
        found, value = [], None
        if m.SolCount:
            for l in range(L):
                if used.X[l] > .5:
                    found.append(tuple(sorted(i for a in range(c) if z.X[l, a] > .5 for i in kids[a])))
            value = float(m.ObjVal)
        bound = None
        if status in (gp.GRB.OPTIMAL, gp.GRB.TIME_LIMIT):
            try:
                raw = float(m.ObjBound)
                bound = raw if abs(raw) < gp.GRB.INFINITY else None
            except (gp.GurobiError, AttributeError):
                pass
        return found, value, status, bound


def node_price(model, children_count, gamma):
    """The extra price (crit units) of a line chosen among the 2^c - c - 2 unions of a node with c children:
    gamma ln(2^c - c - 2) in score units (the extended BIC of Chen and Chen, 2008). gamma = 0: no extra price."""
    if gamma <= 0:
        return 0.
    c = children_count
    return gamma*math.log(2**c-c-2)/(model.N/2)


def greedy_union(model, tree, kids, start=None):
    """The greedy baseline at a wide node (it shows what the exactness of the node MIQP adds): the best pair of
    children, or `start` (a set of child indices), then the best one-child addition or removal while one lowers crit
    by more than PRICING_TOL. Returns the line (its meters) or None. It gives no bound, so it never rules out a better
    union."""
    from itertools import combinations
    leaves = model.leaves
    tree = lines_of(tree, leaves)
    family = set(canonical([*basis(leaves), *tree]))
    d = len(kids)
    line = lambda S: tuple(sorted(i for a in S for i in kids[a]))

    def best_of(cands):
        cands = [S for S in cands if 2 <= len(S) <= d-1 and line(S) not in family]
        if not cands:
            return None, math.inf
        fit = Fitter(model, [*family, *(line(S) for S in cands)])
        return min(((S, fit.crit([*tree, line(S)])) for S in cands), key=lambda x: x[1])

    S, value = best_of([frozenset(start)]) if start else best_of([frozenset(p) for p in combinations(range(d), 2)])
    while S is not None:
        T, v = best_of([S ^ {a} for a in range(d)])
        if T is None or v >= value-PRICING_TOL:
            break
        S, value = T, v
    return None if S is None else line(S)


def best_addition(model, tree, max_children=9, node_seconds=60., chunk=200, *, wide_node_miqp=True, node_gamma=0.,
                  wide_greedy=False, node_warm=False, node_pairs=False, price_from=0):
    """Find an improving line compatible with the tree. A wide-node time limit can leave better lines untested.
    info["certified"] means all nodes exclude any single-line improvement larger than PRICING_TOL in crit.
    node_gamma > 0 charges a line found at a node with c > max_children children the extra price node_price(c): it must
    improve crit by more than that, and lines are ranked by their improvement less it. wide_greedy: greedy_union in place of the
    node MIQP at wide nodes (the baseline arm; such nodes stay unproved). node_warm: the node MIQP starts from the
    greedy union, so it returns a union at least as good as the greedy one.
    node_pairs: at a wide node, also the best two sibling lines in one solve (node_miqp_multi, started from the best
    single line), each paying its price; when the pair gains more than every single line, best is its first line and
    info["pair"] its second. Two cabinets side by side pay more together than apart, and their best single line can
    be a compromise across both that then blocks both (M2p_1 on 8 days, diagnostics/m2p1_sibling_check.py).
    price_from (W0-W2, 2026-12-17): 0 charges node_price at nodes of more than max_children children only (the method,
    W1); k > 0 charges it at every node of k or more children (W2: 3), so the statistical rule is set apart from the
    computational cutoff max_children (enumeration up to it, the node MIQP above it), which stays as it is.
    info["node_gains"] (logging only): every node whose best union lowers crit before the price, with that raw gain
    (H), the arm's price there (H), w_h = 0.5 ln(2^c - c - 2) (H, the registered price whatever the arm's), whether
    the arm's price kept it out, and the union itself when its gain is at most w_h or the arm's price;
    info["raw_best"] the best union before any price, info["best"] the accepted one with its raw gain and price."""
    leaves = model.leaves
    tree = lines_of(tree, leaves)
    family = canonical([*basis(leaves), *tree])
    current = Fitter(model, family).crit(tree)
    best, gain, pair = None, 0., None
    info = dict(enumerated=0, by_miqp=0, by_greedy=0, unproved=0, evaluated=0, tolerance=PRICING_TOL,
                wide_nodes=[], tree_crit=current, node_gamma=node_gamma, price_from=price_from)
    half = getattr(model, "N", None)          # crit -> H for the wide nodes' log (phase N; None in test doubles)
    half = None if half is None else half/2
    priced = (lambda c: c >= price_from) if price_from else (lambda c: c > max_children)
    log_nodes, raw_best, best_raw, best_extra = [], None, None, None

    def note(c, line, raw, extra):            # W0-W2 (logging only): a node's best union before the price
        nonlocal raw_best
        if half is None or line is None or raw <= PRICING_TOL:
            return
        gain_h, price_h, w = raw*half, extra*half, .5*math.log(2**c-c-2)
        e = dict(children=c, wide=c > max_children, gain_h=round(gain_h, 4), price_h=round(price_h, 4),
                 w_h=round(w, 4), priced_out=bool(raw-extra <= PRICING_TOL))
        if gain_h <= max(w, price_h)+1e-9:    # a union some rule keeps out: kept, to see whether it enters later
            e["line"] = list(line)
        log_nodes.append(e)
        if raw_best is None or gain_h > raw_best["gain_h"]:
            raw_best = dict(line=list(line), gain_h=round(gain_h, 4), children=c)

    for node, kids in children(family, leaves).items():
        if len(kids) < 3:
            continue
        # the wide-node price, at nodes of more than max_children children only (prune and the root swap likewise;
        # until 2026-12-02 it was charged at every node, so narrow nodes priced lines above basic's and prune's price);
        # with price_from at every node of price_from or more children (W2)
        extra = node_price(model, len(kids), node_gamma) if priced(len(kids)) else 0.
        if len(kids) > max_children and wide_greedy:       # the greedy baseline: no bound, never proved
            line = greedy_union(model, tree, kids)
            info["by_greedy"] += 1
            improves = False
            if line is not None:
                value = Fitter(model, [*family, line]).crit([*tree, line])
                improves = current-value-extra > PRICING_TOL
                if current-value-extra > max(gain, PRICING_TOL):
                    best, gain, pair = line, current-value-extra, None
                    best_raw, best_extra = current-value, extra
                note(len(kids), line, current-value, extra)
            info["unproved"] += not improves
            info["wide_nodes"].append(dict(node=node, children=len(kids), status="greedy", upper=None, bound=None,
                                           no_improvement=False,
                                           gain_h=None if line is None or half is None else (current-value)*half,
                                           price_h=None if half is None else extra*half))
            continue
        if len(kids) > max_children:                       # too wide to enumerate: the node MIQP
            if not wide_node_miqp:
                info["unproved"] += 1
                info["wide_nodes"].append(dict(node=node, children=len(kids), status="skipped",
                                               upper=None, bound=None, no_improvement=False))
                continue
            start = None
            if node_warm:
                g = greedy_union(model, tree, kids)
                start = {a for a, kid in enumerate(kids) if set(kid) <= set(g)} if g is not None else None
            line, _, status, bound = node_miqp(model, tree, kids, node_seconds, return_bound=True, start=start)
            info["by_miqp"] += 1
            # Any child union with both new coefficients set to zero attains this upper bound.
            upper = current+model.alpha
            improves = False
            if line is not None:
                value = Fitter(model, [*family, line]).crit([*tree, line])
                upper = min(upper, value)
                improves = current-value-extra > PRICING_TOL
                if current-value-extra > max(gain, PRICING_TOL):
                    best, gain, pair = line, current-value-extra, None
                    best_raw, best_extra = current-value, extra
                note(len(kids), line, current-value, extra)
            if node_pairs:                                 # two sibling lines that may pay only together
                first = {a for a, kid in enumerate(kids) if line is not None and set(kid) <= set(line)}
                found, _, _, _ = node_miqp_multi(model, tree, kids, node_seconds, lines=2, gamma=node_gamma,
                                                 start=[first] if first else None)
                info["by_pairs"] = info.get("by_pairs", 0)+1
                if len(found) == 2:
                    two = Fitter(model, [*family, *found]).crit([*tree, *found])
                    if current-two-2*extra > max(gain, PRICING_TOL):
                        best, gain, pair = found[0], current-two-2*extra, found[1]
                        best_raw, best_extra = current-two, 2*extra
            if bound is not None and bound > upper+PRICING_TOL:
                status, bound = gp.GRB.NUMERIC, None
            if bound is not None:
                bound = min(bound, upper)
            ruled_out = bound is not None and bound >= current-extra-PRICING_TOL and not improves
            info["unproved"] += not (improves or ruled_out)
            # gain_h, price_h (phase N, logging only): the best union's H gain before the wide-node price, and that
            # price, so the rows show where the price decided (0 < gain_h <= price_h: a line the price kept out)
            info["wide_nodes"].append(dict(node=node, children=len(kids), status=status, upper=upper, bound=bound,
                                           no_improvement=ruled_out,
                                           gain_h=None if half is None else (current-upper)*half,
                                           price_h=None if half is None else extra*half))
            continue
        info["enumerated"] += 1
        new = [U for U in unions(kids) if U not in set(family)]
        node_best, node_raw = None, 0.
        for k in range(0, len(new), chunk):
            part = new[k:k+chunk]
            fit = Fitter(model, [*family, *part])
            for U in part:
                info["evaluated"] += 1
                g = current-fit.crit([*tree, U])-extra
                if g > max(gain, PRICING_TOL):
                    best, gain, pair = U, g, None
                    best_raw, best_extra = g+extra, extra
                if g+extra > node_raw:
                    node_best, node_raw = U, g+extra
        note(len(kids), node_best, node_raw, extra)
    info.update(gain=gain, pair=pair, certified=best is None and info["unproved"] == 0, node_gains=log_nodes,
                raw_best=raw_best, best=None if best is None else list(best),
                best_raw_h=None if best is None or half is None else round(best_raw*half, 4),
                best_price_h=None if best is None or half is None else round(best_extra*half, 4))
    return best, info


def node_swap(model, tree, max_children=9, node_seconds=60., chunk=200, *, wide_node_miqp=True, keep=(),
              wide_greedy=False):
    """One pass of line swaps at their own nodes, largest lines first. Line L leaves the tree; its parent's children
    (L's children among them) are searched for the best union, which takes L's place when it lowers crit by more than
    PRICING_TOL. The number of lines and the node stay the same, so no price enters (node_price cancels). Pricing only
    adds lines: without this move a line one lateral too wide or too narrow stays whenever adding the right line does
    not pay its price. Nodes of at most max_children children are enumerated, wider ones solved by the node MIQP
    (started at L), or skipped without wide_node_miqp. Lines in `keep` (the anchors) stay.
    Returns (tree, info); info["swaps"] lists dict(old, new, gain in crit, children, by). info["unresolved"] lists the
    swaps that the wide nodes' solves do not rule out: the solver's gap (1e-4 of the objective) can exceed PRICING_TOL,
    so with the lower bound L a better swap of up to `left` = crit - L may remain (dict(line, children, status, left in
    crit, None without a bound)). It is a record; it changes no swap."""
    leaves = model.leaves
    tree = list(lines_of(tree, leaves))
    keep = set(map(tuple, keep))
    info = dict(swaps=[], enumerated=0, by_miqp=0, by_greedy=0, skipped=0, unresolved=[])
    current = Fitter(model, tree).crit(tree)
    for L in sorted(tree, key=lambda C: (-len(C), C)):
        if L not in tree or L in keep:
            continue
        rest = [C for C in tree if C != L]
        family = canonical([*basis(leaves), *rest])
        parent = min((v for v in family if set(L) < set(v)), key=len)
        kids = children(family, leaves)[parent]
        solved = None                                     # (status, lower bound) of a node MIQP
        if len(kids) > max_children and wide_greedy:      # the greedy baseline, started at L
            start = {a for a, kid in enumerate(kids) if set(kid) <= set(L)}
            line = greedy_union(model, rest, kids, start=start)
            info["by_greedy"] += 1
            candidates, by = ([] if line is None else [line]), "greedy"
        elif len(kids) > max_children and not wide_node_miqp:
            info["skipped"] += 1
            continue
        elif len(kids) > max_children:
            start = {a for a, kid in enumerate(kids) if set(kid) <= set(L)}
            line, _, *solved = node_miqp(model, rest, kids, node_seconds, start=start, return_bound=True)
            info["by_miqp"] += 1
            candidates, by = ([] if line is None else [line]), "miqp"
        else:
            info["enumerated"] += 1
            candidates, by = unions(kids), "enumeration"
        best, value = L, current
        for k in range(0, len(candidates), chunk):
            part = candidates[k:k+chunk]
            fit = Fitter(model, [*family, *part])
            for U in part:
                v = fit.crit([*rest, U])
                if v < value-PRICING_TOL:
                    best, value = U, v
        if solved is not None and (solved[1] is None or value-solved[1] > PRICING_TOL):
            info["unresolved"].append(dict(line=list(best), children=len(kids), status=solved[0],
                                           left=None if solved[1] is None else value-solved[1]))
        if best != L:
            tree = [*rest, best]
            info["swaps"].append(dict(old=list(L), new=list(best), gain=current-value, children=len(kids), by=by))
            current = value
    return lines_of(tree, leaves), info


def pair_swap(model, tree, max_children=9, node_seconds=60., *, node_gamma=0., min_meters=4):
    """The pair swap (2026-12-03, the user): line L leaves the tree and one node MIQP at its parent chooses up to two
    disjoint new lines among the parent's children (L's children among them), each at its price (node_miqp_multi,
    started from L itself, so it never returns worse than L). The first L, largest first, whose replacement lowers crit
    by more than PRICING_TOL is replaced. Two sibling lines that pay more together than apart can lose to a single line
    across both (the draft's Remark 1); once that line is in the tree, line generation cannot add either sibling (both
    cross it) and the one-line swap puts the compromise back. Lines of fewer than `min_meters` meters and parents of
    fewer than 4 children are not tried. A line found at a node of more than max_children children pays node_price
    more, so a pair pays one more such price than the line it replaces.
    Returns (tree, info); info["swap"] is dict(old, new, gain, children, status) or None, info["tried"] the solves."""
    leaves = model.leaves
    tree = list(lines_of(tree, leaves))
    current = Fitter(model, tree).crit(tree)
    info = dict(swap=None, tried=0)
    for L in sorted(tree, key=lambda C: (-len(C), C)):
        if len([i for i in L if i < model.n]) < min_meters:
            continue
        rest = [C for C in tree if C != L]
        family = canonical([*basis(leaves), *rest])
        parent = min((v for v in family if set(L) < set(v)), key=len)
        kids = children(family, leaves)[parent]
        if len(kids) < 4:
            continue
        wide = len(kids) > max_children
        own = {a for a, kid in enumerate(kids) if set(kid) <= set(L)}
        found, _, status, _ = node_miqp_multi(model, rest, kids, node_seconds, lines=2,
                                              gamma=node_gamma if wide else 0., start=[own])
        info["tried"] += 1
        new = [tuple(C) for C in found]
        if not new or sorted(new) == [tuple(L)]:
            continue
        extra = node_price(model, len(kids), node_gamma) if wide else 0.
        value = Fitter(model, [*family, *new]).crit([*rest, *new])+(len(new)-1)*extra
        if value < current-PRICING_TOL:
            info["swap"] = dict(old=list(L), new=[list(C) for C in new], gain=current-value, children=len(kids),
                                status=status)
            return lines_of([*rest, *new], leaves), info
    return lines_of(tree, leaves), info
