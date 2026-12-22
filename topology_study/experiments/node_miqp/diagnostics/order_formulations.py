"""PROP's order MIQP against the second formulation of the order quality check, under the same 20 s limit
(experiments/node_miqp/P1/PLAN_FORMULATION_COMPARISON.md, 2026-12-22). Offline and development evidence only: PROP is not
changed, no probing day is run.

  check DAY.pkl.gz N SEED [--amplify]       both against full enumeration on N reduced menus, at the comparison's settings
  same DAY.pkl.gz                           both models accept and refuse the same orders (their limits against the exact ones)
  solve DAY.pkl.gz HOUR [--seed S]          one problem with both
  run DAYSDIR QUALITY.jsonl SAMPLE OUT --workers N [--extra 1,2]   seed 81, its checks, then 82-86
  read QUALITY.jsonl SAMPLE OUT             the registered measures

"product": PROP's formulation, `probe_order_exact.order_miqp`, untouched, as PROP calls it (20 s, 1%, 40 tangents,
12 rounds). "square": the second formulation of the order quality check, `square_run` below, with the same settings; it is
`order_quality.second_run` with its variables rescaled (plan, section 7: the solver gave wrong bounds for the unscaled
model on some small menus). Both get the same
rebuilt problem, menu, start (`shortlist_exact`), one thread, Gurobi's defaults and seed. gurobipy.Model is replaced in
the process by a subclass that sets the seed and records incumbents, bounds and times for both alike."""

import argparse
import gzip
import json
import math
import pickle
import random
import sys
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from types import SimpleNamespace

import order_quality as Q
import numpy as np

SECONDS, GAP, ROUNDS, CUTS, TOL = 20., .01, 12, 40, 1e-6          # PROP's settings, for both
NAMES = ("product", "square")
MARKS = (1., 2., 5., 10., 20.)                                    # seconds of the profile
BOUND_TOL = (.02, 1e-5)                                           # a bound may lie below the best order by this (CNY, share)


def square_run(case, budget, u, groups, seconds, gap=GAP, rounds=ROUNDS, cuts=CUTS, tol=TOL, hand=False):
    """The square form: each separation q_R = c0 + l'x + sum_j s_j^2, s_j = b_j'(P x), one s_j per eigenvector of the
    quadratic form; the solver branches on the s_j. As `order_quality.second_run`, with three changes that leave the
    problem and its bound as they are: every s_j is divided by the largest value it can take (the solver sees
    q = ... + r_j^2 z_j, z_j = s_j^2, |s_j| <= 1), every voltage row by its largest coefficient (rows that no order
    can break are left out), and a cut is not added again at a q where one lies already (1e-6). The caller reads the solves
    (`traced`); nothing is returned. hand: each round's order starts the next one, as in PROP's `order_miqp`; without it
    (the registered run) a second round that meets the time limit may end without the order the first one found."""
    import gurobipy as gp
    from ptid.method import probe
    from ptid.method.model import env
    from ptid.runs import node_probe, probe_order_exact as poe
    from ptid.runs.node_study import BASE_KW
    GRB, ps, t0 = gp.GRB, node_probe.PS, time.perf_counter()
    offers = [(i, a, c) for i, opts in groups.items() for a, c in opts[1:]]
    meters = sorted({i for i, _, _ in offers})
    N, P = len(offers), np.zeros((len(meters), len(offers)))
    for k, (i, a, _) in enumerate(offers):
        P[meters.index(i), k] = a*BASE_KW
    mine = [np.flatnonzero(r) for r in P]                       # each meter's offers
    most = lambda b: sum(max(b[k].max(), 0.) for k in mine)     # the largest and least value of b'x, one offer per meter
    least = lambda b: sum(min(b[k].min(), 0.) for k in mine)
    cost = np.array([c for _, _, c in offers])
    m = gp.Model(env=env())
    m.Params.OutputFlag, m.Params.NonConvex, m.Params.Threads, m.Params.MIPGap = 0, 2, 1, gap
    x, buy = m.addMVar(N, vtype=GRB.BINARY), m.addMVar(1, vtype=GRB.BINARY)
    m.addConstr((P != 0.).astype(float)@x <= 1.)
    m.addConstr(x.sum() <= poe.HOMES*buy[0])
    m.addConstr(cost@x <= budget)
    m.addConstr(np.abs(P).sum(0)@x <= case.max_total*BASE_KW)
    m.addConstr(P.sum(0)@x <= (ps.transformer-case.forecast["pcc"])*BASE_KW)
    low, high, y, dy = poe.predictions(case)
    D = dy[:, meters]/BASE_KW@P
    size, up, down = np.abs(D).max(1), sum(np.maximum(D[:, k].max(1), 0.) for k in mine), \
        sum(np.minimum(D[:, k].min(1), 0.) for k in mine)
    if np.any((np.maximum(low-y, 0.)+np.maximum(y-high, 0.))[size == 0.] > 0.):
        m.addConstr(buy[0] == 0.)                               # outside the band where no offer reaches
    for rows, side, rhs in ((y+down < low, 1., low-y), (y+up > high, -1., y-high)):     # +-D x >= rhs when bought
        rows = rows & (size > 0.)
        if rows.any():
            r, slack = size[rows], np.maximum(rhs[rows], 0.)
            m.addConstr((side*D[rows]/r[:, None])@x-(slack/r)[:, None]@buy >= (rhs[rows]-slack)/r)
    m.update()
    relaxed = m.relax()
    relaxed.Params.OutputFlag = 0
    rx = relaxed.getVars()[:N]
    obj, base, terms = gp.LinExpr((-cost).tolist(), x.tolist()), 0., []
    for name, rival in case.rivals.items():
        d, G, W = probe.separation(case.lead, rival, case.model.sigma2)
        A = G[:, meters]/BASE_KW
        lam, V = np.linalg.eigh(A.T@W@A)
        B = [np.sqrt(max(a, 0.))*(b@P) for a, b in zip(lam, V.T)][::-1]                 # s_j = B[j] x
        delta, w, c0, lin = poe.margin_of(case)-case.now[name]["high"], poe.weight(case, name), float(d@W@d), 2*(d@W@A@P)
        ranges = []
        for b in B:                                             # over the order's limits (the LP relaxation)
            lo, hi = least(b), most(b)
            r = max(hi, -lo)
            if ps.psi*w*r*r >= 1e-7:
                for sense in (GRB.MINIMIZE, GRB.MAXIMIZE):
                    relaxed.setObjective(gp.LinExpr((b/r).tolist(), rx), sense)
                    relaxed.optimize()
                    if relaxed.Status == 2 and sense == GRB.MINIMIZE:
                        lo = max(lo, r*(relaxed.ObjVal-1e-5))
                    elif relaxed.Status == 2:
                        hi = min(hi, r*(relaxed.ObjVal+1e-5))
            ranges.append((min(lo, 0.), max(hi, 0.)))
        top2, kept, left = [max(a*a, b*b) for a, b in ranges], [], 0.
        for j in reversed(range(len(B))):                       # the smallest first: together below 0.01 CNY, held at the top
            if ps.psi*w*(left+top2[j])/2 <= .01:                # (kappa rises with less than half of q)
                left += top2[j]
            else:
                kept.append(j)
        q, t = m.addVar(lb=0.), m.addVar(lb=-GRB.INFINITY, ub=delta)
        total = c0+gp.LinExpr(lin.tolist(), x.tolist())
        for j in kept:
            r = math.sqrt(top2[j])
            s, z = m.addVar(lb=ranges[j][0]/r, ub=ranges[j][1]/r), m.addVar(lb=0., ub=1.)
            m.addConstr(s == gp.LinExpr((B[j]/r).tolist(), x.tolist()))
            m.addQConstr(z <= s*s) if delta >= poe.KAPPA_CONCAVE else m.addQConstr(z == s*s)
            total += r*r*z
        top = 40.+20*max(delta, poe.KAPPA_CONCAVE)
        grid, pwl = list(np.geomspace(1e-3, top, cuts)), None
        m.addConstr(q <= total+left)
        if delta >= poe.KAPPA_CONCAVE:
            for g in grid:
                m.addConstr(t <= probe.kappa(delta, g)+poe.kappa_slope(delta, g)*(q-g))
        else:
            m.addConstr(q >= total)
            bound = m.addVar(lb=-GRB.INFINITY)
            m.addConstr(t <= bound)
            pwl = [bound, top, m.addGenConstrPWL(q, bound, *poe.kappa_upper(delta, grid, top))]
        terms.append((q, t, delta, c0, lin, np.array(B), grid, pwl))
        obj += ps.psi*w*t
        base += ps.psi*w*probe.kappa(delta, c0)
    m.setObjective(obj-base, GRB.MAXIMIZE)
    if u is not None and np.any(u):
        x.Start = np.array([1. if u[i] == a else 0. for i, a, _ in offers])
        buy.Start = np.ones(1)
    for _ in range(rounds):
        m.Params.TimeLimit = max(1., seconds-(time.perf_counter()-t0))
        m.optimize()
        if m.SolCount == 0 or m.Status != 2:
            break
        xs, added = (x.X > .5).astype(float), 0
        for q, t, delta, c0, lin, B, grid, pwl in terms:
            qs = max(float(c0+lin@xs+((B@xs)**2).sum()), 1e-6)
            if t.X <= probe.kappa(delta, qs)+tol or min(abs(qs-g) for g in grid) <= 1e-6*(1.+qs):
                continue
            grid.append(qs)
            if pwl is None:
                m.addConstr(t <= probe.kappa(delta, qs)+poe.kappa_slope(delta, qs)*(q-qs))
            else:
                m.remove(pwl[2])
                pwl[2] = m.addGenConstrPWL(q, pwl[0], *poe.kappa_upper(delta, grid, pwl[1]))
            added += 1
        if not added:
            break
        if hand:
            x.Start, buy.Start = xs, np.array([float(xs.any())])


def load(day):
    from ptid.runs import main_cases as mc
    mc.probe_settings((12., 2000., 30000., 20000.), (), "VAL0")
    with gzip.open(day, "rb") as fh:
        return pickle.load(fh)


def problem(c):
    """The menu, its offers in both models' order, and the common start of one saved order problem."""
    from ptid.runs import probe_order_exact as poe
    case, budget = c["case"], c["budget"]
    groups = poe.menu(case, budget)
    offers = [(i, a, k) for i, opts in groups.items() for a, k in opts[1:]]
    t0 = time.perf_counter()
    J0, u0, _ = poe.shortlist_exact(case, budget, groups=groups)
    return case, budget, groups, offers, float(J0), u0, time.perf_counter()-t0


def scored(case, budget, offers, chosen):
    """(J of the original objective, how far the order passes its limits, u) of the binaries at 1."""
    from ptid.runs import probe_order_exact as poe
    u, cost = np.zeros(case.model.n), 0.
    for k in chosen:
        u[offers[k][0]] = offers[k][1]
        cost += offers[k][2]
    if not len(chosen):
        return 0., 0., u
    return float(poe.order_value(case, u)-cost), Q.excess(case, u, cost, budget), u


def traced(call, N, seed):
    """call() with every integer model's seed set and its solves recorded: [(seconds since the call began, the binaries
    at 1)] of the incumbents, and per solve (status, bound, the final incumbent, solver seconds)."""
    import gurobipy as gp
    plain, found, solves, t0 = gp.Model, [], [], time.perf_counter()

    class Traced(plain):
        def optimize(self, callback=None):
            self.update()
            if not self.IsMIP:
                return super().optimize()
            self.Params.Seed = seed
            xs = self.getVars()[:N]

            def keep(model, where):
                if where == gp.GRB.Callback.MIPSOL:
                    found.append((time.perf_counter()-t0, tuple(k for k, v in enumerate(model.cbGetSolution(xs)) if v > .5)))
                if callback is not None:
                    callback(model, where)
            super().optimize(keep)
            last = tuple(k for k, v in enumerate(self.getAttr("X", xs)) if v > .5) if self.SolCount else None
            solves.append((self.Status, float(self.ObjBound), last, float(self.Runtime)))
    gp.Model = Traced
    try:
        call()
    finally:
        gp.Model = plain
    return found, solves, time.perf_counter()-t0


def run_one(name, case, budget, groups, offers, J0, u0, seed, seconds=SECONDS, gap=GAP, rounds=ROUNDS, hand=False):
    """One formulation on one problem, read by one rule: the order returned is the last solve's incumbent or the start,
    whichever is worth more by the original objective (PROP's own rule, probe_cert.order), and none if both are worth
    less than nothing; the bound is the least of its solves' bounds, as the solver gives them (never lifted to the order's
    value, so that a wrong one shows)."""
    from ptid.runs import probe_order_exact as poe
    start = u0 if np.any(u0) else None
    call = ((lambda: poe.order_miqp(case, budget, seconds=seconds, cuts=CUTS, start=start, rounds=rounds, gap=gap,
                                    groups=groups)) if name == "product" else
            (lambda: square_run(case, budget, start, groups, seconds, gap, rounds, hand=hand)))
    if not offers:
        return dict(V=0., V_seen=0., U=0., status="empty", rounds=0, wall=0., solver=0., over=0., profile=[0.]*len(MARKS),
                    first=0.), np.zeros(case.model.n)
    found, solves, wall = traced(call, len(offers), seed)
    bound = min([b for s, b, _, _ in solves if s in (2, 9)], default=math.inf)
    V, u, over = max(J0, 0.), u0 if J0 > 0 else np.zeros(case.model.n), 0.
    if solves and solves[-1][2] is not None:
        J, over, w = scored(case, budget, offers, solves[-1][2])
        if J > V and over <= Q.LIMIT_TOL:
            V, u = J, w
    known, prof, best, first = {}, [], max(J0, 0.), 0.
    for t, s in found:
        if s not in known:
            J, o, _ = scored(case, budget, offers, s)
            known[s] = J if o <= Q.LIMIT_TOL else -math.inf
    for mark in MARKS:
        prof.append(max([best, *(known[s] for t, s in found if t <= mark)]))
    seen = max([V, *known.values()])
    first = min((t for t, s in found if known[s] >= seen-.01), default=0.) if seen > max(J0, 0.)+.01 else 0.
    return dict(V=V, V_seen=seen, U=bound if math.isfinite(bound) else None,
                status={2: "optimal", 9: "time limit"}.get(solves[-1][0], str(solves[-1][0])), rounds=len(solves),
                wall=round(wall, 3), solver=round(sum(s[3] for s in solves), 3), over=over,
                profile=[round(p, 4) for p in prof], first=round(first, 2)), u


def solve(day, name, hour, seed=0, seconds=SECONDS):
    from ptid.runs.node_study import BASE_KW
    c = load(day)[hour]
    case, budget, groups, offers, J0, u0, t = problem(c)
    order = list(NAMES) if random.Random(f"{name}|{hour}|{seed}").random() < .5 else list(NAMES)[::-1]
    row, us = dict(feeder=name, hour=hour, seed=seed, J0=J0, start_seconds=round(t, 3), offers=len(offers),
                   questions=len(case.rivals), logged=c["J"], logged_status=c["solver"]["status"],
                   logged_bound=c["solver"]["bound"], first_run=order[0]), {}
    for f in order:
        row[f], us[f] = run_one(f, case, budget, groups, offers, J0, u0, seed, seconds)
        row[f]["order"] = Q.describe(us[f], groups, BASE_KW)
    row["same_order"] = bool(np.array_equal(us["product"], us["square"]))
    return row


def handed(day, row):
    """A row of the registered run with its square form solved again, each round's order handed to the next (section 9 of
    the plan); the product form's side is kept."""
    from ptid.runs.node_study import BASE_KW
    case, budget, groups, offers, J0, u0, t = problem(load(day)[row["hour"]])
    assert abs(J0-row["J0"]) <= 1e-6*(1.+abs(J0)) and len(offers) == row["offers"]
    r, u = run_one("square", case, budget, groups, offers, J0, u0, row["seed"], hand=True)
    r["order"] = Q.describe(u, groups, BASE_KW)
    return dict(row, square=r, square_registered=row["square"], first_run="square again",
                same_order=r["order"] == row["product"]["order"] and abs(r["V"]-row["product"]["V"]) <= 1e-6*(1.+r["V"]))


# ------------------------------------------------------------------ checks on small and full problems
def reduced(D, rng, amplify):
    """One reduced menu of a day, small enough for full enumeration: 4 to 8 meters with 8 to 3 offers, the questions moved
    close to their target (delta < 0.6) in three of four; with amplify the responses are scaled up 5 or 20 times."""
    from ptid.runs import probe_order_exact as poe
    c = D[rng.choice(sorted(D))]
    case, scale, m = c["case"], rng.choice([5., 20.]) if amplify else 1., rng.choice([4, 6, 6, 8])
    some = {i: rng.sample(case.offers[i], min({4: 8, 6: 5, 8: 3}[m], len(case.offers[i])))
            for i in rng.sample(sorted(case.offers), min(m, len(case.offers)))}
    rivals = {k: dict(t, ds=case.lead["ds"]+scale*(t["ds"]-case.lead["ds"])) for k, t in case.rivals.items()}
    case = SimpleNamespace(**{**vars(case), "offers": some, "rivals": rivals})
    if rng.random() < .75:
        case.now = {k: dict(high=case.margin-rng.uniform(.01, .6), kind="inside") for k in case.now}
    budget = rng.choice([c["budget"], 20., 3.])
    return case, budget, poe.menu(case, budget)


def low_bound(U, J):
    """A bound below an order's true value by more than the tolerance is wrong."""
    return U is None or U < J-max(BOUND_TOL[0], BOUND_TOL[1]*abs(J))


def check(day, n, seed, amplify=False):
    """Both at the comparison's settings and without a start against `probe_order_exact.exact` on n reduced menus: a bound
    below the optimum or none at all, or an order that is worth over 1% (and 0.05 CNY) less than a finished solve's
    optimum, is a failure. The share allowed over all days is the caller's (P1/order_formulations.sh)."""
    from ptid.runs import probe_order_exact as poe
    D, rng, bad, late = load(day), random.Random(f"{day.rsplit('/', 1)[-1]}|{seed}|{amplify}"), Counter(), Counter()
    for k in range(n):
        case, budget, groups = reduced(D, rng, amplify)
        offers = [(i, a, c) for i, opts in groups.items() for a, c in opts[1:]]
        if not offers:
            continue
        J = poe.exact(case, budget, groups)[0]
        for f in NAMES:
            r, _ = run_one(f, case, budget, groups, offers, 0., np.zeros(case.model.n), 0)
            late[f] += r["status"] != "optimal"
            if low_bound(r["U"], J) or r["V"] > J+.01 or r["over"] > Q.LIMIT_TOL or (
                    r["status"] == "optimal" and r["V"] < J-.0101*abs(J)-.05):
                bad[f] += 1
                print(f"FAILED {f} menu {k}: optimum {J:.3f}, order {r['V']:.3f}, bound {r['U']}, {r['status']}")
    print(f"{'amplified' if amplify else 'real size'}: {n} menus; failures " + ", ".join(f"{f} {bad[f]}" for f in NAMES)
          + "; stopped " + ", ".join(f"{f} {late[f]}" for f in NAMES))
    return True


def same(day, n=40, seed=1):
    """The limits: on n random orders of every hour, near them on purpose, each model (its binaries fixed) is feasible
    exactly where the order keeps the exact limits. Orders within 1e-5 of a limit are left out."""
    import gurobipy as gp
    from ptid.runs import probe_order_exact as poe
    D, rng, bad, tried, inside = load(day), random.Random(seed), 0, 0, 0
    for h in sorted(D)[::4]:
        case, budget, groups, offers, _, _, _ = problem(D[h])
        if not offers:
            continue
        kept, plain = {}, gp.Model

        class Caught(plain):
            def optimize(self, callback=None):
                self.update()
                if self.IsMIP:
                    kept[f] = self
                    raise Q.Done("built")
                super().optimize()
        for f in NAMES:
            gp.Model = Caught
            try:
                (poe.order_miqp(case, budget, groups=groups, gap=GAP) if f == "product" else
                 square_run(case, budget, None, groups, 20.))
            except Q.Done:
                pass
            finally:
                gp.Model = plain
        for _ in range(n):
            who = rng.sample(sorted(groups), min(len(groups), rng.randint(1, 14)))
            chosen = [k for k, o in enumerate(offers) if o[0] in who]
            pick = [rng.choice([k for k in chosen if offers[k][0] == i]) for i in who if any(offers[k][0] == i for k in chosen)]
            u, cost = np.zeros(case.model.n), sum(offers[k][2] for k in pick)
            for k in pick:
                u[offers[k][0]] = offers[k][1]
            low, high, y, dy = poe.predictions(case)
            v = y+dy@u
            worst = max(cost-budget, np.abs(u).sum()-case.max_total, len(pick)-poe.HOMES, (low-v).max(), (v-high).max(),
                        case.forecast["pcc"]+u.sum()-poe.node_probe.PS.transformer)
            if abs(worst) < 1e-5:
                continue
            tried, inside = tried+1, inside+(worst < 0)
            for f in NAMES:
                m = kept[f]
                xs = m.getVars()[:len(offers)]
                for k, x in enumerate(xs):
                    x.LB = x.UB = 1. if k in pick else 0.
                m.Params.TimeLimit = 20.
                plain.optimize(m)
                if (m.SolCount > 0) != (worst < 0):
                    bad += 1
                    print(f"FAILED {f} hour {h}: largest excess {worst:.2e}, status {m.Status}, solutions {m.SolCount}")
        for m in kept.values():
            m.dispose()
    print(f"{tried} random orders, {inside} within every limit: {bad} disagreements")
    return bad == 0


# ------------------------------------------------------------------ the run
def wrong(rows, best):
    """{form: [problems whose bound lies below the best order known, or that got none]}; that order from any solve."""
    known = {}
    for r in rows:
        key = r["feeder"], r["hour"]
        known[key] = max(known.get(key, best[key]["B"]), *(r[f]["V_seen"] for f in NAMES if f in r))
    return {f: [(r["feeder"], r["hour"], r["seed"]) for r in rows
                if f in r and low_bound(r[f]["U"], known[r["feeder"], r["hour"]])] for f in NAMES}


def checks(rows, best):
    """The implementation checks on finished rows: [each one broken]. Wrong bounds of the square form are a result, up to
    1% of the rows; one of the product form is a failure."""
    out, low = [], wrong(rows, best)
    if low["product"] or len(low["square"]) > .01*len(rows):
        out += [f"{x}: the {f} form's bound is below the best known order" for f in NAMES for x in low[f]]
    for r in rows:
        tag = f"{r['feeder']} {r['hour']}"
        for f in NAMES:
            x = r[f]
            if x["V"] < r["J0"]-1e-9:
                out.append(f"{tag} {f}: order {x['V']:.3f} below the start {r['J0']:.3f}")
            if x["status"] not in ("optimal", "time limit", "empty") and x["U"] is not None:    # (no bound: see wrong)
                out.append(f"{tag} {f}: status {x['status']}")
            if x["wall"] > 2*SECONDS:
                out.append(f"{tag} {f}: {x['wall']} s")
            if x["over"] > Q.LIMIT_TOL:
                out.append(f"{tag} {f}: last incumbent {x['over']:.1e} past a limit")
            if low_bound(r["logged_bound"], x["V"]):
                out.append(f"{tag} {f}: order {x['V']:.3f} above the bound PROP logged {r['logged_bound']:.3f}")
        if r["logged_status"] == r["product"]["status"] == "optimal" and r["product"]["V"] < r["logged"]-.0101*abs(r["logged_bound"])-.02:
            out.append(f"{tag}: the product form returns {r['product']['V']:.3f}, PROP had proved {r['logged']:.3f}")
    return out


def recheck(day, name, hour, seconds=300.):
    """The order quality check's bound again: the square form from PROP's order at its settings there (0.1%, 20 rounds,
    300 s), another solver seed."""
    c = load(day)[hour]
    case, budget, groups, offers, _, _, _ = problem(c)
    u = np.zeros(case.model.n) if c["u"] is None else c["u"]
    r, _ = run_one("square", case, budget, groups, offers, c["J"], u, 1, seconds, 1e-3, 20)
    return dict(feeder=name, hour=hour, seed=-1, square=r)


def run(days, quality, sample, out, workers, extra=()):
    """Every problem of the order quality check once with each formulation: seed 81, its checks, then seeds 82-86; the
    sample's hours again with the extra solver seeds; then that check's bounds again (`recheck`, recheck.jsonl). An error
    or a broken check in seed 81 ends the run."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    best = {(r["feeder"], r["hour"]): r for r in Q.rows_of([quality])}
    where = {k[0]: next(p for d in days if (p := Path(d)/f"{k[0]}.pkl.gz").exists()) for k in best}
    drawn = [(h["feeder"], h["hour"]) for h in json.load(open(sample, encoding="utf-8"))["hours"]]
    assert {Q.seed_of(n) for n, _ in best} <= set(range(81, 87))
    f = out/"rows.jsonl"
    done = {(r["feeder"], r["hour"], r["seed"]) for r in Q.rows_of([f])} if f.exists() else set()
    say = lambda *a: print(time.strftime("%H:%M:%S", time.gmtime()), *a, flush=True)
    blocks = [("seed 81", [(n, h, 0) for n, h in best if Q.seed_of(n) == 81]),
              ("seeds 82-86", [(n, h, 0) for n, h in best if Q.seed_of(n) != 81]),
              ("repeats", [(n, h, s) for s in extra for n, h in drawn if (n, h) in best])]
    errors = 0
    with ProcessPoolExecutor(workers) as pool:
        for title, jobs in blocks:
            todo = [j for j in jobs if j not in done]
            random.Random(Q.SEED).shuffle(todo)
            say(f"{title}: {len(todo)} of {len(jobs)} solves of both formulations to do, {workers} workers")
            fs = {pool.submit(solve, str(where[n]), n, h, s): (n, h, s) for n, h, s in todo}
            for k, j in enumerate(as_completed(fs), 1):
                try:
                    Q.write(f, j.result())
                except Exception as x:
                    errors += 1
                    say(f"ERROR {fs[j]}: {type(x).__name__}: {x}")
                if k % 200 == 0:
                    say(f"{title}: {k} done")
            rows = [r for r in Q.rows_of([f]) if (r["feeder"], r["hour"], r["seed"]) in set(jobs)]
            bad = checks(rows, best)
            for b in bad[:40]:
                say("CHECK", b)
            low = wrong(rows, best)
            say(f"CHECKS {title}: {len(rows)} of {len(jobs)} rows, {errors} errors, {len(bad)} broken; wrong bounds: product "
                f"{len(low['product'])}, square {len(low['square'])} {low['square'][:5]}")
            if title == "seed 81" and (bad or errors or len(rows) < len(jobs)):
                say("STOP: seed 81's checks did not pass; no further problem is solved")
                Q.halt(pool)
                return False
        g = out/"recheck.jsonl"
        have = {(r["feeder"], r["hour"]) for r in Q.rows_of([g])} if g.exists() else set()
        todo = sorted((k for k in best if k not in have), key=lambda k: -best[k]["second"]["seconds"])
        say(f"recheck: {len(todo)} bounds to do")
        fs = {pool.submit(recheck, str(where[n]), n, h): (n, h) for n, h in todo}
        for k, j in enumerate(as_completed(fs), 1):
            try:
                Q.write(g, j.result())
            except Exception as x:
                errors += 1
                say(f"ERROR recheck {fs[j]}: {type(x).__name__}: {x}")
            if k % 400 == 0:
                say(f"recheck: {k} done")
    say("ALL DONE" if not errors else f"ENDED WITH {errors} ERRORS: start it again for the missing rows")
    return not errors


def hand_run(days, quality, first, out, workers):
    """`handed` on every row of the registered run (FIRST/rows.jsonl) into OUT/rows.jsonl: seed 81, its checks, the rest."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    best, f = {(r["feeder"], r["hour"]): r for r in Q.rows_of([quality])}, out/"rows.jsonl"
    key, say = lambda r: (r["feeder"], r["hour"], r["seed"]), lambda *a: print(time.strftime("%H:%M:%S", time.gmtime()), *a, flush=True)
    rows = {key(r): r for r in Q.rows_of([Path(first)/"rows.jsonl"])}
    where = {k[0]: next(p for d in days if (p := Path(d)/f"{k[0]}.pkl.gz").exists()) for k in rows}
    done, errors = {key(r) for r in Q.rows_of([f])} if f.exists() else set(), 0
    with ProcessPoolExecutor(workers) as pool:
        for title, jobs in (("seed 81", [k for k in rows if Q.seed_of(k[0]) == 81 and k[2] == 0]),
                            ("the rest", [k for k in rows if Q.seed_of(k[0]) != 81 or k[2] != 0])):
            todo = [k for k in jobs if k not in done]
            random.Random(Q.SEED).shuffle(todo)
            say(f"{title}: {len(todo)} of {len(jobs)} solves of the square form to do, {workers} workers")
            fs = {pool.submit(handed, str(where[k[0]]), rows[k]): k for k in todo}
            for j in as_completed(fs):
                try:
                    Q.write(f, j.result())
                except Exception as x:
                    errors += 1
                    say(f"ERROR {fs[j]}: {type(x).__name__}: {x}")
            new = [r for r in Q.rows_of([f]) if key(r) in set(jobs)]
            bad, low = checks(new, best), wrong(new, best)
            lost = sum(r["square"]["V_seen"] > 1.01*r["square"]["V"]+.01 for r in new)
            for b in bad[:40]:
                say("CHECK", b)
            say(f"CHECKS {title}: {len(new)} of {len(jobs)} rows, {errors} errors, {len(bad)} broken; wrong bounds: square "
                f"{len(low['square'])}; a better order lost on the way: {lost}")
            if title == "seed 81" and (bad or errors or len(new) < len(jobs)):
                say("STOP: seed 81's checks did not pass")
                Q.halt(pool)
                return False
    say("ALL DONE" if not errors else f"ENDED WITH {errors} ERRORS: start it again for the missing rows")
    return not errors


# ------------------------------------------------------------------ the readout
def sign_p(a, b):
    """The exact two-sided sign test of a wins against b."""
    n, k = a+b, min(a, b)
    return min(1., 2*sum(math.comb(n, i) for i in range(k+1))/2**n) if n else 1.


def references(best, rows, again):
    """{problem: (B, U)} after all solves. B: the most valuable order any of them found. U: the least bound of PROP's
    formulation (no wrong one in over 7000 reduced menus of real size); or the square form's, taken as the larger
    of the order quality check's bound and the recheck's, so that a single wrong one does not count."""
    own, out = {}, {}
    for r in rows:
        own.setdefault((r["feeder"], r["hour"]), []).append(r)
    for k, q in best.items():
        R, a = own.get(k, []), again.get(k)
        B = max([q["B"], *(r[f]["V_seen"] for r in R for f in NAMES), *([a["square"]["V_seen"]] if a else [])])
        product = min([q["bound20"]+5e-4, q["long"]["bound"] or math.inf, *(r["product"]["U"] for r in R if r["product"]["U"] is not None)])
        square = max(q["second"]["bound"], a["square"]["U"] if a and a["square"]["U"] is not None else math.inf)
        out[k] = B, max(B, min(product, square))
    return out


def compared(X, ref, draws=10000):
    """The registered measures on the rows X (every problem one count), against ref (`references`)."""
    b, top = np.array([ref[r["feeder"], r["hour"]] for r in X]).T
    g = lambda f, k: np.array([0. if r[f][k] is None else r[f][k] for r in X], float)
    bad = {f: np.array([low_bound(r[f]["U"], v) for r, v in zip(X, b)]) for f in NAMES}         # a wrong bound proves nothing
    groups = sorted({Q.group_of(r["feeder"]) for r in X})
    G = np.array([groups.index(Q.group_of(r["feeder"])) for r in X])
    pick = np.random.default_rng(Q.SEED).integers(0, len(groups), (draws, len(groups)))
    N = np.stack([np.bincount(p, minlength=len(groups)) for p in pick]).astype(float)
    by = lambda a: N@np.bincount(G, np.asarray(a, float), len(groups))
    ci = lambda a: [round(float(q), 4) for q in np.nanpercentile(a, [2.5, 97.5])]
    one, share = np.ones(len(X)), lambda a: round(float(np.mean(a)), 4)
    loss = {f: np.where(b > .01, 1-g(f, "V")/np.where(b > .01, b, 1.), 0.).clip(0.) for f in NAMES}
    out = dict(problems=len(X))
    for f in NAMES:
        V, U, w, ok = g(f, "V"), np.maximum(g(f, "U"), b), g(f, "wall"), ~bad[f]
        gap = np.where(U-V > .01, (U-V)/np.maximum(np.abs(U), 1e-9), 0.)[ok]
        out[f] = dict(pooled_loss=round(float(1-V.sum()/b.sum()), 5), pooled_loss_ci=ci(1-by(V)/by(b)), mean_loss=share(loss[f]),
                      pooled_proved_loss=round(float(1-V.sum()/top.sum()), 5),
                      median_loss=round(float(np.median(loss[f])), 5), over_1=share(loss[f] > .01), over_5=share(loss[f] > .05),
                      best_known=share(V >= b-np.maximum(.01, 1e-4*b)), timeout=share([r[f]["status"] == "time limit" for r in X]),
                      wrong_bounds=int(bad[f].sum()), proved_1pct=share(ok & (U-V <= .01*np.abs(U)+.01)), gap_median=round(float(np.median(gap)), 5),
                      gap_p90=round(float(np.percentile(gap, 90)), 4), gap_pooled=round(float(1-V.sum()/U.sum()), 4),
                      bound_over_best=round(float(U.sum()/b.sum()), 4),
                      wall=[round(float(q), 2) for q in np.percentile(w, [25, 50, 75, 90])], wall_mean=round(float(w.mean()), 2),
                      wall_geo=round(float(np.exp(np.log(w+1).mean())-1), 2), wall_total_h=round(float(w.sum()/3600), 3),
                      over_25s=sum(r[f]["wall"] > SECONDS+5. for r in X), solver_mean=round(float(g(f, "solver").mean()), 2), rounds=round(float(g(f, "rounds").mean()), 2),
                      profile={str(int(t)): round(float(1-sum(r[f]["profile"][k] for r in X)/b.sum()), 5)
                               for k, t in enumerate(MARKS)},
                      seen_gain=round(float((g(f, "V_seen")-V).sum()/b.sum()), 6),
                      past_limit=sum(r[f]["over"] > 1e-9 for r in X))
    d, tiny, ref = g("square", "V")-g("product", "V"), np.maximum(.01, 1e-4*b), np.maximum(b, 1e-9)
    big = lambda s, q: (s*d > .01) & (s*d/ref > q)
    net = np.bincount(G, big(1, .01).astype(float)-big(-1, .01), len(groups))
    to = np.array([(r["product"]["status"] == "time limit")-(r["square"]["status"] == "time limit")+0. for r in X])
    out["square against product"] = dict(
        better=int((d > tiny).sum()), worse=int((d < -tiny).sum()), equal=int((np.abs(d) <= tiny).sum()),
        better_1=int(big(1, .01).sum()), worse_1=int(big(-1, .01).sum()), better_5=int(big(1, .05).sum()),
        worse_5=int(big(-1, .05).sum()), same_order=sum(r["same_order"] for r in X),
        groups_better=int((net > 0).sum()), groups_worse=int((net < 0).sum()),
        groups_p=round(sign_p(int((net > 0).sum()), int((net < 0).sum())), 5),
        loss_saved=round(float(d.sum()/b.sum()), 5), loss_saved_ci=ci(by(d)/by(b)),
        mean_saved=round(float((loss["product"]-loss["square"]).mean()), 5), mean_saved_ci=ci(by(loss["product"]-loss["square"])/by(one)),
        over_5_saved_ci=ci(by((loss["product"] > .05)*1.-(loss["square"] > .05))/by(one)),
        timeout_saved=share(to), timeout_saved_ci=ci(by(to)/by(one)),
        bound_lower=share(~bad["square"] & (g("square", "U") < g("product", "U")-tiny)),
        bound_higher=share(~bad["square"] & (g("square", "U") > g("product", "U")+tiny)),
        wall_ratio_geo=round(float(np.exp((np.log(g("square", "wall")+1)-np.log(g("product", "wall")+1)).mean())), 3),
        solved_only_by={f: sum(r[f]["status"] == "optimal" and r[o]["status"] == "time limit" for r in X)
                        for f, o in (("product", "square"), ("square", "product"))})
    c = out["square against product"]
    fav = lambda s: (s*c["loss_saved"] > 0 and min(s*q for q in c["loss_saved_ci"]) > 0
                     and s*(out["product"]["over_5"]-out["square"]["over_5"]) >= 0 and s*(c["better_1"]-c["worse_1"]) > 0
                     and c["groups_p"] < .05 and s*(c["groups_better"]-c["groups_worse"]) > 0
                     and min(s*q for q in c["timeout_saved_ci"]) > 0)
    out["reading"] = "square better" if fav(1) else "product better" if fav(-1) else "mixed"
    return out


def read(quality, sample, out, more=()):
    """more: further rows.jsonl files whose orders and bounds count for the best known values. The registered measures, the checks, and the recheck of the order quality check's bounds, whose rows with the new B
    and U are written to OUT/quality/hours.jsonl (for order_quality.measures)."""
    best = {(r["feeder"], r["hour"]): r for r in Q.rows_of([quality])}
    rows, g = Q.rows_of([Path(out)/"rows.jsonl"]), Path(out)/"recheck.jsonl"
    again = {(r["feeder"], r["hour"]): r for r in Q.rows_of([g])} if g.exists() else {}
    ref = references(best, rows+Q.rows_of(list(more)), again)
    (Path(out)/"quality").mkdir(exist_ok=True)
    with open(Path(out)/"quality"/"hours.jsonl", "w", encoding="utf-8") as fh:
        fh.writelines(json.dumps(dict(q, B=ref[k][0], U=ref[k][1]))+"\n" for k, q in best.items())
    drawn = {(h["feeder"], h["hour"]) for h in json.load(open(sample, encoding="utf-8"))["hours"]}
    main, res = [r for r in rows if r["seed"] == 0], {}
    for s in "AM":
        S = [r for r in main if Q.set_of(r["feeder"]) == s]
        parts = {"all": S, "stopped": [r for r in S if r["logged_status"] != "optimal"],
                 "proved": [r for r in S if r["logged_status"] == "optimal"],
                 "seed 81": [r for r in S if Q.seed_of(r["feeder"]) == 81],
                 "seeds 82-86": [r for r in S if Q.seed_of(r["feeder"]) != 81],
                 "drawn": [r for r in S if (r["feeder"], r["hour"]) in drawn]}
        for sd in sorted({r["seed"] for r in rows}-{0}):
            parts[f"drawn, solver seed {sd}"] = [r for r in rows if r["seed"] == sd and Q.set_of(r["feeder"]) == s]
        for p, X in parts.items():
            if X:
                res[f"{s} {p}"] = compared(X, ref)
    bad = checks(rows, best)
    a = [r for r in main if r["logged_status"] != "optimal"]
    old = {k: low_bound(q["second"]["bound"], ref[k][0]) for k, q in best.items()}
    new = {k: low_bound(r["square"]["U"], ref[k][0]) for k, r in again.items()}
    res["recheck"] = dict(problems=len(again), old_wrong=[list(k) for k in old if old[k]], new_wrong=[list(k) for k in new if new[k]],
                          better_orders=sum(ref[k][0] > q["B"]+max(.01, 1e-4*q["B"]) for k, q in best.items()),
                          better_1pct=sum(ref[k][0] > 1.01*q["B"]+.01 for k, q in best.items()),
                          bound_moved_1pct=sum(ref[k][1] > 1.01*q["U"]+.01 for k, q in best.items()),
                          statuses=dict(Counter(r["square"]["status"] for r in again.values())),
                          hours=round(sum(r["square"]["wall"] for r in again.values())/3600, 2))
    res["checks"] = dict(rows=len(rows), broken=bad, wrong_bounds=wrong(rows, best), product_first=sum(r["first_run"] == "product" for r in main),
                         product_equals_logged=sum(abs(r["product"]["V"]-r["logged"]) <= .01 for r in main),
                         product_over_logged_stopped=round(sum(r["product"]["V"] for r in a)/max(sum(r["logged"] for r in a), 1e-9), 5),
                         timed_out_where_prop_proved=sum(r["logged_status"] == "optimal" and
                                                         r["product"]["status"] == "time limit" for r in main),
                         statuses={f: dict(Counter(r[f]["status"] for r in main)) for f in NAMES})
    return res


def main():
    a = argparse.ArgumentParser()
    b = a.add_subparsers(dest="what", required=True)
    p = b.add_parser("check")
    for x in ("day", "n", "seed"):
        p.add_argument(x)
    p.add_argument("--amplify", action="store_true")
    b.add_parser("same").add_argument("day")
    p = b.add_parser("solve")
    p.add_argument("day")
    p.add_argument("hour", type=int)
    p.add_argument("--seed", type=int, default=0)
    p = b.add_parser("run")
    p.add_argument("days", help="folders with the rebuilt days, with commas")
    for x in ("quality", "sample", "out"):
        p.add_argument(x)
    p.add_argument("--workers", type=int, required=True)
    p.add_argument("--extra", default="")
    p = b.add_parser("hand")
    for x in ("days", "quality", "first", "out"):
        p.add_argument(x)
    p.add_argument("--workers", type=int, required=True)
    p = b.add_parser("read")
    for x in ("quality", "sample", "out"):
        p.add_argument(x)
    p.add_argument("--more", nargs="*", default=[])
    a = a.parse_args()
    if a.what == "check":
        sys.exit(0 if check(a.day, int(a.n), int(a.seed), a.amplify) else 1)
    if a.what == "same":
        sys.exit(0 if same(a.day) else 1)
    if a.what == "solve":
        print(json.dumps(solve(a.day, Path(a.day).name.split(".")[0], a.hour, a.seed)))
    elif a.what == "run":
        extra = [int(s) for s in a.extra.split(",") if s]
        sys.exit(0 if run(a.days.split(","), a.quality, a.sample, a.out, a.workers, extra) else 1)
    elif a.what == "hand":
        sys.exit(0 if hand_run(a.days.split(","), a.quality, a.first, a.out, a.workers) else 1)
    else:
        print(json.dumps(read(a.quality, a.sample, a.out, a.more), indent=1))


if __name__ == "__main__":
    main()
