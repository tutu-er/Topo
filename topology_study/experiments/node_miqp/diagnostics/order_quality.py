"""The order quality check (experiments/node_miqp/P1/PLAN_ORDER_QUALITY.md, 2026-12-22): how far PROP's hourly orders are
from the best orders of their own problems. Development evidence; a measuring tool, no part of the method.

  sample PLAN... --out SAMPLE.json          the hours, drawn from the stored days before anything is solved (section 4)
  rebuild PLAN FEEDER SAMPLE OUTDIR         one stored day replayed with its logged orders imposed; the order problem of
                                            every hour up to the last sampled one is saved, with the gates of section 3
  solve DAY.pkl.gz HOUR OUT.jsonl           the two solves of one hour (section 5)
  run SAMPLE OUTDIR --workers N PLAN...     every order problem of the stored days: seed 81 (gate, controls), then 82-86
  check DAY.pkl.gz N SEED                   both solvers against full enumeration on N reduced menus of a rebuilt day
  read SAMPLE OUTDIR                        section 6's measures and verdicts, on the drawn hours and on all hours

Runs with the reference method's code (PYTHONPATH = topology_study at fbe496d, PTID_PENALTY=p2, PTID_ETA_HOURS=120), read
only: nothing of ptid is changed on disk. Two functions are replaced in the running process: probe_cert.order by one that
returns the logged order (rebuild), and gurobipy.Model by a subclass that also records every incumbent (solve). No truth
is used."""

import argparse
import gzip
import heapq
import json
import math
import os
import pickle
import random
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, FIRST_COMPLETED, wait
from pathlib import Path
from types import SimpleNamespace

for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(key, "1")

import numpy as np

SEED = 20261222
SETTINGS = [["START_CLIMB", "0"], ["SWITCH_CLIMB", "0"]]     # PROP's day (phaseP1M.sh: D3, --arm VAL0: in the rows)
QUOTA = {("A", 81, "stopped"): 24, ("M", 81, "stopped"): 32, ("A", 81, "proved"): 4, ("M", 81, "proved"): 4,
         ("A", 82, "stopped"): 72, ("M", 82, "stopped"): 96, ("A", 82, "proved"): 8, ("M", 82, "proved"): 8}
LONG, SECOND = 600., 300.                   # seconds of the two solves
VALUE_TOL = .01                             # CNY: the recomputed value of the logged order against the logged J
LIMIT_TOL = 2e-6                            # the solver's feasibility tolerance is 1e-6
GATE_SHARE = .10                            # more sampled hours of seed 81 than this failing the gate: stop


def rows_of(files):
    return [json.loads(line) for p in files for line in open(p, encoding="utf-8") if line.strip()]


def set_of(name):
    return "M" if "_M" in name else "A"


def seed_of(name):
    return int(name.rsplit("_s", 1)[1])


def group_of(name):
    """The (seed, n) group of the paper's intervals."""
    return f"s{seed_of(name)}_{name.split('_n')[1].split('_')[0]}"


def hourly(row):
    return row["splits"]["1"]["days"][0]["hourly"]


def stratum(name, e):
    return set_of(name), 81 if seed_of(name) == 81 else 82, "proved" if e["solver"]["status"] == "optimal" else "stopped"


# ------------------------------------------------------------------ the sample
def sample(rows):
    """Every stratum's hours in a fixed order (feeder, hour), QUOTA of them drawn without replacement (Random(SEED),
    strata in QUOTA's order)."""
    frame = defaultdict(list)
    for r in sorted(rows, key=lambda r: r["feeder"]):
        for e in hourly(r):
            if e.get("solver"):
                frame[stratum(r["feeder"], e)].append((r["feeder"], e["hour"]))
    rng, hours = random.Random(SEED), []
    for s, k in QUOTA.items():
        for name, h in sorted(rng.sample(frame[s], k)):
            hours.append(dict(feeder=name, hour=h, set=s[0], block=s[1], kind=s[2]))
    return dict(seed=SEED, frame={"/".join(map(str, s)): len(v) for s, v in sorted(frame.items(), key=str)},
                quota={"/".join(map(str, s)): k for s, k in QUOTA.items()}, hours=hours)


# ------------------------------------------------------------------ the rebuild
class Done(Exception):
    pass


def snap(e, offers, n, base_kw):
    """The logged order (kW to 1e-6) as the participants' own offers, pu per meter; None without an order."""
    if not e.get("order"):
        return None
    u = np.zeros(n)
    for i, kw in e["order"].items():
        a = min((o[0] for o in offers[int(i)]), key=lambda x: abs(x*base_kw-kw))
        if abs(a*base_kw-kw) > 1e-5:
            raise Done(f"hour {e['hour']}: the logged {kw} kW at meter {i} is no offer")
        u[int(i)] = a
    return u


def near(mine, logged, digits):
    """The same names, and every value the logged one to its digits."""
    return set(mine) == set(logged) and all(abs(mine[k]-logged[k]) <= .5*10**-digits+1e-6 for k in mine)


def excess(case, u, cost, budget):
    """How far the order u passes its limits: CNY, power cap and transformer (pu), voltage band (pu^2), the largest."""
    from ptid.runs import node_probe, probe_order_exact as poe
    low, high, y, dy = poe.predictions(case)
    v = y+dy@u
    return float(max(0., cost-budget, np.abs(u).sum()-case.max_total, case.forecast["pcc"]+u.sum()-node_probe.PS.transformer,
                     (low-v).max(), (v-high).max(), np.count_nonzero(u)-poe.HOMES))


def passed_through(call):
    """call() with every incumbent of its MIQPs recorded: the sets of binaries at 1, in the order they were found."""
    import gurobipy as gp
    seen, plain = [], gp.Model

    class Traced(plain):
        def optimize(self, callback=None):
            self.update()
            z = [v for v in self.getVars() if v.VType == gp.GRB.BINARY]

            def keep(model, where):
                if where == gp.GRB.Callback.MIPSOL:
                    s = tuple(k for k, x in enumerate(model.cbGetSolution(z)) if x > .5)
                    if s not in seen:
                        seen.append(s)
            super().optimize(keep)
    gp.Model = Traced
    try:
        call()
    finally:
        gp.Model = plain
    return seen


def recover(P, model, trees, name, gap, base, seconds):
    """The rival `name` ("new at ...", or a line's "other") of the questions `trees` as the stored day had it, where the
    node MIQP's time limit gave another tree here: among the trees that the same MIQP passes through in twice its time,
    the only one whose gap to `base` is the logged one (2 decimals). None without exactly one."""
    from ptid.method.sets import basis, canonical, children
    tree = canonical(trees["T"])
    if name.startswith("new at "):
        rest, where = tree, name[7:]
        fam = canonical([*basis(model.leaves), *rest])
        if where != "root" and int(where[1:]) >= len(tree):
            return None
        node = max(fam, key=len) if where == "root" else tree[int(where[1:])]
        kids, out = list(children(fam, model.leaves)[node]), []
    else:
        L = tree[int(name.split()[0][1:])]
        rest = canonical(C for C in tree if C != L)
        fam = canonical([*basis(model.leaves), *rest])
        node = min((C for C in fam if set(L) < set(C)), key=len)
        kids = list(children(fam, model.leaves)[node])
        out = [frozenset(a for a, kid in enumerate(kids) if set(kid) <= set(L))]
    from ptid.runs.node_study import union_search
    start = union_search(model, rest, kids, **({"forbid": out[0]} if out else {}))
    unions = passed_through(lambda: P.node_miqp(model, rest, kids, 2*seconds, exclude=out, start=start))
    if start is not None:
        unions.append(tuple(sorted(start)))
    fits = {canonical([*rest, tuple(sorted(i for a in s for i in kids[a]))]) for s in unions if 2 <= len(s) < len(kids)}
    fits = [T for T in fits if abs(P.score(model, T)-base-gap) <= .00501]
    return fits[0] if len(fits) == 1 else None


def rebuild(row, until):
    """The stored day `row` replayed to hour `until` with the logged orders in place of eq. 17's. Returns ({hour: the
    order problem}, [each hour's gates], [each build of the questions], why it ended early or None)."""
    from ptid.runs import households, main_cases as mc, probe_cert as P, probe_order_exact as poe
    from ptid.runs.node_study import BASE_KW, Simulator
    import day_replay as DR
    DR.settings_of(row, SETTINGS)
    f = DR.case(row, DR.hours_of(row, 1, 0), mc.pf_of(row["splits"]["1"]))
    sim, start = Simulator(f), row["splits"]["1"]["start"]
    first = f.hours-24
    world = households.world(f, sim, first)
    log = {e["hour"]: e for e in hourly(row)}
    now, cases, gates, kappas = {}, {}, {}, []
    menu0, deliver0, order0, shrink0, ask0 = world.menu, world.deliver, P.order, P.shrink, P.ask
    asks, started = [], []

    def ask(model, tree, seconds=P.SECONDS, **kw):
        """The questions, with those that a node MIQP's time limit changed put back as the log has them (`recover`)."""
        trees = ask0(model, tree, seconds, **kw)
        e = log[now.get("hour", -1)+1]                     # built before the hour's menu, on the hour's data
        if not asks and not started and e["asked"]:        # a rival led at once: hour 0 logs the second build only
            started.append(1)
            return trees
        gaps = {**e["open"], **(e.get("closed") or {})}    # every question of the hour
        base = P.score(model, trees[e["lead"]]) if e["lead"] in trees else P.score(model, trees["T"])
        limited = lambda k: k.startswith("new at ") or k.endswith(" other")
        note = dict(hour=e["hour"], questions=len(gaps), recovered=[], lost=[], dropped=[])
        for k, g in gaps.items():
            if limited(k) and (k not in trees or abs(P.score(model, trees[k])-base-g) > .00501):
                T = recover(P, model, trees, k, g, base, seconds)
                note["lost" if T is None else "recovered"].append(k)
                if T is not None:
                    trees[k] = T
        for k in [k for k in trees if k not in gaps and k != e["lead"] and limited(k)]:
            note["dropped"].append(k)                      # the stored day's tree of this name was no question
            del trees[k]
        asks.append(note)
        return trees

    def menu(h):
        if h > until:
            raise Done(None)
        if now.get("hour") != h:
            now.update(hour=h, offers=menu0(h), called=False)
            kappas.clear()
            return now["offers"]
        return menu0(h)

    def shrink(lead, rival, kappa):
        kappas.append(kappa)
        return shrink0(lead, rival, kappa)

    def order(model, pred, lead, delta, fc, up, down, cap, budget, weight=None, offers=None):
        h = now["hour"]
        e, now["called"] = log[h], True
        u = snap(e, offers, model.n, BASE_KW)
        case = SimpleNamespace(model=SimpleNamespace(n=model.n, sigma2=model.sigma2), lead=pred[lead],
                               rivals={k: pred[k] for k in delta}, forecast=fc, up=up, down=down, max_total=cap,
                               now={k: dict(high=P.M-d, kind="inside") for k, d in delta.items()}, margin=P.M,
                               weight=weight or {}, offers=offers)
        g = dict(hour=h, lead=lead == e["lead"], solver="solver" in e,
                 gaps=near({k: P.target(k)-d for k, d in delta.items()}, e["open"], 2),
                 kappa=near(dict(zip(delta, kappas)), e["kappa"], 2),
                 weights=near(weight or {}, e.get("weight") or {}, 4), order=False, value=False)
        J = 0.
        try:
            J = poe.checked_score(case, poe.menu(case, budget), np.zeros(model.n) if u is None else u, budget)[0]
            g["order"] = True
            g["value"] = bool("solver" in e and abs(J-(e["solver"]["J"] if u is not None else 0.)) <= VALUE_TOL)
        except AssertionError:                  # past a limit by the solver's tolerance only: the order counts
            over, J = excess(case, u, e["cost"], budget), poe.order_value(case, u)-e["cost"]
            g.update(over=over, order=over <= LIMIT_TOL, value=bool("solver" in e and abs(J-e["solver"]["J"]) <= VALUE_TOL))
        except StopIteration:                   # an offer the operator's menu dropped
            g["why"] = "not on the menu"
        g.update(J=float(J), logged=(e.get("solver") or {}).get("J"), questions=len(delta))
        if not g["gaps"]:
            g["differs"] = [sorted(set(delta)-set(e["open"])), sorted(set(e["open"])-set(delta))]
        g["ok"] = all(g[k] for k in ("lead", "solver", "gaps", "kappa", "weights", "order", "value"))
        gates[h] = g
        cases[h] = dict(case=case, budget=budget, u=u, solver=e.get("solver"), J=J)
        return u, dict(J=J, bound=J, status="imposed", seconds=0.)

    def deliver(h, u):
        e = log[h]
        if not now["called"]:
            gates[h] = dict(hour=h, ok="solver" not in e, no_problem=True)
        if bool(e.get("order")) != (u is not None):
            raise Done(f"hour {h}: the day bought {'nothing' if u is None else 'an order'}, the log says otherwise")
        dp, dq, d = deliver0(h, u)
        if d and e.get("delivery"):
            gates[h]["delivery"] = all(abs(d.get(k, 0.)-e["delivery"].get(k, 0.)) <= 2e-3
                                       for k in ("kwh_delivered", "settled"))
        return dp, dq, d

    world.menu, world.deliver, P.order, P.shrink, P.ask = menu, deliver, order, shrink, ask
    why = None
    try:
        P.probe_day(f, sim, sim.hours(0, first), start["tree"], first, attached=[x["line"] for x in start["undecided"]],
                    world=world)
    except Done as x:
        why = x.args[0]
    finally:
        P.order, P.shrink, P.ask = order0, shrink0, ask0
    return cases, [gates[h] for h in sorted(gates)], asks, why


def rebuild_job(row, until, out):
    t0 = time.perf_counter()
    cases, gates, asks, why = rebuild(row, until)
    p = Path(out)/f"{row['feeder']}.pkl.gz"
    with gzip.open(str(p)+".part", "wb") as fh:
        pickle.dump(cases, fh)
    os.replace(str(p)+".part", p)
    return dict(feeder=row["feeder"], until=until, gates=gates, asks=asks, why=why, seconds=round(time.perf_counter()-t0, 1),
                code=row["splits"]["1"]["switches"]["code"]["commit"][:8])


# ------------------------------------------------------------------ the solves
def long_run(case, budget, u, groups, seconds, folder=None):
    """PROP's own order MIQP (probe_order_exact.order_miqp, untouched) for `seconds` from the logged order u. Every
    incumbent is recorded (the solver returns its last one only) and scored with the true objective. Returns (the best
    (J, u) of all of them, the bound, the status)."""
    import gurobipy as gp
    from ptid.runs import probe_cert as P, probe_order_exact as poe
    offers = [(i, a, c) for i, opts in groups.items() for a, c in opts[1:]]
    seen, plain = set(), gp.Model

    class Traced(plain):
        def optimize(self, callback=None):
            self.update()
            self.Params.NodefileStart = .5
            if folder:
                self.Params.NodefileDir = str(folder)
            xs = self.getVars()[:len(offers)]

            def keep(model, where):
                if where == gp.GRB.Callback.MIPSOL:
                    seen.add(tuple(k for k, v in enumerate(model.cbGetSolution(xs)) if v > .5))
            super().optimize(keep)
    gp.Model = Traced
    try:
        J, v, _, bound, status = poe.order_miqp(case, budget, seconds=seconds, start=u, gap=P.ORDER_GAP, groups=groups)
    finally:
        gp.Model = plain
    best = (value(case, groups, v, budget), v)              # checked exactly: the solver may pass a limit by 1e-6
    if best[0] == -math.inf:
        best = (0., np.zeros(case.model.n))
    for s in seen:
        w = np.zeros(case.model.n)
        for k in s:
            w[offers[k][0]] = offers[k][1]
        best = max(best, (value(case, groups, w, budget), w), key=lambda b: b[0])
    return best, bound, status


def value(case, groups, u, budget):
    """The order's true value J (CNY), checked against every limit (0 for no order; -inf when a limit is broken)."""
    from ptid.runs import probe_order_exact as poe
    try:
        return poe.checked_score(case, groups, u, budget)[0]
    except AssertionError:
        return -math.inf


def second_run(case, budget, u, groups, seconds, gap=1e-3, rounds=20, cuts=40, tol=1e-5):
    """A second formulation of the same order problem, for its bound. In kW at the offered meters, each separation is
    q_R = c0 + l v + sum_j s_j^2 with s_j = b_j v, one s_j per eigenvector of the quadratic form (at most one per meter with
    an offer, most of them small). The solver then branches on these s_j (its bound of a square on an interval is the
    chord) instead of on products of hundreds of offers. The evidence is bounded as in
    order_miqp: tangents of kappa for delta >= 1/2, the piecewise-linear kappa_upper with q held at its value (both
    sides) below 1/2. Eigenvectors whose squares cannot matter (together less than 0.01 CNY per question) are replaced
    by their largest value, so the bound stays valid. Returns ((J, u), bound, status, {counts})."""
    import gurobipy as gp
    from ptid.method import probe
    from ptid.method.model import env
    from ptid.runs import node_probe, probe_order_exact as poe
    from ptid.runs.node_study import BASE_KW
    GRB, ps = gp.GRB, node_probe.PS
    offers = [(i, a, c) for i, opts in groups.items() for a, c in opts[1:]]
    zero = np.zeros(case.model.n)
    if not offers:
        return (0., zero), 0., "empty", {}
    t0 = time.perf_counter()
    meters = sorted({i for i, _, _ in offers})
    N = len(offers)
    P = np.zeros((len(meters), N))
    for k, (i, a, _) in enumerate(offers):
        P[meters.index(i), k] = a*BASE_KW
    cost = np.array([c for _, _, c in offers])
    m = gp.Model(env=env())
    m.Params.OutputFlag, m.Params.NonConvex, m.Params.Threads, m.Params.MIPGap = 0, 2, 1, gap
    x, buy = m.addMVar(N, vtype=GRB.BINARY), m.addMVar(1, vtype=GRB.BINARY)
    v = m.addMVar(len(meters), lb=-GRB.INFINITY)
    m.addConstr(v == P@x)
    m.addConstr((P != 0.).astype(float)@x <= 1.)
    m.addConstr(x.sum() <= poe.HOMES*buy[0])
    m.addConstr(cost@x <= budget)
    m.addConstr(np.abs(P).sum(0)@x <= case.max_total*BASE_KW)
    m.addConstr(P.sum(0)@x <= (ps.transformer-case.forecast["pcc"])*BASE_KW)
    low, high, y, dy = poe.predictions(case)
    D = dy[:, meters]/BASE_KW@P
    slack_low, slack_high = np.maximum(low-y, 0.), np.maximum(y-high, 0.)     # with no order the band need not hold
    keep = np.abs(D).max(1) > 0.                                # (a tree's voltage outside it, no offer that moves it:
    if np.any((slack_low+slack_high)[~keep] > 0.):              # nothing can be bought)
        m.addConstr(buy[0] == 0.)
    m.addConstr(D[keep]@x-slack_low[keep][:, None]@buy >= (low-y-slack_low)[keep])
    m.addConstr(D[keep]@x+slack_high[keep][:, None]@buy <= (high-y+slack_high)[keep])
    m.update()
    forms, sizes = [], []
    for name, rival in case.rivals.items():
        d, G, W = probe.separation(case.lead, rival, case.model.sigma2)
        A = G[:, meters]/BASE_KW
        lam, V = np.linalg.eigh(A.T@W@A)
        delta, w = poe.margin_of(case)-case.now[name]["high"], poe.weight(case, name)
        forms.append((name, delta, w, float(d@W@d), 2*(d@W@A), [np.sqrt(max(a, 0.))*b for a, b in zip(lam, V.T)][::-1]))
    # the range of every s_j over the order's limits (the LP relaxation)
    relaxed, terms, base = m.relax(), [], 0.
    relaxed.Params.OutputFlag = 0
    rv = [relaxed.getVarByName(q.VarName) for q in v.tolist()]
    obj = gp.LinExpr((-cost).tolist(), x.tolist())
    for name, delta, w, c0, lin, B in forms:
        ranges = []
        for b in B:
            size = float(np.abs(b)@np.abs(P).max(1))
            if ps.psi*w*size**2 < 1e-7:
                ranges.append((-size, size))
                continue
            r = []
            for sense in (GRB.MINIMIZE, GRB.MAXIMIZE):
                relaxed.setObjective(gp.LinExpr(b.tolist(), rv), sense)
                relaxed.optimize()
                r.append(relaxed.ObjVal if relaxed.Status == 2 else math.copysign(size, -1 if sense == GRB.MINIMIZE else 1))
            ranges.append((min(r[0], 0.)-1e-6, max(r[1], 0.)+1e-6))
        top2 = [max(a*a, b*b) for a, b in ranges]
        kept, left = [], 0.
        for j in reversed(range(len(B))):                        # the smallest first
            if ps.psi*w*(left+top2[j])/2 <= .01:                 # kappa rises with at most half of q
                left += top2[j]
            else:
                kept.append(j)
        q = m.addVar(lb=0.)
        t = m.addVar(lb=-GRB.INFINITY, ub=delta)
        squares = []
        for j in kept:
            s = m.addVar(lb=ranges[j][0], ub=ranges[j][1])
            z = m.addVar(lb=0., ub=top2[j])
            m.addConstr(s == gp.LinExpr(B[j].tolist(), v.tolist()))
            if delta >= poe.KAPPA_CONCAVE:
                m.addQConstr(z <= s*s)
            else:
                m.addQConstr(z == s*s)
            squares.append(z)
        total = c0+gp.LinExpr(lin.tolist(), v.tolist())+gp.quicksum(squares)
        top = 40.+20*max(delta, poe.KAPPA_CONCAVE)
        grid = list(np.geomspace(1e-3, top, cuts))
        m.addConstr(q <= total+left)
        if delta >= poe.KAPPA_CONCAVE:
            for g in grid:
                m.addConstr(t <= probe.kappa(delta, g)+poe.kappa_slope(delta, g)*(q-g))
            pwl = None
        else:
            m.addConstr(q >= total)
            up = m.addVar(lb=-GRB.INFINITY)
            m.addConstr(t <= up)
            pwl = [grid, up, top, m.addGenConstrPWL(q, up, *poe.kappa_upper(delta, grid, top))]
        terms.append((q, t, delta, c0, lin, np.array(B), pwl))
        sizes.append(len(kept))
        obj += ps.psi*w*t
        base += ps.psi*w*probe.kappa(delta, c0)
    m.setObjective(obj-base, GRB.MAXIMIZE)
    best, bound = (0., zero), math.inf
    if u is not None and np.any(u):
        best = (value(case, groups, u, budget), u)
        x.Start = np.array([1. if u[i] == a else 0. for i, a, _ in offers])
        buy.Start = np.ones(1)
    seen = set()
    xs_ = x.tolist()

    def note(model, where):
        if where == GRB.Callback.MIPSOL:
            seen.add(tuple(k for k, g in enumerate(model.cbGetSolution(xs_)) if g > .5))
    n_rounds = 0
    for n_rounds in range(1, rounds+1):
        m.Params.TimeLimit = max(1., seconds-(time.perf_counter()-t0))
        m.optimize(note)
        if m.Status in (2, 9):
            bound = min(bound, float(m.ObjBound))                # every round's bound is valid: keep the least
        if m.SolCount == 0 or m.Status != 2:
            break
        kv, added = P@(x.X > .5), 0
        for q, t, delta, c0, lin, B, pwl in terms:
            qs = max(float(c0+lin@kv+((B@kv)**2).sum()), 1e-6)
            if t.X <= probe.kappa(delta, qs)+tol:
                continue
            if pwl is None:
                m.addConstr(t <= probe.kappa(delta, qs)+poe.kappa_slope(delta, qs)*(q-qs))
            else:
                pwl[0].append(qs)
                m.remove(pwl[3])
                pwl[3] = m.addGenConstrPWL(q, pwl[1], *poe.kappa_upper(delta, pwl[0], pwl[2]))
            added += 1
        if not added:
            break
    for s in seen:
        w = np.zeros(case.model.n)
        for k in s:
            w[offers[k][0]] = offers[k][1]
        best = max(best, (value(case, groups, w, budget), w), key=lambda b: b[0])
    return best, max(bound, best[0]), {2: "optimal", 9: "time limit"}.get(m.Status, str(m.Status)), \
        dict(squares=sizes, rounds=n_rounds)


def describe(u, groups, base_kw):
    """An order's size: customers, kWh up and down, CNY."""
    if u is None or not np.any(u):
        return dict(customers=0, up=0., down=0., cost=0.)
    on = np.flatnonzero(u)
    return dict(customers=len(on), up=round(float(u[u > 0].sum()*base_kw), 4), down=round(float(-u[u < 0].sum()*base_kw), 4),
                cost=round(sum(c for i in on for a, c in groups[i] if a == u[i]), 3))


def solve(day, name, hour, long=LONG, second=SECOND, folder=None):
    from ptid.runs import main_cases as mc, probe_order_exact as poe
    from ptid.runs.node_study import BASE_KW
    mc.probe_settings((12., 2000., 30000., 20000.), (), "VAL0")
    with gzip.open(day, "rb") as fh:
        c = pickle.load(fh)[hour]
    case, budget, u = c["case"], c["budget"], c["u"]
    groups = poe.menu(case, budget)
    zero = np.zeros(case.model.n)
    B, best = c["J"], zero if u is None else u
    t0 = time.perf_counter()
    (J2, u2), U2, st2, info = second_run(case, budget, u, groups, second)
    t1 = time.perf_counter()
    if J2 > B:
        B, best = J2, u2
    J1, U1, st1 = None, math.inf, "not needed"
    if U2-B > .01*abs(U2)+.01:
        (J1, u1), U1, st1 = long_run(case, budget, best, groups, long, folder)
        if J1 > B:
            B, best = J1, u1
    t2 = time.perf_counter()
    logged = c["solver"]
    on = zero if u is None else u
    return dict(feeder=name, hour=hour, V=c["J"], B=B, U=min(U1, U2, logged["bound"]+5e-4), bound20=logged["bound"],
                status20=logged["status"], long=dict(J=J1, bound=U1 if math.isfinite(U1) else None, status=st1,
                          seconds=round(t2-t1, 1)),
                second=dict(J=J2, bound=U2, status=st2, seconds=round(t1-t0, 1), **info),
                offers=sum(len(g)-1 for g in groups.values()), questions=len(case.rivals),
                low_delta=sum(poe.margin_of(case)-s["high"] < .5 for s in case.now.values()),
                order=describe(u, groups, BASE_KW), best=describe(best, groups, BASE_KW),
                shared=int(np.sum((on != 0) & (best == on))))


def check(day, n, seed):
    """Both solvers against probe_order_exact.exact (full enumeration) on n reduced menus of a rebuilt day: up to 6
    meters with up to 5 offers, the responses scaled up in half of the draws and the questions moved close to their
    target (delta < 0.6) in half of them. A bound below the optimum, a value above it or a missed proof is a failure."""
    from ptid.runs import main_cases as mc, probe_order_exact as poe
    mc.probe_settings((12., 2000., 30000., 20000.), (), "VAL0")
    with gzip.open(day, "rb") as fh:
        D = pickle.load(fh)
    rng, bad, low = random.Random(seed), 0, 0
    for _ in range(n):
        c = D[rng.choice(sorted(D))]
        case, scale = c["case"], rng.choice([1., 1., 5., 20.])
        offers = {i: rng.sample(case.offers[i], min(5, len(case.offers[i])))
                  for i in rng.sample(sorted(case.offers), min(6, len(case.offers)))}
        rivals = {k: dict(t, ds=case.lead["ds"]+scale*(t["ds"]-case.lead["ds"])) for k, t in case.rivals.items()}
        case = SimpleNamespace(**{**vars(case), "offers": offers, "rivals": rivals})
        if rng.random() < .5:
            case.now = {k: dict(high=case.margin-rng.uniform(.01, .6), kind="inside") for k in case.now}
        budget = rng.choice([c["budget"], 20., 3.])
        g = poe.menu(case, budget)
        J = poe.exact(case, budget, g)[0]
        (J2, _), U2, s2, _ = second_run(case, budget, None, g, 60.)
        (J1, _), U1, _ = long_run(case, budget, None, g, 60.)
        low += any(case.margin-s["high"] < .5 for s in case.now.values())
        if U2 < J-.02 or U1 < J-.02 or max(J1, J2) > J+.01 or s2 != "optimal" or J2 < J-max(2e-3*J, .04):
            bad += 1
            print(f"FAILED: optimum {J:.3f}, second {J2:.3f} (bound {U2:.3f}, {s2}), long {J1:.3f} (bound {U1:.3f})")
    print(f"{n} reduced menus, {low} with a delta below 1/2: {bad} failures")
    return bad == 0


# ------------------------------------------------------------------ the run
def halt(pool):
    """End the pool now: its running rebuilds are not needed any more."""
    for p in list((getattr(pool, "_processes", None) or {}).values()):
        p.terminate()
    pool.shutdown(wait=False, cancel_futures=True)


def write(path, row):
    with open(path, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(row)+"\n")


def run(sample_file, out, plans, workers, long=LONG, second=SECOND, blocks=(81, 82), only=None):
    """Rebuild every stored day, longest first, and solve its hours' order problems as soon as it is there. The days of
    seeds 82-86 are rebuilt beside seed 81's to keep the machine busy, but none of their hours is solved before seed
    81's gate and controls have passed; if they fail, the run ends. A resumed run keeps the finished days and hours."""
    out = Path(out)
    (out/"days").mkdir(parents=True, exist_ok=True)
    (out/"nodes").mkdir(exist_ok=True)
    S = json.load(open(sample_file, encoding="utf-8"))
    want, rows = defaultdict(list), {r["feeder"]: r for r in rows_of(plans) if not only or r["feeder"] in only}
    assert not only or set(only) == set(rows)
    drawn = {(h["feeder"], h["hour"]) for h in S["hours"]}
    for n, r in rows.items():
        for e in hourly(r):
            if e.get("solver"):
                s = stratum(n, e)
                if s[1] in blocks:
                    want[n].append(dict(feeder=n, hour=e["hour"], set=s[0], block=s[1], kind=s[2]))
    assert not set(map(seed_of, want))-set(range(81, 87)) and (len(blocks) < 2 or drawn <= {
        (n, h["hour"]) for n, hs in want.items() for h in hs})
    done = {r["feeder"]: r for r in rows_of([out/"days.jsonl"])} if (out/"days.jsonl").exists() else {}
    solved = {(r["feeder"], r["hour"]): r for r in rows_of([out/"hours.jsonl"])} if (out/"hours.jsonl").exists() else {}
    say = lambda *a: print(time.strftime("%H:%M:%S", time.gmtime()), *a, flush=True)
    days_of = lambda b: {n for n, hs in want.items() if hs[0]["block"] == b}
    kind = {(n, h["hour"]): h["kind"] for n, hs in want.items() for h in hs}
    jobs, queue, passed = {}, [], None              # queue: (priority, order, what, feeder, hour), the least first

    def queue_hours(name):
        ok = {g["hour"] for g in done[name]["gates"] if g["ok"]}
        for h in want[name]:
            if h["hour"] in ok and (name, h["hour"]) not in solved:
                heapq.heappush(queue, (1 if h["block"] == 81 else 3, len(solved), "hour", name, h["hour"]))

    def fill():
        while queue and len(jobs) < workers:
            _, _, what, n, h = heapq.heappop(queue)
            j = (pool.submit(rebuild_job, rows[n], 23, str(out/"days")) if what == "day" else
                 pool.submit(solve, str(out/"days"/f"{n}.pkl.gz"), n, h, long, second, str(out/"nodes")))
            jobs[j] = (what, n, h)

    def gate():
        """Seed 81: the share of its sampled hours that failed the rebuild, and its controls."""
        every = [(n, h["hour"]) for n in days_of(81) for h in want[n]]
        ok = {(n, g["hour"]) for n in days_of(81) for g in done[n]["gates"] if g["ok"]}
        hs = [x for x in every if x in drawn]
        bad = [x for x in hs if x not in ok]
        lost = [x for x in every if x in solved and kind[x] == "proved" and not control_ok(solved[x])]
        say(f"GATE seed 81: {len(bad)} of {len(hs)} drawn hours failed the rebuild ({sum(x not in ok for x in every)} of "
            f"all {len(every)}); controls that improved by more than their gap: {len(lost)}")
        return len(bad) <= GATE_SHARE*len(hs) and not lost

    def rebuilt_ok():
        hs = [(n, h["hour"]) for n in days_of(81) for h in want[n] if (n, h["hour"]) in drawn]
        ok = {(n, g["hour"]) for n in days_of(81) if n in done for g in done[n]["gates"] if g["ok"]}
        left = {n for n in days_of(81) if n not in done}
        return left, sum(1 for x in hs if x not in ok and x[0] not in left)/max(len(hs), 1)

    took = lambda n: rows[n]["splits"]["1"]["seconds"]-sum((e.get("solver") or {}).get("seconds", 0.)
                                                           for e in hourly(rows[n]))
    with ProcessPoolExecutor(workers) as pool:
        order_ = sorted((n for n in want if n not in done), key=lambda n: (want[n][0]["block"], -took(n)))
        for k, n in enumerate(order_):
            heapq.heappush(queue, (0 if want[n][0]["block"] == 81 else 2, k, "day", n, -1))
        for n in done:
            if want[n][0]["block"] == 81:
                queue_hours(n)
        say(f"{len(order_)} days to rebuild, {len(solved)} hours solved before, {workers} workers")
        while True:
            left = [*((n, w) for w, n, _ in jobs.values()), *((q[3], q[2]) for q in queue)]
            if passed is None and not any(seed_of(n) == 81 for n, _ in left):
                passed = gate() if 81 in blocks else True
                if not passed:
                    say("STOP: seed 81 did not pass; no further hour is solved")
                    halt(pool)
                    return False
                for n in done:
                    if want.get(n) and want[n][0]["block"] != 81:
                        queue_hours(n)
            fill()
            if not jobs:
                break
            finished, _ = wait(jobs, return_when=FIRST_COMPLETED)
            for j in finished:
                what, n, h = jobs.pop(j)
                try:
                    r = j.result()
                except Exception as x:
                    write(out/"errors.jsonl", dict(what=what, feeder=n, hour=h, error=f"{type(x).__name__}: {x}"[:500]))
                    say(f"ERROR {what} {n} {h}: {type(x).__name__}: {x}")
                    if what == "day":
                        r = dict(feeder=n, until=None, gates=[], asks=[], why="error", seconds=None)
                    else:
                        continue
                if what == "day":
                    done[n] = r
                    write(out/"days.jsonl", r)
                    ok = {g["hour"] for g in r["gates"] if g["ok"]}
                    good = sum(h["hour"] in ok for h in want[n])
                    say(f"day {n}: order problems that pass {good} of {len(want[n])}, all rebuilt hours "
                        f"{len(ok)} of {len(r['gates'])}, {(r['seconds'] or 0)/60:.1f} min"
                        + "".join(f", {k} at hour {a['hour']}: {', '.join(a[k])}" for a in r["asks"]
                                  for k in ("recovered", "lost", "dropped") if a[k])
                        + (f", ended: {r['why']}" if r["why"] else ""))
                    if want[n][0]["block"] == 81 or passed:
                        queue_hours(n)
                    if passed is None and seed_of(n) == 81 and rebuilt_ok()[1] > GATE_SHARE:
                        say("STOP: more than 10% of seed 81's drawn hours failed the rebuild")
                        halt(pool)
                        return False
                else:
                    solved[n, h] = r
                    write(out/"hours.jsonl", r)
                    say(f"hour {n} {h}: V {r['V']:.2f} B {r['B']:.2f} U {r['U']:.2f} (20 s bound {r['bound20']:.2f}); long "
                        f"{r['long']['status']}, second {r['second']['status']}")
    say("ALL DONE")
    return True


def control_ok(r):
    """A proved hour's order may gain at most its 1% gap: the best order found is at most the logged bound."""
    return r["B"] <= r["bound20"]+max(5e-3*abs(r["bound20"]), .05)


# ------------------------------------------------------------------ the readout
def measures(X, groups, draws):
    """Section 6 for the stopped hours X of one set (weights w)."""
    V, B, U, w = (np.array([h[k] for h in X], float) for k in ("V", "B", "U", "w"))
    loss = np.where(B > 1e-9, 1-V/np.where(B > 1e-9, B, 1.), 0.)
    proved = np.where(U > 1e-9, 1-V/np.where(U > 1e-9, U, 1.), 0.)
    G = np.array([groups.index(h["group"]) for h in X])
    pick = np.random.default_rng(SEED).integers(0, len(groups), (draws, len(groups)))
    N = np.stack([np.bincount(p, minlength=len(groups)) for p in pick]).astype(float)
    by = lambda a: N@np.bincount(G, w*a, len(groups))             # each draw's weighted sum of a over its groups
    ci = lambda a: [round(float(q), 4) for q in np.nanpercentile(a, [2.5, 97.5])]
    median = lambda a: round(float(np.interp(.5, np.cumsum(w[np.argsort(a)])/w.sum(), np.sort(a))), 4)
    mean = lambda a: round(float(w@a/w.sum()), 4)
    one = np.ones(len(X))
    p, sh = float(1-(w@V)/(w@B)), float(w@(loss > .05)/w.sum())
    pci = ci(1-by(V)/by(B))
    verdict = ("near-best" if p <= .02 and pci[1] <= .05 and sh <= .10 else
               "material" if p > .05 or sh > .25 else "in between")
    return dict(
        hours=len(X), pooled_loss=round(p, 4), pooled_ci=pci, share_over_5=round(sh, 4), share_ci=ci(by(loss > .05)/by(one)),
        mean_loss=mean(loss), mean_ci=ci(by(loss)/by(one)),       # every hour equal
        median_loss=median(loss), max_loss=round(float(loss.max()), 4), no_better=mean(B <= V+.01),
        median_proved_loss=median(proved), pooled_proved_loss=round(float(1-(w@V)/(w@U)), 4),
        proved_1pct=mean(U-B <= .01*np.abs(U)+.01), value_top5=round(float(np.sort(V)[::-1][:max(1, len(V)//20)].sum()
                                                                       / max(V.sum(), 1e-9)), 3),
        loss_score_mean=mean((B-V)*4.6/20000), loss_cny_mean=mean(B-V), loss_cny_max=round(float((B-V).max()), 2),
        long=dict(Counter(h["r"]["long"]["status"] for h in X)), second=dict(Counter(h["r"]["second"]["status"] for h in X)),
        second_seconds=[round(float(q), 1) for q in np.percentile([h["r"]["second"]["seconds"] for h in X], [50, 75, 90, 100])],
        verdict=verdict)


def read(sample_file, out, plans, draws=10000):
    """Section 6 on the drawn hours (each stratum weighted back to its size) and on every hour that passed the gate.
    Per set: the pooled found loss 1 - sum w V / sum w B with its 95% interval (bootstrap over the 24 (seed, n) groups),
    the share of hours losing more than 5%, the losses with every hour equal, the proved loss, the verdict."""
    S = json.load(open(sample_file, encoding="utf-8"))
    R = {(r["feeder"], r["hour"]): r for r in rows_of([Path(out)/"hours.jsonl"])}
    frame, stat = defaultdict(list), {}
    for r in rows_of(plans):
        for e in hourly(r):
            if e.get("solver"):
                frame[stratum(r["feeder"], e)].append((r["feeder"], e["hour"]))
    drawn = {(h["feeder"], h["hour"]) for h in S["hours"]}
    groups = sorted({group_of(n) for v in frame.values() for n, _ in v})
    res = dict(groups=len(groups), strata={"/".join(map(str, s)): dict(
        problems=len(v), solved=sum(x in R for x in v), drawn=sum(x in drawn for x in v),
        drawn_solved=sum(x in drawn and x in R for x in v)) for s, v in sorted(frame.items(), key=str)},
        above_a_bound=[list(x) for x, r in R.items() if not control_ok(r)])
    for part, take in (("drawn", drawn), ("all", None)):
        H = []
        for s, v in frame.items():
            mine = [x for x in v if x in R and (take is None or x in take)]
            H += [dict(set=s[0], kind=s[2], V=R[x]["V"], B=R[x]["B"], U=R[x]["U"], r=R[x], w=len(v)/len(mine),
                       group=group_of(x[0])) for x in mine]
        res[part] = {f"{a} {k}": measures(X, groups, draws) for a in "AM" for k in ("stopped", "proved")
                     if (X := [h for h in H if h["set"] == a and h["kind"] == k])}
    return res


def main():
    a = argparse.ArgumentParser()
    b = a.add_subparsers(dest="what", required=True)
    p = b.add_parser("sample")
    p.add_argument("plans", nargs="+")
    p.add_argument("--out", required=True)
    p = b.add_parser("rebuild")
    for x in ("plan", "feeder", "until", "out"):
        p.add_argument(x)
    p = b.add_parser("solve")
    for x in ("day", "hour"):
        p.add_argument(x)
    p.add_argument("--long", type=float, default=LONG)
    p.add_argument("--second", type=float, default=SECOND)
    p = b.add_parser("check")
    for x in ("day", "n", "seed"):
        p.add_argument(x)
    p = b.add_parser("run")
    p.add_argument("sample")
    p.add_argument("out")
    p.add_argument("plans", nargs="+")
    p.add_argument("--workers", type=int, required=True)
    p.add_argument("--long", type=float, default=LONG)
    p.add_argument("--second", type=float, default=SECOND)
    p.add_argument("--only", help="days of seeds 82-86 to run again after seed 81 has passed (names, with commas)")
    p = b.add_parser("read")
    p.add_argument("sample")
    p.add_argument("out")
    p.add_argument("plans", nargs="+")
    a = a.parse_args()
    if a.what == "sample":
        S = sample(rows_of(a.plans))
        with open(a.out, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(S, fh, indent=1)
        print(S["frame"], len(S["hours"]))
    elif a.what == "rebuild":
        Path(a.out).mkdir(parents=True, exist_ok=True)
        r = rebuild_job(next(r for r in rows_of([a.plan]) if r["feeder"] == a.feeder), int(a.until), a.out)
        for g in r["gates"]:
            print(g)
        print({k: v for k, v in r.items() if k != "gates"})
    elif a.what == "solve":
        print(json.dumps(solve(a.day, Path(a.day).name.split(".")[0], int(a.hour), a.long, a.second)))
    elif a.what == "check":
        sys.exit(0 if check(a.day, int(a.n), int(a.seed)) else 1)
    elif a.what == "run":
        only = a.only and a.only.split(",")
        sys.exit(0 if run(a.sample, a.out, a.plans, a.workers, a.long, a.second, (82,) if only else (81, 82), only) else 1)
    else:
        print(json.dumps(read(a.sample, a.out, a.plans), indent=1))


if __name__ == "__main__":
    main()
