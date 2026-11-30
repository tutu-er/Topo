"""Algorithm 2, certificate-driven probing (2026-11-30): a probing day asks exactly the certificate's questions about
the identified cabinet lines, and stops ordering once they are answered.

Why (seed-81 development, CASE_STUDIES.md section H): the earlier day (node_probe2.probe_day) also asked whether
pairs of homes form a sub-lateral, questions the certificate never asks. On A1_1 they took 23 of 24 order hours and
none settled, while the cabinet's own question closed in the one hour it got. Its order value (kappa per question,
priced, over a 6-customer shortlist) and its priority and back-off rules were added one by one; this day replaces
them with one question set, one order rule and one feedback rule.

Certificate of a cabinet line L of the tree T (node_probe2.certify): T scores better by m = 4.6 than
  (a) the node flip test's alternatives at L's node: T without L, and T with L replaced by another union of that
      node's children (the node MIQP's best, and every union one child away from L);
  (b) the one-meter check's alternatives: T with one meter moved into or out of L.
A cabinet line is a line of T that holds two or more lines of T.

One probing day from T, on all data so far:
  1. Questions: the alternatives of (a) and (b) for every cabinet line of T that score within m of T, fixed for the
     day. With none, the day is passive.
  2. Devices: a one-meter question whose meter cannot take an order of DEVICE_KW gets a temporary device there (what
     one 16 A socket carries: a portable battery or a controllable heater), at most DEVICES a day, the most open first.
  3. Every hour (closed loop on all data so far):
     a. refit T and every alternative (bounded least squares, sigma^2 re-estimated); the leader is the best scored;
        the open questions are the trees within m of it, with shortfalls delta_R = m - gap_R;
     b. model check: z of the last hour under the last leader (about N(0, 1) when the model holds); after an order
        hour with z > Z_MISFIT the next order may move half the power (down to 1/8), and it doubles back after an
        order hour that fits;
     c. order: u maximising sum_R min(1, e_R(u) / delta_R), the expected number of open questions this hour answers
        (e_R = q_R / 2, the expected evidence of the hour against R, eq. 13; a share of a question when it needs more
        than an hour), within the participants' and devices' room, the power cap (AGG_SHARE of the feeder's mean
        load, times the model check's factor) and the voltage band of every tree; Gurobi, global (non-convex QCQP).
        Ties go to the smaller order (TIE_KW), so an order that adds nothing is not bought and one that more than
        answers a question is trimmed. Orders draw Q at the loads' power factor.
  4. End of the day: the leader; Algorithm 1 on all data replaces it only when its tree scores better by m
     (node_probe2.refit with prev = the leader).
"""
from __future__ import annotations

import math
import time

import gurobipy as gp
import numpy as np

from ptid.method import probe
from ptid.method.model import env
from ptid.method.sets import basis, canonical, children
from ptid.runs import node_probe, node_probe2
from ptid.runs.node_probe2 import hour_fit, meter_moves, outcome, polish
from ptid.runs.node_study import BASE_KW, M, Simulator, join, model_of, node_label, score

AGG_SHARE = .25        # an hour's orders move at most this share of the feeder's mean hourly load (seed-81 iteration 2:
                       # orders of 40-200% made the linear model misfit)
DEVICES = 2            # temporary devices per probing day
DEVICE_KW = 3.7        # one 16 A household socket (7 kW would be a 32 A wallbox that needs an installation)
DEVICE_CNY = 500.      # a device for one day: equipment and a crew visit
ORDER_TAN = float(np.tan(np.arccos(.95)))   # orders draw Q at the loads' power factor (the case's 0.95)
Z_MISFIT = 3.          # model check: passive hours on seed 81 gave z with mean -0.18 and sd 0.79
ORDER_SECONDS = 10.    # Gurobi's limit for one hour's order
TIE_KW = 1e-4          # ties go to the smaller order: 1e-4 questions per kW (a device's order answers about 0.03 per kW
                       # an hour), so an order that adds nothing is not bought and one that more than answers is trimmed
SECONDS = node_probe2.SECONDS


# ------------------------------------------------------------------ questions
def cabinet_lines(tree):
    """The lines of the tree that hold two or more of its lines."""
    tree = canonical(tree)
    return [L for L in tree if sum(set(C) < set(L) for C in tree) >= 2]


def alternatives(model, tree, L, seconds=SECONDS):
    """{name: tree} the certificate of line L compares with: one-meter moves across L, L's node without L, every union
    one child away from L at that node, and the node MIQP's best other union there."""
    n, tree = model.n, canonical(tree)
    out = {f"meter {i}": T for i, (_, _, T) in meter_moves(model, tree, n, cross=L).items()}
    rest = canonical(C for C in tree if C != L)
    fam = canonical([*basis(model.leaves), *rest])
    parent = min((C for C in fam if set(L) < set(C)), key=len)
    kids = list(children(fam, model.leaves)[parent])
    chosen = {a for a, kid in enumerate(kids) if set(kid) <= set(L)}
    out["none"] = rest
    for a in range(len(kids)):
        S = chosen ^ {a}
        if 2 <= len(S) < len(kids):
            out[f"flip {a}"] = canonical([*rest, tuple(sorted(i for b in S for i in kids[b]))])
    other = node_label(model, tree, L, seconds)["other"]
    if other is not None:
        out["other"] = canonical([*rest, tuple(other)])
    return out


def questions(model, tree, seconds=SECONDS):
    """{name: tree} of the certificate's alternatives that score within m of the tree (the first name of a tree kept),
    with the tree itself as "T"; and {name: meter} for the one-meter questions."""
    tree = canonical(tree)
    h0, trees, meters, seen = score(model, tree), {"T": tree}, {}, {tree}
    for c, L in enumerate(cabinet_lines(tree)):
        for name, T in alternatives(model, tree, L, seconds).items():
            T = canonical(T)
            if T not in seen and score(model, T)-h0 < M:
                seen.add(T)
                trees[f"L{c} {name}"] = T
                if name.startswith("meter"):
                    meters[f"L{c} {name}"] = int(name.split()[1])
    return trees, meters


def place_devices(gaps, meters, room):
    """The meters of the open one-meter questions (smallest gap first) that cannot take an order of DEVICE_KW, at most
    DEVICES of them. gaps: {question: gap}; meters: {question: meter}; room: headroom per meter (pu)."""
    out = []
    for k in sorted(meters, key=lambda k: gaps[k]):
        i = meters[k]
        if room[i] < DEVICE_KW/BASE_KW and i not in out:
            out.append(i)
    return out[:DEVICES]


# ------------------------------------------------------------------ the hour's order
def evidence(seps, u):
    """{question: e_R(u)}: the expected evidence of one hour against each rival, q_R(u) / 2 (eq. 13)."""
    return {k: float((d+G@u)@W@(d+G@u))/2 for k, (d, G, W) in seps.items()}


def value(seps, delta, u):
    e = evidence(seps, u)
    return sum(min(1., e[k]/delta[k]) for k in seps)


def order(model, pred, lead, delta, fc, up, down, cap, seconds=ORDER_SECONDS):
    """The hour's order (pu per meter) maximising sum_R min(1, e_R(u) / delta_R) - TIE_KW * sum |u| (kW) within the
    room (up, down), the cap (pu, on sum |u|), the transformer and every tree's voltage band. Returns (u or None,
    value, solver status)."""
    seps = {k: probe.separation(pred[lead], pred[k], model.sigma2) for k in delta}
    J = np.flatnonzero((up > 0) | (down > 0))
    if not len(J) or cap <= 0:
        return None, value(seps, delta, np.zeros(model.n)), None
    ps, sv = node_probe.PS, math.sqrt(model.sigma2)/2
    lo, hi = fc["v0sq"]-(ps.band[1]-ps.z*sv)**2, fc["v0sq"]-(ps.band[0]+ps.z*sv)**2
    with gp.Model(env=env()) as m:
        for key, val in dict(TimeLimit=seconds, NonConvex=2, Threads=1, MIPGap=1e-6).items():
            m.setParam(key, val)
        x = m.addMVar(len(J), lb=-down[J]*BASE_KW, ub=up[J]*BASE_KW)       # kW
        a = m.addMVar(len(J), lb=0.)
        p = m.addMVar(len(seps), lb=0., ub=1.)
        m.addConstr(a >= x)
        m.addConstr(a >= -x)
        m.addConstr(a.sum() <= cap*BASE_KW)
        m.addConstr(x.sum() <= (ps.transformer-fc["pcc"])*BASE_KW)
        for t in pred.values():
            m.addConstr(t["dy"][:, J]@x/BASE_KW >= lo-t["y"])
            m.addConstr(t["dy"][:, J]@x/BASE_KW <= hi-t["y"])
        for j, (k, (d, G, W)) in enumerate(seps.items()):
            A = G[:, J]/BASE_KW
            m.addConstr(.5*(x@(A.T@W@A)@x)+(A.T@W@d)@x+.5*float(d@W@d) >= delta[k]*p[j])
        m.setObjective(p.sum()-TIE_KW*a.sum(), gp.GRB.MAXIMIZE)
        m.optimize()
        if m.SolCount == 0:
            return None, value(seps, delta, np.zeros(model.n)), int(m.Status)
        u = np.zeros(model.n)
        u[J] = np.where(np.abs(x.X) > 1e-3, x.X, 0.)/BASE_KW            # below 1 W: no order at that meter
        status = int(m.Status)
    return (u if np.any(u) else None), value(seps, delta, u), status


def cost_of(u):
    """CNY for one hour: extra consumption at price_up, reduced consumption at price_down (per kWh)."""
    ps = node_probe.PS
    return float(np.sum(np.where(u > 0, ps.price_up, ps.price_down)*np.abs(u)))*BASE_KW


# ------------------------------------------------------------------ one day, one ladder
def probe_day(f, sim, data, tree, first_hour, seconds=SECONDS):
    """One probing day from `tree` on `data`. Returns (data with the day, the hourly log, the day's targets, the
    leader's tree at the end of the day)."""
    model, _ = model_of(data)
    tree, _ = polish(model, tree, f.n)
    trees, meters = questions(model, tree, seconds)
    H = {k: score(model, T) for k, T in trees.items()}
    up, down = node_probe.participants(f)
    devices = place_devices({k: H[k]-H["T"] for k in meters}, meters, up) if DEVICES else []
    if devices:
        up, down = up.copy(), down.copy()
        up[devices] = down[devices] = DEVICE_KW/BASE_KW
    cap = AGG_SHARE*float(data["P"].sum(axis=1).mean())
    scale, lead, log = 1., "T", []
    for h in range(24):
        model, _ = model_of(data)
        fit = hour_fit(model, trees[lead]) if log else None
        if log and log[-1]["order"] is not None:
            scale = max(scale/2, 1/8) if fit > Z_MISFIT else min(2*scale, 1.)
        H = {k: score(model, T) for k, T in trees.items()}
        lead = min(H, key=H.get)
        delta = {k: M-(H[k]-H[lead]) for k in H if k != lead and H[k]-H[lead] < M}
        entry = dict(hour=h, lead=lead, open={k: round(M-v, 2) for k, v in delta.items()}, fit=fit, scale=scale,
                     order=None, cost=0.)
        u = None
        if delta:
            fc = dict(probe.forecast(data, data["P"], data["Q"], first_hour+h), tan=ORDER_TAN)
            pred = {k: probe.prediction(model, trees[k], fc) for k in [lead, *delta]}
            u, v, status = order(model, pred, lead, delta, fc, up, down, cap*scale)
            seps = {k: probe.separation(pred[lead], pred[k], model.sigma2) for k in delta}
            entry.update(value=round(v, 3), status=status,
                         passive={k: round(e, 3) for k, e in evidence(seps, np.zeros(model.n)).items()})
            if u is not None:
                entry.update(order={int(i): float(u[i]) for i in np.flatnonzero(u)}, cost=cost_of(u),
                             expect={k: round(e, 3) for k, e in evidence(seps, u).items()})
        log.append(entry)
        data = join(data, sim.hours(first_hour+h, 1, u, None if u is None else ORDER_TAN*u))
    model, _ = model_of(data)
    H = {k: score(model, T) for k, T in trees.items()}
    lead = min(H, key=H.get)
    targets = dict(questions=len(trees)-1, lines=len(cabinet_lines(tree)), devices=[int(i) for i in devices],
                   lead=lead, end={k: round(H[k]-H[lead], 2) for k in H if k != lead and H[k]-H[lead] < 2*M})
    return data, log, targets, trees[lead]


def one(f, D_tree, splits=(1, 2), seconds=SECONDS):
    """The equal-data ladder (node_probe2.one's row format): 8 + 0 is the proposed tree on 8 passive days; k + (8-k)
    runs Algorithm 1 on the first 8 - k days and then k probing days."""
    t0 = time.perf_counter()
    sim = Simulator(f)
    model, _ = model_of(sim.history())
    ref, moves = node_probe2.finish(model, D_tree, seconds)
    row = dict(feeder=f.name, rule="cert", proposed=outcome(model, D_tree, f, seconds),
               proposed_finished=dict(**outcome(model, ref, f, seconds), moves=moves), splits={})
    for k in splits:
        s0 = time.perf_counter()
        start = f.hours-24*k
        data = sim.hours(0, start)
        tree, model, moves, _ = node_probe2.refit(data, seconds)
        split = dict(start=dict(**outcome(model, tree, f, seconds), moves=moves), days=[])
        for d in range(k):
            data, log, targets, lead = probe_day(f, sim, data, tree, start+24*d, seconds)
            tree, model, moves, kept = node_probe2.refit(data, seconds, prev=lead)
            orders = [e for e in log if e["order"] is not None]
            split["days"].append(dict(day=d+1, **outcome(model, tree, f, seconds), targets=targets, moves=moves,
                                      kept=kept, cost=sum(e["cost"] for e in log)+DEVICE_CNY*len(targets["devices"]),
                                      hours=len(orders), homes=sum(len(e["order"]) for e in orders),
                                      kwh=sum(abs(a) for e in orders for a in e["order"].values())*BASE_KW,
                                      rivals=[len(e["open"]) for e in log],
                                      hourly=[dict(e, cost=round(e["cost"], 1),
                                                   order={i: round(a*BASE_KW, 2) for i, a in (e["order"] or {}).items()})
                                              for e in log]))
        split["seconds"] = time.perf_counter()-s0
        row["splits"][str(k)] = split
    row["seconds"] = time.perf_counter()-t0
    return row
