"""Algorithm 2, certificate-driven probing (2026-11-30): a probing day asks exactly the certificate's questions about
the identified cabinet lines, and stops ordering once they are answered.

Why (seed-81 development, CASE_STUDIES.md section H): the earlier day (node_probe2.probe_day) also asked whether
pairs of homes form a sub-lateral, questions the certificate never asks. On A1_1 they took 23 of 24 order hours and
none settled, while the cabinet's own question closed in the one hour it got. Its order value (kappa per question,
priced, over a 6-customer shortlist) and its priority and back-off rules were added one by one; this day replaces
them with one question set, one order rule and two feedback rules (the model check, and realised against predicted
evidence).

Certificate of a cabinet line L of the tree T (node_probe2.certify): T scores better by m = 4.6 than
  (a) the node flip test's alternatives at L's node: T without L, and T with L replaced by another union of that
      node's children (the node MIQP's best, and every union one child away from L);
  (b) the one-meter check's alternatives: T with one meter moved into or out of L.
A cabinet line is a line of T that holds two or more lines of T.

One probing day from T, on all data so far:
  0. Answered (2026-11-30): the certificate is read at the end of the day, and every hour adds evidence about
     N(e, 2e) against each alternative (eq. 13) whether or not anything is ordered. So a question counts as answered
     at hour h only when its gap stays at least m to the end of the day with 95% confidence if the rest of the day is
     passive: gap >= m + max(0, Z_DAY sqrt(2E) - E), E = the passive evidence expected over the hours left (`margin`,
     E from e_R(0) at SAMPLE_HOURS, `passive_rate`). The term is at most Z_DAY^2 / 2 = 1.34. (Seed 81, A1_1: home
     27's gap reached 4.80 at hour 6, the orders stopped, and one passive hour took it to 4.26, where it ended the
     day; the same rule as `day_enough`.)
  1. Questions: the alternatives of (a) and (b) for every cabinet line of T that are not answered at the start of the
     day (within m + Z_DAY^2 / 2 of T, then the margin), and (LATERAL_QUESTIONS, 2026-11-30) the laterals the tree
     may miss that an order can test (`additions`: 2-4 single-meter children of a node with a flexible meter among
     them). When such a lateral becomes the leader, the questions are asked again from it (the others were built
     without it), and every lateral confirmed that day stays a question, "drop A", until answered (`drops`).
     Otherwise fixed for the day. With none, the day is passive.
  2. Devices (a labelled sensitivity, off by default; the user, 2026-11-30): a temporary plug-in device at the meter
     of an open one-meter question that the participants cannot answer within the day with 95% confidence (a day's
     evidence E is about N(E, 2E): needed E - 1.64 sqrt(2 E) >= delta; E from day_estimate, the participants' best
     orders for that question alone at SAMPLE_HOURS), at most DEVICES a day, the most open first.
     It adds up to DEVICE_UP_KW (a heater or a charger on a household socket, held for hours) and can lower the
     meter's draw by at most DEVICE_DOWN_KW (a plug-in inverter's limit; more would need an installed grid-tie
     inverter).
  3. Every hour (closed loop on all data so far):
     a. refit T and every alternative (bounded least squares, sigma^2 re-estimated); the leader is the best scored;
        the open questions are the trees not answered against it (step 0, its E times kappa_R of step b), with
        shortfalls delta_R = margin_R - gap_R;
     b. realised against predicted evidence (2026-11-30, the user: "reflect the model error each time"): under one
        leader, each open question's gap change in an hour, r_h, against that hour's eq. 13 prediction e_h (the
        order placed, or none). When the model holds r_h ~ N(e_h, 2 e_h). kappa_R = (1 + sum r / 2) / (1 + sum e / 2)
        (`kappa_of`: the posterior mean of the realised share with the prior N(1, 1)), within [KAPPA_MIN, 1]; the
        order and the answered rule then use kappa_R e_R (`shrink`). (Off by default, REFRESH:) when some question's sum r falls short of sum e
        at 95% (`falls_short`: sum r < sum e - Z_DAY sqrt(2 sum e)), the pair is not what the model says (seed-81 replays:
        evidence came at 0.29 of eq. 13 where neither tree is the true one, 1.36 where the leader is nearer): the
        tree is searched again on all data, as at the end of the day (with REFRESH_ALGORITHM1: Algorithm 1, its tree
        kept only when it beats the leader by m, `node_probe2.refit`; otherwise the leader alone), and its questions
        are asked again (step 1, `ask`, for the hours left), at most once in REFRESH_HOURS. A new leader or new
        questions start the sums again;
     c. model check: z of the last hour under the last leader (about N(0, 1) when the model holds); after an order
        hour with z > Z_MISFIT the next order may move half the power (down to 1/8), and it doubles back after an
        order hour that fits;
     d. order (eq. 15): the offers (each meter: 1/4 ... 4/4 of its room, up or down, at most one) maximising
        J = psi sum_R [kappa(delta_R, q_R(u)) - kappa(delta_R, q_R(0))] - cost(u), kappa(delta, q) = E min(delta, Z),
        Z ~ N(q/2, q), the expected evidence of the hour against R counted up to its shortfall (eq. 13), within the
        CNY budget, the homes limit, the power cap (`order_cap`: AGG_SHARE of the customers' summed mean demand, the
        consumption before PV and batteries in the DER cases, times the model check's factor), the transformer and every tree's voltage band (`order`): the exact optimum over the 6 customers
        whose best single offer is worth most; accepted when the predicted gain is enough (every open question on
        track to close by the end of the day: e_R >= delta_R / hours left); otherwise the certified per-rival MIQP
        started from it, until 1% of its bound or 20 s. With no positive J, no order. Orders draw Q at the loads'
        power factor. (order_oa implements the exact mixed-integer convex reformulation of
        experiments/probe_order/probe_convex_reformulation.md; on seed-81 hours its bound stayed 30x / 50% above the
        best order after 120 s, so it is kept for tests and benchmarks: diagnostics/order_oa_bench.py.)
  4. End of the day: the leader; Algorithm 1 on all data replaces it only when its tree scores better by m
     (node_probe2.refit with prev = the leader). Algorithm 1 ends with the decided tree (node_probe2.decided: a line
     kept only when its removal costs at least m; 2026-11-30, night), at the ladder's start, each day's end and 8 + 0.
"""
from __future__ import annotations

import math
from itertools import combinations
import time
from types import SimpleNamespace

import gurobipy as gp
import numpy as np

from ptid.method import probe
from ptid.method.model import env
from ptid.method.sets import basis, canonical, children
from ptid.runs import node_probe, node_probe2
from ptid.runs.node_probe2 import hour_fit, meter_moves, outcome, polish
from ptid.runs.node_study import BASE_KW, M, Simulator, join, model_of, node_label, score
from ptid.runs.probe_order_exact import kappa_slope, order_miqp, shortlist_exact

AGG_SHARE = .25        # an hour's orders move at most this share of the feeder's mean absolute net power (order_cap;
                       # seed-81 iteration 2:
                       # orders of 40-200% made the linear model misfit)
DEVICES = 0            # temporary devices per probing day (main_cases' switch `devices`: 2, a sensitivity)
DEVICE_UP_KW = 2.3     # added load: a 10 A continuous draw at 230 V, what plug-in chargers use on a 16 A socket all day
DEVICE_DOWN_KW = .8    # lowered draw: a plug-in inverter's export limit (0.6-0.8 kW in European rules)
DEVICE_CNY = 500.      # a device for one day: equipment and a crew visit
SAMPLE_HOURS = (3, 9, 13, 19, 21)   # hours whose orders estimate a day's evidence (day_estimate)
Z_DAY = 1.64           # a day's evidence must reach the shortfall with 95% confidence (A1_1: expected 1.4 against
                       # 0.37 without a device, realised 0.21)
ORDER_TAN = float(np.tan(np.arccos(.95)))   # orders draw Q at the loads' power factor (the case's 0.95)
Z_MISFIT = 3.          # model check: passive hours on seed 81 gave z with mean -0.18 and sd 0.79
ORDER_GAP = .01        # the certified MIQP stops within 1% of its bound ...
ORDER_SECONDS = 20.    # ... or after 20 s (seed 81: no hour reached a proof in 20-120 s; diagnostics/order_*_bench)
KAPPA_MIN = .25        # feedback (step 3b): a question's realised share of the predicted evidence, taken no lower ...
LATERAL_QUESTIONS = True    # step 1 also asks about the laterals the tree may miss that an order can test
                            # (`additions`). Seed 81, M1_0, 7 + 1 (diagnostics/lateral_question_check.py): the day asked
                            # "add 37 38 39", confirmed it and ended with 52 of 52 meters right (49 without, and at
                            # 8 + 0), for 63 CNY against 369
REFRESH = False        # ... and with REFRESH a 95% shortfall searches the questions again. Off (2026-11-30, night): it
                       # fired on seed 81 three times (M1_0 and A2s2_0 at hour 7, M1_0 again with Algorithm 1) and changed
                       # no certificate, while it adds a moving part; kappa stays
REFRESH_HOURS = 6      # at most once in this many hours
REFRESH_ALGORITHM1 = True   # that search runs Algorithm 1 on all data first (the end of the day's step)
OA_GAP = .01           # order_oa (the DC reformulation; benchmark and tests only): stop within 1% of the bound
OA_ROUNDS = 200        # outer-approximation rounds at most
OA_SECONDS = 30.       # and seconds at most (the best order found is used)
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


def additions(model, tree, up, sizes=(2, 3, 4)):
    """{name: tree} with one line added that the tree may miss: the union of 2-4 single-meter children of one node of
    the tree, with a flexible meter (up > 0) among them, so an order can test it (a lateral whose meters the tree hangs
    on the node one by one; seed 81, M1_0: homes 37-39, 37 with a 4 kW battery, scored 1.89 worse than without it after
    8 passive days)."""
    tree, out = canonical(tree), {}
    for node, kids in children(tree, model.leaves).items():
        singles = [k[0] for k in kids if len(k) == 1 and k[0] < model.n]
        for s in sizes:
            for combo in combinations(singles, s):
                if len(combo) < len(kids) and any(up[i] > 0 for i in combo):
                    out["add "+" ".join(map(str, combo))] = canonical([*tree, combo])
    return out


def questions(model, tree, seconds=SECONDS, within=M, up=None):
    """{name: tree} of the certificate's alternatives that score within `within` of the tree (the first name of a tree
    kept), with the tree itself as "T"; and {name: meter} for the one-meter questions. With LATERAL_QUESTIONS and the
    participants' room `up`, also the laterals the tree may miss (`additions`) within `within`."""
    tree = canonical(tree)
    h0, trees, meters, seen = score(model, tree), {"T": tree}, {}, {tree}
    for c, L in enumerate(cabinet_lines(tree)):
        for name, T in alternatives(model, tree, L, seconds).items():
            T = canonical(T)
            if T not in seen and score(model, T)-h0 < within:
                seen.add(T)
                trees[f"L{c} {name}"] = T
                if name.startswith("meter"):
                    meters[f"L{c} {name}"] = int(name.split()[1])
    if LATERAL_QUESTIONS and up is not None:
        for name, T in additions(model, tree, up).items():
            if T not in seen and score(model, T)-h0 < within:
                seen.add(T)
                trees[name] = T
    return trees, meters


def order_cap(data, f=None):
    """The most power an hour's orders may move (pu): AGG_SHARE of the customers' demand. Plain homes: the sum over
    meters of each meter's mean metered power, the mean load as before (the A cases' caps are unchanged). Microgrids
    (2026-11-30, night): their consumption before PV and battery (main_cases.Case.demand over the case's hours), as a
    DR programme sizes its calls; their PCC exchange let PV and batteries cancel or hide it (M had twice A's flexible
    power, 130-211 kW, but a smaller cap, 5-11 kW against 8.5-13.6), so an M case now gets its A twin's cap."""
    if f is not None and getattr(f, "der", ""):
        return AGG_SHARE*float(f.demand(0)[0][:4*f.hours].sum(axis=1).mean())
    return AGG_SHARE*float(np.abs(data["P"]).mean(axis=0).sum())


def place_devices(gaps, meters, room, short):
    """The meters of the open one-meter questions that the participants cannot answer within the day (short: those
    questions), smallest gap first, that cannot take DEVICE_UP_KW already, at most DEVICES of them.
    gaps: {question: gap}; meters: {question: meter}; room: up headroom per meter (pu)."""
    out = []
    for k in sorted(meters, key=lambda k: gaps[k]):
        i = meters[k]
        if k in short and room[i] < DEVICE_UP_KW/BASE_KW and i not in out:
            out.append(i)
    return out[:DEVICES]


def day_enough(E, delta):
    """A day with expected evidence E (about N(E, 2E)) reaches the shortfall delta with 95% confidence."""
    return E-Z_DAY*math.sqrt(2*max(E, 0.)) >= delta


def margin(rate, hours_left):
    """The gap a question needs now to keep at least m to the end of the day with 95% confidence when the hours left
    are passive (their evidence about N(E, 2E), E = rate x hours left): m + max(0, Z_DAY sqrt(2E) - E), at most
    m + Z_DAY^2 / 2."""
    E = max(rate, 0.)*hours_left
    return M+max(0., Z_DAY*math.sqrt(2*E)-E)


def passive_rate(model, trees, lead, keys, data, first_hour):
    """{question: the passive evidence expected per hour against it, e_R(0) = q_R(0) / 2, the mean over
    SAMPLE_HOURS}."""
    rate = dict.fromkeys(keys, 0.)
    for h in SAMPLE_HOURS:
        fc = dict(probe.forecast(data, data["P"], data["Q"], first_hour+h), tan=ORDER_TAN)
        pl = probe.prediction(model, trees[lead], fc)
        for k in keys:
            d, _, W = probe.separation(pl, probe.prediction(model, trees[k], fc), model.sigma2)
            rate[k] += float(d@W@d)/2/len(SAMPLE_HOURS)
    return rate


def day_estimate(model, trees, lead, k, gap, data, first_hour, up, down, cap, budget):
    """Expected evidence of one day against question k from the participants alone: at each of SAMPLE_HOURS the
    shortlist's best order for k alone, its expected evidence e_k = q_k / 2 (eq. 13); their mean times 24."""
    total = 0.
    for h in SAMPLE_HOURS:
        fc = dict(probe.forecast(data, data["P"], data["Q"], first_hour+h), tan=ORDER_TAN)
        pred = {x: probe.prediction(model, trees[x], fc) for x in (lead, k)}
        case = SimpleNamespace(model=model, lead=pred[lead], rivals={k: pred[k]}, forecast=fc, up=up, down=down,
                               max_total=cap, now={k: dict(high=gap, kind="inside")})
        _, u, _ = shortlist_exact(case, budget)
        d, G, W = probe.separation(pred[lead], pred[k], model.sigma2)
        total += float((d+G@u)@W@(d+G@u))/2
    return 24*total/len(SAMPLE_HOURS)


# ------------------------------------------------------------------ the hour's order
def evidence(seps, u):
    """{question: e_R(u)}: the expected evidence of one hour against each rival, q_R(u) / 2 (eq. 13)."""
    return {k: float((d+G@u)@W@(d+G@u))/2 for k, (d, G, W) in seps.items()}


def enough(seps, delta, u, hours_left):
    """The predicted gain is enough: every open question is on track to close by the end of the day, its expected
    evidence this hour e_R(u) at least delta_R / hours_left."""
    e = evidence(seps, u)
    return all(e[k] >= delta[k]/hours_left for k in delta)


def order(model, pred, lead, delta, fc, up, down, cap, budget, hours_left):
    """The hour's order (eq. 15 over the offer menu): the exact optimum over the 6 customers whose best single offer is
    worth most (probe_order_exact.shortlist_exact); accepted when it is enough; otherwise the certified per-rival
    MIQP (probe_order_exact.order_miqp, each rival's kappa bounded through its own q) started from it, stopped within
    ORDER_GAP of its bound or after ORDER_SECONDS. Returns (u in pu or None, info)."""
    t0 = time.perf_counter()
    case = SimpleNamespace(model=model, lead=pred[lead], rivals={k: pred[k] for k in delta}, forecast=fc, up=up,
                           down=down, max_total=cap, now={k: dict(high=M-d, kind="inside") for k, d in delta.items()})
    seps = {k: probe.separation(pred[lead], pred[k], model.sigma2) for k in delta}
    J0, u0, _ = shortlist_exact(case, budget)
    info = dict(short6=float(J0))
    if np.any(u0) and enough(seps, delta, u0, hours_left):
        info.update(rule="enough", J=float(J0), seconds=time.perf_counter()-t0)
        return u0, info
    J, u, _, bound, status = order_miqp(case, budget, seconds=ORDER_SECONDS, start=u0, gap=ORDER_GAP)
    if J0 >= J:
        J, u = J0, u0
    info.update(rule="miqp", J=float(J), bound=float(bound), status=status, seconds=time.perf_counter()-t0)
    return (u if J > 0 and np.any(u) else None), info


def order_oa(model, pred, lead, delta, fc, up, down, cap, budget, homes, gap=OA_GAP, rounds=OA_ROUNDS,
             seconds=OA_SECONDS, curvature="diagonal", trace=None):
    """The hour's order maximising J (eq. 15) over the offer menu, by outer approximation.

    In kW on the offered meters, V(v) = sum_R kappa(delta_R, q_R(v)) with q_R = (d + A v)' W (d + A v). kappa(delta,
    |z|^2) - |z|^2 / 2 is concave in z (probe_convex_reformulation.md), so H(v) = V(v) - v' D v / 2 is concave when
    D - sum_R A' W A is positive semidefinite: "lambda_max" takes D = lambda_max(sum_R A' W A) I (the note's L),
    "diagonal" its Gershgorin row sums |.| (a meter no question sees then gets no credit). With one offer per meter,
    v_i^2 = sum_a p_a^2 x_a on every choice, so J = psi [H(Px) + sum_a D_i p_a^2 x_a / 2 - V(0)] - c'x is concave in
    the binaries x. A MILP master bounds H by tangent planes (valid everywhere, exact where taken), proposes an order,
    which is scored exactly; a plane is added there; it stops when the master's bound U is within `gap` of the best J
    (or after `rounds` or `seconds`). Returns (u in pu or None, info: J, the bound, rounds, seconds, offers)."""
    t0, ps = time.perf_counter(), node_probe.PS
    rivals = {k: pred[k] for k in delta}
    menu = list(probe.feasible_blocks(model, pred[lead], rivals, fc, up, down, budget, BASE_KW, ps))
    info = dict(J=0., bound=0., rounds=0, seconds=0., offers=len(menu))
    if not menu or cap <= 0:
        return None, info
    meters = sorted({int(i) for i, _, _ in menu})
    P = np.zeros((len(meters), len(menu)))                    # kW of offer a at its meter
    for a, (i, s, _) in enumerate(menu):
        P[meters.index(int(i)), a] = s*BASE_KW
    cost = np.array([c for _, _, c in menu])
    terms = []
    for k in delta:
        d, G, W = probe.separation(pred[lead], pred[k], model.sigma2)
        terms.append((delta[k], d, G[:, meters]/BASE_KW, W))
    curv = sum(A.T@W@A for _, _, A, W in terms)               # the Hessian of sum_R q_R / 2
    D = (np.abs(curv).sum(1) if curvature == "diagonal"
         else np.full(len(meters), max(float(np.linalg.eigvalsh(curv)[-1]), 0.)))
    V = lambda v: sum(probe.kappa(dl, float((d+A@v)@W@(d+A@v))) for dl, d, A, W in terms)
    H = lambda v: V(v)-.5*v@(D*v)

    def grad_H(v):
        g = -D*v
        for dl, d, A, W in terms:
            r = W@(d+A@v)
            g = g+kappa_slope(dl, max(float((d+A@v)@r), 1e-300))*2*(A.T@r)
        return g

    sv = math.sqrt(model.sigma2)/2
    lo, hi = fc["v0sq"]-(ps.band[1]-ps.z*sv)**2, fc["v0sq"]-(ps.band[0]+ps.z*sv)**2
    zero, best, B = np.zeros(len(meters)), None, 0.
    V0 = V(zero)
    with gp.Model(env=env()) as m:
        m.setParam("Threads", 1)
        x = m.addMVar(len(menu), vtype=gp.GRB.BINARY)
        theta = m.addVar(lb=-gp.GRB.INFINITY, ub=sum(dl for dl, *_ in terms))      # H <= V <= sum delta
        m.addConstr((P != 0).astype(float)@x <= 1.)                               # one offer per meter
        m.addConstr(cost@x <= budget)
        m.addConstr(x.sum() <= homes)
        m.addConstr(np.abs(P).sum(0)@x <= cap*BASE_KW)
        m.addConstr(P.sum(0)@x <= (ps.transformer-fc["pcc"])*BASE_KW)
        for t in [pred[lead], *rivals.values()]:
            Dy = t["dy"][:, meters]/BASE_KW@P
            m.addConstr(Dy@x >= lo-t["y"])
            m.addConstr(Dy@x <= hi-t["y"])
        m.setObjective(ps.psi*theta+ps.psi*.5*(D@P**2)@x-cost@x-ps.psi*V0, gp.GRB.MAXIMIZE)
        m.addConstr(theta <= H(zero)+grad_H(zero)@P@x)
        for r in range(1, rounds+1):
            m.optimize()
            if m.SolCount == 0:
                break
            U, xs = float(m.ObjBound), np.round(x.X)
            v = P@xs
            J = ps.psi*(V(v)-V0)-float(cost@xs)
            if J > B:
                B, best = J, v
            info.update(J=B, bound=U, rounds=r, seconds=time.perf_counter()-t0)
            if trace is not None:
                trace.append((r, round(U, 2), round(B, 2), round(J, 2), round(info["seconds"], 2)))
            if U-B <= max(gap*B, 1e-6) or info["seconds"] > seconds:
                break
            m.addConstr(theta <= H(v)+grad_H(v)@(P@x-v))
    if best is None:
        return None, info
    u = np.zeros(model.n)
    u[meters] = best/BASE_KW
    return u, info


def cost_of(u):
    """CNY for one hour: extra consumption at price_up, reduced consumption at price_down (per kWh)."""
    ps = node_probe.PS
    return float(np.sum(np.where(u > 0, ps.price_up, ps.price_down)*np.abs(u)))*BASE_KW


# ------------------------------------------------------------------ one day, one ladder
def kappa_of(realised, predicted):
    """The share of eq. 13's evidence an open question has realised under the current leader (step 3b). Its hourly
    gap changes r_h ~ N(kappa e_h, 2 e_h) give kappa = sum r / sum e with precision sum e / 2; with the prior
    kappa ~ N(1, 1) the posterior mean is (1 + sum r / 2) / (1 + sum e / 2), taken within [KAPPA_MIN, 1] (never
    above the model's own prediction)."""
    return min(1., max(KAPPA_MIN, (1+realised/2)/(1+predicted/2)))


def falls_short(realised, predicted):
    """The realised evidence is short of the predicted at 95% (about N(E, 2E) when the model holds)."""
    return realised < predicted-Z_DAY*math.sqrt(2*max(predicted, 0.))


def shrink(lead, rival, kappa):
    """The rival as the hour's order sees it after the feedback: its score-side prediction moved toward the leader's
    by sqrt(kappa), so q_R(u) and e_R(u) are kappa times eq. 13's; its voltages (for the band) unchanged."""
    a = math.sqrt(kappa)
    return dict(rival, s=lead["s"]+a*(rival["s"]-lead["s"]), ds=lead["ds"]+a*(rival["ds"]-lead["ds"]))


def ask(model, tree, data, first_hour, hours_left, seconds=SECONDS, up=None):
    """Step 1 from `tree`: polish it, take the certificate's alternatives (and with LATERAL_QUESTIONS the missed
    laterals an order can test) within m + Z_DAY^2 / 2 and keep those not answered for the hours left. Returns (trees
    with the polished tree as "T", {question: meter}, {question: its passive rate against "T"})."""
    tree, _ = polish(model, tree, model.n)
    trees, meters = questions(model, tree, seconds, within=M+Z_DAY**2/2, up=up)
    H = {k: score(model, T) for k, T in trees.items()}
    rate = passive_rate(model, trees, "T", [k for k in trees if k != "T"], data, first_hour)
    trees = {k: T for k, T in trees.items() if k == "T" or H[k]-H["T"] < margin(rate[k], hours_left)}
    return trees, {k: i for k, i in meters.items() if k in trees}, rate


def drops(tree, confirmed):
    """{"drop A": tree without A} for each lateral A confirmed today that `tree` has: a confirmed lateral stays a
    question until its evidence reaches the answered rule (M1_0: re-asking from the tree with 37-39 lost the question,
    its gap stayed below m and the end of the day's decided step dropped it again)."""
    tree = canonical(tree)
    return {"drop "+" ".join(map(str, A)): canonical(C for C in tree if C != A) for A in confirmed if A in tree}


def probe_day(f, sim, data, tree, first_hour, seconds=SECONDS):
    """One probing day from `tree` on `data`. Returns (data with the day, the hourly log, the day's targets, the
    leader's tree at the end of the day)."""
    model, _ = model_of(data)
    up, down = node_probe.participants(f)
    trees, meters, rate = ask(model, tree, data, first_hour, 24, seconds, up=up)
    H = {k: score(model, T) for k, T in trees.items()}
    rates = {"T": rate}
    cap = order_cap(data, f)
    cap_hour, cap_day = node_probe2.CAPS[node_probe2.ARM]      # CNY (main_cases' --budget)
    gaps, estimate = {k: H[k]-H["T"] for k in meters}, {}
    if DEVICES:
        for k in meters:
            if M-gaps[k] > 0 and up[meters[k]] < DEVICE_UP_KW/BASE_KW:
                estimate[k] = day_estimate(model, trees, "T", k, gaps[k], data, first_hour, up, down, cap, cap_hour)
    short = {k for k, e in estimate.items() if not day_enough(e, M-gaps[k])}
    devices = place_devices(gaps, meters, up, short) if DEVICES else []
    if devices:
        up, down = up.copy(), down.copy()
        up[devices], down[devices] = DEVICE_UP_KW/BASE_KW, DEVICE_DOWN_KW/BASE_KW
    scale, lead, log, spent = 1., "T", [], 0.
    acc, last, refreshed, refreshes = {}, {}, 0, 0     # step 3b: {question: [sum r, sum e]}, {question: (gap, e)}
    confirmed = []                                      # laterals an "add" leader confirmed today
    questions0, lines0 = len(trees)-1, len(cabinet_lines(trees["T"]))
    for h in range(24):
        model, _ = model_of(data)
        fit = hour_fit(model, trees[lead]) if log else None
        if log and log[-1]["order"] is not None:
            scale = max(scale/2, 1/8) if fit > Z_MISFIT else min(2*scale, 1.)
        H = {k: score(model, T) for k, T in trees.items()}
        prev, lead = lead, min(H, key=H.get)
        if lead != prev:                                # a new leader: the realised evidence starts again
            acc = {}
        else:                                           # last hour's realised gap change against its prediction
            for k, (g, e) in last.items():
                a = acc.setdefault(k, [0., 0.])
                a[0], a[1] = a[0]+H[k]-H[lead]-g, a[1]+e
        last = {}
        relead = lead != prev and lead.startswith("add")    # a missed lateral confirmed: the questions of the tree
        refresh = relead or (REFRESH and h-refreshed >= REFRESH_HOURS                # with it (M1_0: home 27's question,
                             and any(falls_short(*a) for a in acc.values()))         # built without it, fell out of reach)
        kept = None
        if refresh:
            start = trees[lead]
            if relead:
                confirmed.append(tuple(sorted(int(i) for i in lead.split()[1:])))
            if REFRESH_ALGORITHM1 and not relead:       # the end of the day's step, now: replaced only by m
                start, model, _, kept = node_probe2.refit(data, seconds, prev=start)
            trees, _, rate = ask(model, start, data, first_hour+h, 24-h, seconds, up=up)
            back = drops(trees["T"], confirmed)
            if back:
                trees.update(back)
                rate.update(passive_rate(model, trees, "T", list(back), data, first_hour+h))
            H = {k: score(model, T) for k, T in trees.items()}
            lead, rates, acc, refreshed, refreshes = "T", {"T": rate}, {}, h, refreshes+1
        if lead not in rates:
            rates[lead] = passive_rate(model, trees, lead, [k for k in trees if k != lead], data, first_hour)
        kappa = {k: kappa_of(*acc[k]) if k in acc else 1. for k in trees if k != lead}
        need = {k: margin(kappa[k]*rates[lead][k], 24-h) for k in trees if k != lead}
        delta = {k: need[k]-(H[k]-H[lead]) for k in need if H[k]-H[lead] < need[k]}
        entry = dict(hour=h, lead=lead, open={k: round(H[k]-H[lead], 2) for k in delta},
                     need={k: round(need[k], 2) for k in delta}, kappa={k: round(kappa[k], 2) for k in delta},
                     refresh=refresh, refresh_kept=kept, fit=fit, scale=scale, order=None, cost=0.)
        u, budget = None, min(cap_hour, cap_day-spent)
        if delta and budget > 1e-6:
            fc = dict(probe.forecast(data, data["P"], data["Q"], first_hour+h), tan=ORDER_TAN)
            pred = {k: probe.prediction(model, trees[k], fc) for k in [lead, *delta]}
            felt = {lead: pred[lead], **{k: shrink(pred[lead], pred[k], kappa[k]) for k in delta}}
            u, info = order(model, felt, lead, delta, fc, up, down, cap*scale, budget, 24-h)
            seps = {k: probe.separation(pred[lead], pred[k], model.sigma2) for k in delta}     # eq. 13 as it is
            e = evidence(seps, np.zeros(model.n) if u is None else u)
            last = {k: (H[k]-H[lead], e[k]) for k in delta}
            entry.update(solver={k: round(v, 3) if isinstance(v, float) else v for k, v in info.items()},
                         passive={k: round(x, 3) for k, x in evidence(seps, np.zeros(model.n)).items()})
            if u is not None:
                entry.update(order={int(i): float(u[i]) for i in np.flatnonzero(u)}, cost=cost_of(u),
                             expect={k: round(e[k], 3) for k in delta})
        spent += entry["cost"]
        log.append(entry)
        data = join(data, sim.hours(first_hour+h, 1, u, None if u is None else ORDER_TAN*u))
    model, _ = model_of(data)
    H = {k: score(model, T) for k, T in trees.items()}
    lead = min(H, key=H.get)
    targets = dict(questions=questions0, lines=lines0, devices=[int(i) for i in devices],
                   estimate={k: round(e, 2) for k, e in estimate.items()}, refreshes=refreshes, confirmed=confirmed,
                   lead=lead, end={k: round(H[k]-H[lead], 2) for k in H if k != lead and H[k]-H[lead] < 2*M})
    return data, log, targets, trees[lead]


def head(f, D_tree, seconds=SECONDS):
    """The ladder's 8 + 0 rows from the proposed tree: as identified, and after root swap and polish. The ladder's
    parts (head, passive_rung, split_rung) share nothing (the Simulator is stateless), so main_cases runs them side by
    side; one() runs them in a row."""
    t0 = time.perf_counter()
    model, _ = model_of(Simulator(f).history())
    if node_probe2.DECIDED:                     # rows made before Algorithm 1 ended with the decided tree
        D_tree = node_probe2.decided(model, D_tree)[0]
    ref, moves = node_probe2.finish(model, D_tree, seconds)
    if node_probe2.DECIDED:
        ref = node_probe2.decided(model, ref)[0]
    return dict(feeder=f.name, rule="cert", proposed=outcome(model, D_tree, f, seconds),
                proposed_finished=dict(**outcome(model, ref, f, seconds), moves=moves), splits={},
                head_seconds=time.perf_counter()-t0)


def passive_rung(f, seconds=SECONDS):
    """The fair 8 + 0: the ladder's own Algorithm 1 run on the 8 passive days."""
    t0 = time.perf_counter()
    data = Simulator(f).history()
    model, _ = model_of(data)
    passive, _, passive_moves, _ = node_probe2.refit(data, seconds)
    return dict(**outcome(model, passive, f, seconds), moves=passive_moves, seconds=time.perf_counter()-t0)


def split_rung(f, k, seconds=SECONDS):
    """(8 - k) + k: Algorithm 1 on the first 8 - k days, then k probing days, each ended by Algorithm 1."""
    s0 = time.perf_counter()
    sim = Simulator(f)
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
    return split


def assemble(top, passive, splits):
    """The ladder row from its parts; "seconds" is the parts' total (the time one worker would take)."""
    row = dict(top, passive=passive, splits={str(k): s for k, s in splits.items()})
    row["seconds"] = top["head_seconds"]+passive["seconds"]+sum(s["seconds"] for s in splits.values())
    return row


def one(f, D_tree, splits=(1, 2), seconds=SECONDS):
    """The equal-data ladder (node_probe2.one's row format): 8 + 0 is the proposed tree on 8 passive days; k + (8-k)
    runs Algorithm 1 on the first 8 - k days and then k probing days."""
    return assemble(head(f, D_tree, seconds), passive_rung(f, seconds), {k: split_rung(f, k, seconds) for k in splits})
