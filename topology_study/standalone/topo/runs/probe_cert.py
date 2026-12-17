"""Algorithm 2, probing as a sequential likelihood-ratio test (2026-11-30; simplified 2026-12-01 to one rule per
part): a probing day asks about the trees one edit away from its leader, orders what is worth most per CNY, and stops
ordering once every question is answered.

Why (seed-81 development, CASE_STUDIES.md section H): the earlier day (node_probe2.probe_day) asked whether pairs of
homes form a sub-lateral, which an order rarely settles; on A1_1 those questions took 23 of 24 order hours and none
settled. Its priority, back-off and acceptance rules were added one by one; this day has one question set, one stop
rule, one calibration and one order rule.

Certificate of a cabinet line L of the tree T (node_probe2.certify): T scores better by m = 4.6 (about ln 100, a
likelihood ratio of 100) than
  (a) the node flip test's alternatives at L's node: T without L, and T with L replaced by another union of that
      node's children (the node MIQP's best, and every union one child away from L);
  (b) the one-meter check's alternatives: T with one meter moved into or out of L.
A cabinet line is a line of T that holds two or more lines of T.

One probing day from T, on all data so far:
  0. Stop (answered): a question counts as answered at hour h when its gap is at least m (`margin`; for the unmetered
     load's place PLACE_MARGIN, m + ln 50: `target`), checked every hour. (Until 2026-12-04 it also had to stay at
     least m to the end of the day with 95% confidence if the rest of the day was passive: gap >= m + max(0, Z_DAY
     sqrt(2E) - E), E the passive evidence expected over the hours left, at most Z_DAY^2 / 2 = 1.34 more; the user
     dropped it, Z_DAY = 0, as 1% of the orders' value rested on it.)
  1. Questions (`ask`): the leader's one-edit rivals (`questions`): for every line L of T, a meter moved across L, L
     removed, L one child bigger or smaller at its node (at a cabinet line also the node MIQP's best other union, so
     the certificate's own alternatives are all asked); a lateral added (`additions`: 2-4 single-meter children of
     a node with a flexible meter among them, the trace a missed lateral leaves); and at every node with 5 or more
     children the node MIQP's best new line (`new_lines`: a cabinet line the tree misses); and the questions attached to
     the day's tree (ATTACH, since 2026-12-06): T + L for each line L that Algorithm 1's decided step dropped when it
     made T (or the previous day's end). Kept within m of T (the place margin for the load's places),
     then while not answered. If a rival scores better by m, the day starts again from it (at most CLIMB times).
     Whenever the leader beats the tree the questions were built from by m, they are asked again from the new leader,
     and the trees they were built from stay rivals (M1_0: a confirmed lateral stays a question until its removal is
     answered). With STEADY (the combined day, 2026-12-01) the working tree thus changes only on decided evidence; the
     hourly leader, which plans the orders and is the day's result, changes only to a tree better than it by
     LEAD_MARGIN = m (the user, 2026-12-04; until then the best-scored tree every hour), so it is the working tree.
     With no question the day is passive.
  2. Devices (a labelled sensitivity, off by default; the user, 2026-11-30): a temporary plug-in device at the meter
     of an open one-meter question that the participants cannot answer within the day with 95% confidence (a day's
     evidence E is about N(E, 2E): needed E - 1.64 sqrt(2 E) >= delta; E from day_estimate, the participants' best
     orders for that question alone at SAMPLE_HOURS), at most DEVICES a day, the most open first.
     It adds up to DEVICE_UP_KW (a heater or a charger on a household socket, held for hours) and can lower the
     meter's draw by at most DEVICE_DOWN_KW (a plug-in inverter's limit; more would need an installed grid-tie
     inverter).
  3. Every hour (closed loop on all data so far):
     a. refit T and every rival (bounded least squares, sigma^2 re-estimated); the leader changes only to a tree that
        scores better than it by LEAD_MARGIN (a new leader: step 1 from it); the open questions are the rivals not answered against it (step 0, with E times
        kappa_R of step b), with shortfalls delta_R = margin_R - gap_R;
     b. calibration (2026-11-30, the user: "reflect the model error each time"): under one leader, each open
        question's gap change in an hour, r_h, against that hour's eq. 13 prediction e_h (the order placed, or none).
        When the model holds r_h ~ N(e_h, 2 e_h) if the leader is right, N(-e_h, 2 e_h) if the rival is. kappa_R
        (`kappa_of`, KAPPA = "usefulness"): the posterior mean of the share of the predicted evidence that arrives,
        either way, with the prior N(1, 1), within [KAPPA_MIN, 1]; the order and the stop rule then use kappa_R e_R
        (`shrink`). Which way the evidence goes is followed by p_R and pi_R through the gap, not by kappa. A new
        leader starts the sums again;
     c. order (eq. 15): the offers (each meter: 1/4 ... 4/4 of its room, up or down, at most one) maximising
        J = psi sum_R w_R [kappa(delta_R, q_R(u)) - kappa(delta_R, q_R(0))] - cost(u), kappa(delta, q) = E min(delta,
        Z), Z ~ N(q/2, q), the expected evidence of the hour against R counted up to its shortfall (eq. 13; q_R times
        kappa_R of step b), w_R = 2 / (1 + e^(gap_R / 2)) (HG-W, the half-gap weights, HALF_GAP: the default since
        the second freeze, 2026-12-06; `question_weights`, recomputed every hour); with HALF_GAP off, the first
        freeze's w_R = 2 p_R (phi_R - pi_R) / n * m / delta_R:
        p_R = 1/(1 + e^gap_R) the chance the leader is wrong on R, pi_R the chance R is decided for the leader (gap
        at least its target, m or PLACE_MARGIN) at the end of the day with no more orders, phi_R the same chance if the best order for R alone is
        placed every hour left (PHI; `order_rate`), both with kappa_R; within the
        CNY budget, the homes limit, the power cap (`order_cap`: AGG_SHARE of the customers' summed mean demand, the
        consumption before PV and batteries in the DER cases), the transformer and every tree's voltage band
        (`order`): the certified per-rival MIQP, until 1% of its bound or 20 s, started from the exact optimum over
        the 6 customers whose best single offer is worth most. With no positive J, no order. Orders draw Q at the
        loads' power factor. The last hour's fit z under the leader is logged (`hour_fit`), not acted on. (order_oa
        implements the exact mixed-integer convex reformulation of
        experiments/probe_order/probe_convex_reformulation.md; on seed-81 hours its bound stayed 30x / 50% above the
        best order after 120 s, so it is kept for tests and benchmarks: diagnostics/order_oa_bench.py.)
  4. End of the day: the leader climbs on all data as in step 1 (`climb`, END_CLIMB); Algorithm 1 on all data
     replaces it only when its tree scores better by m (node_probe2.refit with prev = the climbed leader).
     Algorithm 1 ends with the decided tree (node_probe2.decided: a line kept only when its removal costs at least m;
     2026-11-30, night), at the ladder's start, each day's end and 8 + 0.
"""
from __future__ import annotations

import math
from itertools import combinations
import time
from types import SimpleNamespace
import numpy as np

from topo.method import probe
from topo.method.model import balance
from topo.method.sets import basis, canonical, children, laminar
from topo.method.search import node_miqp
from topo.runs import households, node_probe, node_probe2
from topo.runs.node_probe2 import hour_fit, meter_moves, outcome, polish
from topo.runs.node_study import BASE_KW, M, Simulator, join, model_of, node_label, score, union_search
from topo.runs.probe_order_exact import order_miqp, shortlist_exact

AGG_SHARE = .25        # an hour's orders move at most this share of the feeder's mean absolute net power (order_cap;
                       # seed-81 iteration 2:
                       # orders of 40-200% made the linear model misfit)
DEVICE_CNY = 500.      # a device for one day: equipment and a crew visit
SAMPLE_HOURS = (3, 9, 13, 19, 21)   # hours whose orders estimate a day's evidence (day_estimate)
Z_DAY = 0.             # dropped (the user, 2026-12-04, D3: "just drop Z and keep kappa_R"): a question is answered
                       # when its gap is at least m now, and the questions are the rivals within m. Until 2026-12-04
                       # 1.64: the gap had to stay at least m to the day's end with 95% confidence if the rest of the
                       # day were passive (`margin`), and a device's day had to reach the shortfall so (A1_1: expected
                       # 1.4 against 0.37 without a device, realised 0.21). 0.9% / 0.1% of the orders' value rested on
                       # it (diagnostics/false_leader_check.md section 9)
PLACE_MARGIN = node_probe2.PLACE_MARGIN   # the unmetered load's place is answered at m + ln 50 (`target`)
ORDER_TAN = float(np.tan(np.arccos(.95)))   # orders draw Q at the loads' power factor (the case's 0.95)
ORDER_GAP = .01        # the certified MIQP stops within 1% of its bound ...
ORDER_SECONDS = 20.    # ... or after 20 s (seed 81: no hour reached a proof in 20-120 s; diagnostics/order_*_bench)
KAPPA_MIN = .25        # feedback (step 3b): a question's realised share of the predicted evidence, taken no lower ...
CLIMB = 10             # step 1 moves to a better one-edit rival and asks again, at most this many times
SWITCH_MARGIN = M      # phase R (2026-12-16, the user: "Distinguish its roles in leader switching, question closure and
                       # certification"): m as the working tree's change threshold, apart from the questions: climb's
                       # step (polish moves and a better rival) and the rebuild of the questions once the leader beats
                       # their tree. m (4.6) in the method; day_replay's SWITCH_MARGIN=... with LEAD_MARGIN=... varies
                       # the leader-switching role. The question-closure role is probe_cert's M (its every other use:
                       # the rivals' window, the targets, the stakes; with PLACE_MARGIN = M + ln 50 for the load);
                       # day_replay's M=...,PLACE_MARGIN=... varies it. Certification (node_probe2.certify,
                       # node_study.M) is untouched by both
LEAD_MARGIN = M        # the hourly leader, which plans the orders and from which every gap is measured, changes only to
                       # a tree that scores better than it by this much, H(new) < H(leader) - LEAD_MARGIN, at the day's
                       # end too (the user, 2026-12-04, at the freeze: "the change of leader should be judged by m").
                       # With STEADY the leader is then always the working tree T, and a question that scores better
                       # than T by less than m stays open (its shortfall above m). 0: the best-scored tree every hour
                       # (until 2026-12-04; LEAD_MARGIN=0 in day_replay)
ROOT = 2.              # accuracy weights: a moved meter whose cabinet-scale path changes counts this much, any other 1
PASSIVE_HOURS = 168    # PI = "week": the passive hours of pi_R (a week)
NEW_LINE_KIDS = 5      # MIQP's best new line there (`new_lines`; 2026-12-01, the user: test it). Seed 81, M2p_1, 6 + 1: the
                       # 6-day tree had no cabinet line, the questions could only add laterals of 2-4 homes, and the day
                       # ordered in 5 hours; a missing cabinet line is a union of many children, which the node MIQP finds
SECONDS = node_probe2.SECONDS


# ------------------------------------------------------------------ questions
def cabinet_lines(tree):
    """The lines of the tree that hold two or more of its lines."""
    tree = canonical(tree)
    return [L for L in tree if sum(set(C) < set(L) for C in tree) >= 2]


def alternatives(model, tree, L, seconds=SECONDS, other=True):
    """{name: tree} one edit of line L away (the certificate of a cabinet line L compares with exactly these): one-meter
    moves across L, L's node without L, every union one child away from L at that node, and (other) the node MIQP's
    best other union there."""
    n, tree = model.n, canonical(tree)
    out = {("load" if i == n else f"meter {i}"): T for i, (_, _, T) in meter_moves(model, tree, n, cross=L).items()}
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
    other = node_label(model, tree, L, seconds)["other"] if other else None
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


def new_lines(model, tree, seconds=SECONDS):
    """{name: tree} with the node MIQP's best new line added at every node with NEW_LINE_KIDS or more children (the
    root or a line of the tree): a union of 2 to c-1 of its children, the line Algorithm 1's node refinement would add
    there, so a cabinet line the tree misses becomes a question an order can test."""
    tree, out = canonical(tree), {}
    for v, kids in children(canonical([*basis(model.leaves), *tree]), model.leaves).items():
        kids = list(kids)
        if len(kids) < NEW_LINE_KIDS:
            continue
        S = node_miqp(model, tree, kids, seconds, start=union_search(model, tree, kids))[0]
        if S is not None:
            out["new at "+("root" if len(v) >= model.leaves else f"L{tree.index(v)}")] = canonical([*tree, tuple(S)])
    return out


def load_places(model, tree):
    """{name: tree} with the unmetered load (leaf n) at another place: at the root, or directly under any line of the
    tree (node_probe2.meter_options for the load's leaf); {} without the load. The load is a special line here: its
    place is a question of its own, as in the earlier day (method/probe.py, the "place" target)."""
    if model.leaves == model.n:
        return {}
    tree = canonical(tree)
    return {f"load to {'root' if dest is None else 'L'+str(tree.index(dest))}": canonical(T)
            for dest, T in node_probe2.meter_options(tree, model.n, model.leaves)}


def leaf_flows(data, model):
    """The flows of the model's leaves (hours x leaves): the meters' P and Q and, when the model has the unmetered load
    as leaf n, its flow from the balance (model.balance), as the score sees it; the forecast and the predictions of
    eq. 13 need it (until 2026-12-02 the meters' alone, which did not fit a model with the load)."""
    if model.leaves == model.n:
        return data["P"], data["Q"]
    uP, uQ = balance(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"])
    return np.column_stack([data["P"], uP]), np.column_stack([data["Q"], uQ])


def questions(model, tree, seconds=SECONDS, within=M, up=None):
    """{name: tree} of the tree's one-edit rivals that score within `within` of it (the first name of a tree kept),
    with the tree itself as "T"; and {name: meter} for the one-meter questions. One edit: for every line L of the tree
    (named L0, L1, ... in canonical order), a meter moved across L, L removed, L one child bigger or smaller at its node
    (`alternatives`; at a cabinet line also the node MIQP's best other union, the certificate's own alternative); with
    ADDITIONS and the participants' room `up`, a lateral added (`additions`); with NEW_LINES, the node MIQP's best
    new line at each wide node (`new_lines`: a missing cabinet line); and with the unmetered load modelled, its place
    (`load_places`: the load moved to the root or under any line, the earlier day's "place" target)."""
    tree = canonical(tree)
    if not laminar(tree):                       # a crossing tree is no network: no questions are built on it
        raise ValueError("questions from a crossing tree")
    h0, trees, meters, seen = score(model, tree), {"T": tree}, {}, {tree}

    def take(T, more=0.):                       # a rival within reach, new, and a tree (every edit here keeps a tree
        return T not in seen and laminar(T) and score(model, T)-h0 < within+more    # laminar; a crossing one dropped)

    for name, T in load_places(model, tree).items():
        if take(T, PLACE_MARGIN-M):             # the load's place is decided at PLACE_MARGIN, not m (`target`)
            seen.add(T)
            trees[name] = T
    cabinets = set(cabinet_lines(tree))
    for c, L in enumerate(tree):
        if not 2 <= len(L) < model.leaves:
            continue
        for name, T in alternatives(model, tree, L, seconds, other=L in cabinets).items():
            T = canonical(T)
            if take(T):
                seen.add(T)
                trees[f"L{c} {name}"] = T
                if name.startswith("meter"):
                    meters[f"L{c} {name}"] = int(name.split()[1])
    if up is not None:
        for name, T in additions(model, tree, up).items():
            if take(T):
                seen.add(T)
                trees[name] = T
    for name, T in new_lines(model, tree, seconds).items():
        if take(T):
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


def target(k):
    """The gap at which question k is decided: m, and PLACE_MARGIN (m + ln 50) for the unmetered load's place ("load to
    ...", `load_places`), as Algorithm 1 decides the place (node_probe2.load_place; the user, 2026-12-04)."""
    return PLACE_MARGIN if k.startswith("load") else M


def margin(rate, hours_left, aim=M):
    """The gap a question needs now: `aim` (m, or `target`'s), plus max(0, Z_DAY sqrt(2E) - E) for the hours left
    (E = rate x hours left), at most Z_DAY^2 / 2. With Z_DAY = 0 (since 2026-12-04) the aim itself."""
    E = max(rate, 0.)*hours_left
    return aim+max(0., Z_DAY*math.sqrt(2*E)-E)


def passive_rate(model, trees, lead, keys, data, first_hour):
    """{question: the passive evidence expected per hour against it, e_R(0) = q_R(0) / 2, the mean over
    SAMPLE_HOURS}."""
    rate = dict.fromkeys(keys, 0.)
    for h in SAMPLE_HOURS:                              # no order: the order's Q per P plays no part
        fc = probe.forecast(data, *leaf_flows(data, model), first_hour+h)
        pl = probe.prediction(model, trees[lead], fc)
        for k in keys:
            d, _, W = probe.separation(pl, probe.prediction(model, trees[k], fc), model.sigma2)
            rate[k] += float(d@W@d)/2/len(SAMPLE_HOURS)
    return rate


# ------------------------------------------------------------------ the hour's order
def evidence(seps, u):
    """{question: e_R(u)}: the expected evidence of one hour against each rival, q_R(u) / 2 (eq. 13)."""
    return {k: float((d+G@u)@W@(d+G@u))/2 for k, (d, G, W) in seps.items()}


def settled_by_end(gap, rate, hours, aim=M):
    """pi_R with PI = "decided": the chance that the gap, now `gap`, is at least `aim` (m; `target`'s for the load's
    place) at the end of the probing day when the `hours` left are passive, P(gap + N(E, 2E) >= aim) with E = rate x
    hours (Lemma 4). With no passive evidence the gap stays: 1 if it is already there, else 0."""
    E = max(rate, 0.)*hours
    if E <= 0:
        return float(gap >= aim)
    return .5*(1+math.erf((gap+E-aim)/math.sqrt(4*E)))


def odds(H, lead, delta, rate=None, hours=24):
    """{open question: (p_R, pi_R)} at this hour: p_R = 1/(1 + e^(H_R - H_lead)) the chance the leader is wrong on R
    (from the scores on all data so far); pi_R (PI) from `rate`, R's passive evidence per hour as the day's kappa_R
    corrects it, and the `hours` left of the probing day: "decided" `settled_by_end`, "week" `passive_settles` (0
    without a rate)."""
    out = {}
    for k, d in delta.items():
        g = H[k]-H[lead]
        if rate is None or k not in rate:
            pi = 0.
        else:
            pi = settled_by_end(g, rate[k], hours, target(k))
        out[k] = 1./(1.+math.exp(min(50., g))), pi
    return out


def probing_settles(H, lead, delta, reach=None, hours=24):
    """{open question: phi_R} (PHI): the chance that R is decided for the leader at the end of the probing day when
    the best order for R alone is placed every hour left, `settled_by_end` with `reach`, R's order rate as kappa_R
    corrects it. 1 without a reach (PHI off, or PI = "week", whose pi_R is another event)."""
    if reach is None:
        return dict.fromkeys(delta, 1.)
    return {k: settled_by_end(H[k]-H[lead], reach[k], hours, target(k)) if k in reach else 1. for k in delta}


def question_weights(trees, lead, H, delta, n, rate=None, hours=24, reach=None):
    """Eq. 15's weight of each open question (WEIGHTS), recomputed every hour of the day (probe_day). "accuracy":
    w_R = (V_R / n) (m / delta_R), the importance V_R = s_R (phi_R - pi_R) with s_R = a_R 2 p_R: a_R the meters R
    would correct (A_R: 1, `corrected` or `moved`, ROOT for cabinet scale), p_R and pi_R as `odds`, phi_R as
    `probing_settles` (1 with PHI off: V_R = s_R (1 - pi_R)), delta_R the evidence R still needs to reach the
    identification bound. With kappa counting evidence up to delta_R, a settled question is worth m V_R / n whatever
    its delta_R. "stakes": the share of meters whose set of lines differs (`stakes`).
    With HALF_GAP ("accuracy" only; HG-W, the default since the second freeze, 2026-12-06): w_R = 2 / (1 + e^(g_R / 2)),
    g_R = H_R - H_lead, and nothing else."""
    out = {k: 2./(1.+math.exp(min(50., (H[k]-H[lead])/2))) for k in delta}
    return out


def order(model, pred, lead, delta, fc, up, down, cap, budget, weight=None, offers=None):
    """The hour's order (eq. 15 over the offer menu): the certified per-rival MIQP (probe_order_exact.order_miqp, each
    rival's kappa bounded through its own q), stopped within ORDER_GAP of its bound or after ORDER_SECONDS, started
    from the exact optimum over the 6 customers whose best single offer is worth most (shortlist_exact). offers: the
    participants' menus (households.world's menu; None: the room-based blocks within up and down). Returns (u in pu
    or None, info)."""
    t0 = time.perf_counter()
    case = SimpleNamespace(model=model, lead=pred[lead], rivals={k: pred[k] for k in delta}, forecast=fc, up=up,
                           down=down, max_total=cap, now={k: dict(high=M-d, kind="inside") for k, d in delta.items()},
                           margin=M, weight=weight or {}, offers=offers)     # the solver's delta is d at any M
    J0, u0, _ = shortlist_exact(case, budget)
    info = dict(short6=float(J0))
    J, u, _, bound, status = order_miqp(case, budget, seconds=ORDER_SECONDS, start=u0, gap=ORDER_GAP)
    if J0 >= J:
        J, u = J0, u0
    info.update(rule="miqp", J=float(J), bound=float(bound), status=status, seconds=time.perf_counter()-t0)
    return (u if J > 0 and np.any(u) else None), info


# ------------------------------------------------------------------ one day, one ladder
def kappa_of(realised, predicted, p0=0.):
    """kappa_R (step 3b): the share of eq. 13's predicted evidence that an open question has realised, from the sums
    of its hourly gap changes r_h (S) and predictions e_h (E) under the current leader, taken within [KAPPA_MIN, 1]
    (never above the model's own prediction).
    KAPPA = "usefulness" (2026-12-03, the user: "if probing is harmful the probability decreases till the leader
    changes; only if probing is useless may it be helped by kappa"): kappa measures how much evidence arrives, not
    which way. If the leader is right, r_h ~ N(kappa e_h, 2 e_h); if the rival is, r_h ~ N(-kappa e_h, 2 e_h), p0 the
    chance of that when the sums started (p_R then; 1/2 with KAPPA_HALF). Evidence that goes the rival's way is evidence: p_R and pi_R
    follow it through the gap, and kappa stays high. Only gaps that move less than predicted, either way, lower kappa.
    The posterior of kappa >= 0 with the prior N(1, 1) is proportional to
        exp(-(kappa - 1)^2 / 2 - kappa^2 E / 4) [(1 - p0) e^(kappa S / 2) + p0 e^(-kappa S / 2)];
    its mean (on a grid over [0, 2], where the prior is symmetric, so no data gives 1).
    KAPPA = "leader" (until 2026-12-03): the leader taken as right, (1 + S / 2) / (1 + E / 2), so a gap moving the
    rival's way read as useless probing and cut the rival's predicted evidence to KAPPA_MIN."""
    K = np.linspace(0., 2., 401)
    base = -(K-1)**2/2-K**2*max(predicted, 0.)/4
    log_post = base+K*realised/2
    if p0 > 0:
        log_post = np.logaddexp(math.log1p(-p0)+log_post, math.log(p0)+base-K*realised/2)
    w = np.exp(log_post-log_post.max())
    return min(1., max(KAPPA_MIN, float((w*K).sum()/w.sum())))


def shrink(lead, rival, kappa):
    """The rival as the hour's order sees it after the feedback: its score-side prediction moved toward the leader's
    by sqrt(kappa), so q_R(u) and e_R(u) are kappa times eq. 13's; its voltages (for the band) unchanged."""
    a = math.sqrt(kappa)
    return dict(rival, s=lead["s"]+a*(rival["s"]-lead["s"]), ds=lead["ds"]+a*(rival["ds"]-lead["ds"]))


def climb(model, tree, seconds=SECONDS, up=None):
    """Polish `tree` (with STEADY, moves of m or more) and take its one-edit rivals within m + Z_DAY^2 / 2 (m since
    Z_DAY = 0; the load's places within PLACE_MARGIN)
    (`questions`); while one of them scores better (by m with STEADY), start again from it (at most CLIMB times).
    Returns (the rivals with the climbed tree as "T", {question: meter}, {question: H})."""
    step = SWITCH_MARGIN                        # a change of the working tree needs this much
    passes, last_moved = 0, False
    for _ in range(CLIMB):
        passes += 1
        tree, _ = polish(model, tree, model.n, max(step, 1e-3))
        trees, meters = questions(model, tree, seconds, within=M+Z_DAY**2/2, up=up)
        H = {k: score(model, T) for k, T in trees.items()}
        best = min(H, key=H.get)
        if best == "T" or H["T"]-H[best] < step:
            last_moved = False
            break
        last_moved = True
        tree = trees[best]
    CLIMBS.append((passes, last_moved))              # phase S (log only): a climb that ends on CLIMB passes with a move
    return trees, meters, H                     # returns the rivals built before that last move


CLIMBS = []     # phase S (log only, 2026-12-17): (passes, the last pass moved) of each climb of the current day
# Phase S, the intraday Climb ablation (2026-12-17, the user: "D1: retain the initial Climb, but directly rebuild
# Questions after each Leader switch. D3: remove both the initial and post-switch Climb. Directly construct Questions
# from the current Leader, without additional Polish or iterative climbing"). True / True is VAL0's day (D0).
START_CLIMB = True      # the day's first questions come from the climbed start tree (False: from the start tree)
SWITCH_CLIMB = True     # after a leader switch, the questions come from the climbed leader (False: from the leader)


def built(model, tree, seconds=SECONDS, up=None):
    """The questions from `tree` itself (no polish, no climb): `questions` within m + Z_DAY^2 / 2, as climb's first
    pass builds them from its polished tree. Returns (the rivals with `tree` as "T", {question: meter}, {question: H})."""
    trees, meters = questions(model, tree, seconds, within=M+Z_DAY**2/2, up=up)
    return trees, meters, {k: score(model, T) for k, T in trees.items()}


def ask(model, tree, data, first_hour, hours_left, seconds=SECONDS, up=None, led=(), attached=(), status=None,
        climb_it=True):
    """Step 1 from `tree`: `climb`; the trees that led earlier in the day (`led`) stay rivals ("led j"; M1_0: a
    confirmed lateral, 37-39, stays a question until its removal is answered, or the end of the day's decided step
    drops it again); with ATTACH each attached line L (Algorithm 1's undecided lines) is the rival T + L ("undecided
    j"). Keep those not answered for the hours left. Returns (trees with the leader as "T", {question: meter},
    {question: its passive rate}). status: a list that receives each attached line's fate, in order: "asked" (a
    question), "held" (the climbed tree has it), "crossing" (T + L crosses), "duplicate" (T + L is another
    question's tree) or "out of reach" (T + L's gap is already at least the margin: answered without probing).
    climb_it False (phase S's D1 / D3): the questions from `tree` itself (`built`), no polish and no climb."""
    trees, meters, H = climb(model, tree, seconds, up) if climb_it else built(model, tree, seconds, up)
    for j, T in enumerate(led):
        T = canonical(T)
        if T not in trees.values() and laminar(T):
            trees[f"led {j}"] = T
            H[f"led {j}"] = score(model, T)
    fate = {}
    for j, L in enumerate(attached):
        T = node_probe2.on_leaves([*trees["T"], tuple(L)], model)     # on the day's leaves (an unmetered load or not)
        if T not in trees.values() and laminar(T):                    # T holds L already, or T + L would cross: none
            trees[f"undecided {j}"] = T
            H[f"undecided {j}"] = score(model, T)
        fate[j] = ("held" if T == trees["T"] else "crossing" if not laminar(T) else
                   "duplicate" if trees.get(f"undecided {j}") != T else None)
    rate = passive_rate(model, trees, "T", [k for k in trees if k != "T"], data, first_hour)
    trees = {k: T for k, T in trees.items() if k == "T" or H[k]-H["T"] < margin(rate[k], hours_left, target(k))}
    if status is not None:
        status.extend(fate[j] or ("asked" if f"undecided {j}" in trees else "out of reach") for j in sorted(fate))
    return trees, {k: i for k, i in meters.items() if k in trees}, rate


def probe_day(f, sim, data, tree, first_hour, seconds=SECONDS, attached=(), world=None):
    """One probing day from `tree` on `data`, with the questions `attached` to it (lines: ATTACH, `ask`). world: the
    participants (households.world: what they offer each hour and deliver; FLEX_MODEL.md, 2026-12-06; None: the
    case's own). Returns (data with the day, the hourly log, the day's targets, the leader's tree at the end of the
    day). With the unmetered load,
    the day keeps one decision on modelling it (the gate at its start, or a start tree that holds it), so every tree of
    the day has the same leaves. A crossing start
    tree is refused (ValueError): it is no network, so neither it nor any question built on it is probed (the user,
    2026-12-04; a replay from a start tree made before 79ba0b8 can cross, as M2p_0 s81's did in stage 0)."""
    if not laminar(tree):
        raise ValueError("crossing start tree: not a network, the day is abandoned")
    model, load = model_of(data)
    if not load and any(max(C) >= model.n for C in tree):      # the start tree holds the load: keep it modelled
        model, load = model_of(data, load=True)
    tree = node_probe2.on_leaves(tree, model)
    world = households.world(f, sim, first_hour) if world is None else world
    up, down = world.rating()
    attached = [tuple(int(i) for i in L) for L in attached]
    fates = []                                          # each attached line's fate at the day's start (log)
    trees, meters, rate = ask(model, tree, data, first_hour, 24, seconds, up=up, attached=attached, status=fates,
                              climb_it=START_CLIMB)
    H = {k: score(model, T) for k, T in trees.items()}
    rates, orates = {"T": rate}, {}     # {leader: {question: passive rate}}, {leader: {question: order rate}} (PHI)
    cap = order_cap(data, f)
    cap_hour, cap_day = node_probe2.CAPS[node_probe2.ARM]      # CNY (main_cases' --budget)
    devices, estimate = [], {}
    lead, log, spent, led, asks = "T", [], 0., [], 0
    acc, last = {}, {}                  # step 3b: {question: [sum r, sum e, p_R when the sums began]}, {question: (gap, e)}
    questions0, lines0 = len(trees)-1, len(cabinet_lines(trees["T"]))
    for h in range(24):
        model, _ = model_of(data, load=load)
        fit = hour_fit(model, trees[lead]) if log else None             # logged only (the model check's z)
        H = {k: score(model, T) for k, T in trees.items()}
        prev, best = lead, min(H, key=H.get)
        lead = best if H[best] < H[prev]-LEAD_MARGIN else prev          # a new leader only by LEAD_MARGIN (m)
        asked = lead != "T" and H["T"]-H[lead] >= SWITCH_MARGIN
        if asked:                                       # the leader beats the questions' tree (by m, STEADY): its own
            led.append(trees["T"])                      # one-edit rivals (step 1 from it), the trees the questions
            trees, _, rate = ask(model, trees[lead], data, first_hour, 24-h, seconds, up=up, led=led,  # were built
                                 attached=attached, climb_it=SWITCH_CLIMB)
            H = {k: score(model, T) for k, T in trees.items()}                          # from stay rivals; the
            lead, rates, orates, acc, asks = "T", {"T": rate}, {}, {}, asks+1           # evidence sums restart. The
            # rates come from the day's SAMPLE_HOURS (until 2026-12-03 a rebuild at hour h sampled the clock hours h + 3,
            # h + 9, ... while a new leader without one sampled 3, 9, ...)
        elif lead != prev:                              # a new leader within the same questions: the sums restart
            acc = {}
        else:                                           # last hour's realised gap change against its prediction
            for k, (g, e) in last.items():
                a = acc.setdefault(k, [0., 0., .5])
                a[0], a[1] = a[0]+H[k]-H[lead]-g, a[1]+e
        last = {}
        if lead not in rates:
            rates[lead] = passive_rate(model, trees, lead, [k for k in trees if k != lead], data, first_hour)
        kappa = {k: kappa_of(*acc[k]) if k in acc else 1. for k in trees if k != lead}
        need = {k: margin(kappa[k]*rates[lead][k], 24-h, target(k)) for k in trees if k != lead}
        delta = {k: need[k]-(H[k]-H[lead]) for k in need if H[k]-H[lead] < need[k]}
        entry = dict(hour=h, lead=lead, open={k: round(H[k]-H[lead], 2) for k in delta},
                     need={k: round(need[k], 2) for k in delta}, kappa={k: round(kappa[k], 2) for k in delta},
                     asked=asked, fit=fit, order=None, cost=0.)
        u, budget = None, min(cap_hour, cap_day-spent)
        offers = world.menu(h)                          # the participants' menus (None: room-based blocks)
        if delta and budget > 1e-6:
            fc = dict(probe.forecast(data, *leaf_flows(data, model), first_hour+h), tan=world.tan)
            pred = {k: probe.prediction(model, trees[k], fc) for k in [lead, *delta]}
            felt = {lead: pred[lead], **{k: shrink(pred[lead], pred[k], kappa[k]) for k in delta}}
            felt_rate = {k: kappa[k]*rates[lead][k] for k in delta}
            reach = None
            weight = question_weights(trees, lead, H, delta, model.n, felt_rate, 24-h, reach)
            u, info = order(model, felt, lead, delta, fc, up, down, cap, budget, weight, offers)
            if weight:                                  # this hour's terms: w_R and (p_R, pi_R, delta_R, phi_R)
                entry["weight"] = {k: round(w, 4) for k, w in weight.items()}
                phi = probing_settles(H, lead, delta, reach, 24-h)
                entry["terms"] = {k: [round(p, 3), round(pi, 3), round(delta[k], 2), round(phi[k], 3)]
                                  for k, (p, pi) in odds(H, lead, delta, felt_rate, 24-h).items()}
            seps = {k: probe.separation(pred[lead], pred[k], model.sigma2) for k in delta}     # eq. 13 as it is
            e = evidence(seps, np.zeros(model.n) if u is None else u)
            last = {k: (H[k]-H[lead], e[k]) for k in delta}
            entry.update(solver={k: round(v, 3) if isinstance(v, float) else v for k, v in info.items()},
                         passive={k: round(x, 3) for k, x in evidence(seps, np.zeros(model.n)).items()})
            if u is not None:
                entry.update(order={int(i): float(u[i]) for i in np.flatnonzero(u)}, cost=world.committed(u, offers),
                             expect={k: round(e[k], 3) for k in delta})
        dp, dq, delivery = world.deliver(h, u)          # what the participants deliver on the actual load (and the
        if delivery:                                    # rebound of earlier orders); the meters measure it
            entry["delivery"] = delivery
            entry["fuse_cut"] = delivery.get("fuse_cut", 0.)
        spent += entry["cost"]                          # the day budgets with the committed cost
        log.append(entry)
        data = join(data, sim.hours(first_hour+h, 1, dp, dq))
    model, _ = model_of(data, load=load)
    H = {k: score(model, T) for k, T in trees.items()}
    top = min(H, key=H.get)
    lead = top if H[top] < H[lead]-LEAD_MARGIN else lead                # the day's leader changes by LEAD_MARGIN too
    targets = dict(questions=questions0, lines=lines0, devices=[int(i) for i in devices],
                   attached=[list(L) for L in attached], attached_status=fates,
                   estimate={k: round(e, 2) for k, e in estimate.items()}, asks=asks, led=len(led),
                   lead=lead, lead_tree=[list(C) for C in trees[lead]],
                   end={k: round(H[k]-H[lead], 2) for k in H if k != lead and H[k]-H[lead] < 2*M})
    return data, log, targets, trees[lead]


def run_switches():
    """What this worker runs, recorded in every rung: the day's switches and Algorithm 1's settings inside probing.
    Until 2026-12-02 the rows did not record them, and main_cases' probing ran arm D and no stakes whatever the run
    meant. `code`: the commit and whether the checkout differs from it (since 2026-12-04, F3)."""
    from topo.runs.node_study import code_version
    st = node_probe2.ST
    return dict(code=code_version(), steady=True, lead_margin=LEAD_MARGIN, new_lines=True, end_climb=True, stakes=True, weights='accuracy', a_r='one', root=ROOT,
                pi='decided', kappa='usefulness', kappa_half=True, phi=True, half_gap=True, passive_hours=PASSIVE_HOURS,
                devices=0, rb_max=probe.RB_MAX, p_s=2, attach=True,
                world=dict(kind='menus', share=households.SHARE, battery_share=households.BATTERY_SHARE,
                           battery=[households.BAT_KW, households.BAT_KWH, households.BAT_START],
                           export_auth=households.EXPORT_AUTH, load=[households.LOAD_KW, households.LOAD_KWH],
                           defer=households.DEFER, rebound=households.REBOUND, sizes=households.SIZES,
                           prices=[node_probe.PS.price_up, node_probe.PS.price_down]),
                order_seconds=ORDER_SECONDS, order_gap=ORDER_GAP,
                refit=dict(labels=st.labels, first_votes=st.first_votes, first_seconds=st.first_seconds,
                           rounds=st.rounds, until_stable=st.until_stable, select_loop=st.select_loop,
                           loop_prune=st.loop_prune, node_seconds=st.node_seconds, node_swap=st.node_swap,
                           select=st.select, root_swap=st.root_swap, end_prune=st.end_prune,
                           prev_root_swap=st.prev_root_swap, prev_prune=st.prev_prune,     # phase O: its end steps
                           prev_margin=st.prev_margin))                     # phase P: the day end's margin (VAL0: 0)


def split_rung(f, k, seconds=SECONDS, days=None):
    """(8 - k) + k: Algorithm 1 on the first 8 - k days, then k probing days (or the first `days` of them: 6 + 1 is
    k = 2, days = 1, against 7 passive days), each ended by Algorithm 1."""
    s0 = time.perf_counter()
    sim = Simulator(f)
    start = f.hours-24*k
    data = sim.hours(0, start)
    undecided = []                              # Algorithm 1's open questions, attached to the next day (ATTACH)
    tree, model, moves, _ = node_probe2.refit(data, seconds, undecided=undecided)
    split = dict(start=dict(**outcome(model, tree, f, seconds), moves=moves, undecided=rises(undecided),
                            end_trace=dict(node_probe2.LAST_REFIT)), days=[],      # phase O: its end steps (log)
                 switches=run_switches(), hours=f.hours,     # the case's hours (rows before 2026-12-06: not kept)
                 pf=list(getattr(f, "pf", ())))              # its power factors (main_cases.pf_of; () = 0.95)
    for d in range(k if days is None else min(days, k)):
        attached, undecided = [C for C, _ in undecided], []
        data, tree, day = probing_day(f, sim, data, tree, start+24*d, d+1, seconds, attached, undecided)
        split["days"].append(day)
    split["seconds"] = time.perf_counter()-s0
    return split


def rises(undecided):
    """[(line, rise), ...] (node_probe2.refit's `undecided`) as row entries."""
    return [dict(line=[int(i) for i in C], rise=round(float(r), 2)) for C, r in undecided]


def day_end(f, data, lead, seconds=SECONDS, undecided=None):
    """Step 4: with END_CLIMB the leader climbs on all data (`climb`), then Algorithm 1 on all data replaces it only
    when it scores better by m (node_probe2.refit; `undecided` receives the lines its decided step dropped). Returns
    (tree, model, moves, kept, the climbed leader or None)."""
    climbed = None
    model, load = model_of(data)
    if not load and any(max(C) >= model.n for C in lead):
        model, load = model_of(data, load=True)
    lead = node_probe2.on_leaves(lead, model)
    climbed = climb(model, lead, seconds, node_probe.participants(f)[0])[0]["T"]
    lead = climbed
    tree, model, moves, kept = node_probe2.refit(data, seconds, prev=lead, undecided=undecided)
    return tree, model, moves, kept, None if climbed is None else [list(C) for C in climbed]


def probing_day(f, sim, data, tree, first_hour, d=1, seconds=SECONDS, attached=(), undecided=None, world=None):
    """Day d of a split: probe_day from `tree` with the questions `attached` (lines, ATTACH) and the participants
    `world` (None: households.world), then the end of the day's Algorithm 1 (kept only by m), whose undecided lines
    go into `undecided` (a list; the next day's attached questions) and the row. Returns (data with the day, the
    day's tree, the day's row)."""
    CLIMBS.clear()                              # phase S (log only): the day's climbs
    data, log, targets, lead = probe_day(f, sim, data, tree, first_hour, seconds, attached, world)
    undecided = [] if undecided is None else undecided
    from topo.method import solvelog
    solvelog.LOG.clear()                        # phase O (logging only): the day end's solves, apart from the hours'
    tree, model, moves, kept, targets["climbed"] = day_end(f, data, lead, seconds, undecided)
    targets["climbs"] = dict(n=len(CLIMBS), max_passes=max((p for p, _ in CLIMBS), default=0),
                             limit_hit=sum(1 for p, mv in CLIMBS if p >= CLIMB and mv), passes=[p for p, _ in CLIMBS])
    end_trace = dict(node_probe2.LAST_REFIT, solve_log=list(solvelog.LOG))   # the new tree's and the leader's steps
    orders = [e for e in log if e["order"] is not None]
    return data, tree, dict(day=d, **outcome(model, tree, f, seconds), targets=targets, moves=moves, kept=kept,
                            end_trace=end_trace,
                            undecided=rises(undecided),
                            cost=sum(e["cost"] for e in log)+DEVICE_CNY*len(targets["devices"]),
                            settled=sum(e.get("delivery", {}).get("settled", e["cost"]) for e in log),
                            hours=len(orders), homes=sum(len(e["order"]) for e in orders),
                            kwh=sum(abs(a) for e in orders for a in e["order"].values())*BASE_KW,
                            kwh_delivered=sum(e.get("delivery", {}).get("kwh_delivered", sum(
                                abs(a) for a in (e["order"] or {}).values())*BASE_KW) for e in log),
                            fuse_cut=sum(e.get("fuse_cut", 0.) for e in log),
                            rivals=[len(e["open"]) for e in log],
                            hourly=[dict(e, cost=round(e["cost"], 1),     # kW to 1e-6 (to 0.01 until 2026-12-06)
                                         order={i: round(a*BASE_KW, 6) for i, a in (e["order"] or {}).items()})
                                    for e in log])
