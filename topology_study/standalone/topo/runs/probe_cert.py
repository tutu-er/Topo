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
  0. Stop (answered): a question counts as answered at hour h when its gap reaches its target (`target`: m, and for
     the unmetered load's place PLACE_MARGIN, m + ln 50), checked every hour. (Until 2026-12-04 it also had to stay at
     least m to the end of the day with 95% confidence if the rest of the day was passive, from the question's passive
     rate; the user dropped that, Z_DAY = 0, as 1% of the orders' value rested on it, and the passive rate, its margin
     and Z_DAY were removed at OF, 2026-12-19: probe_cert at 71769df or earlier has them.)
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
  2. (Temporary plug-in devices, a first-freeze sensitivity off by default, were removed at the offer formation and
     cleanup, OF, 2026-12-19; probe_cert at 71769df or earlier has them.)
  3. Every hour (closed loop on all data so far):
     a. refit T and every rival (bounded least squares, sigma^2 re-estimated); the leader changes only to a tree that
        scores better than it by LEAD_MARGIN (a new leader: step 1 from it); the open questions are the rivals not
        answered against it (step 0), with shortfalls delta_R = target_R - gap_R (m, or PLACE_MARGIN for the load's
        place);
     b. calibration (2026-11-30, the user: "reflect the model error each time"): kappa_R, the realised effectiveness
        of the predicted probing evidence. Under one leader, each open question's gap change in an hour, r_h, is set
        against that hour's eq. 13 prediction e_h (the order placed, or none); when the model holds r_h ~ N(e_h,
        2 e_h) if the leader is right, N(-e_h, 2 e_h) if the rival is. kappa_R (`kappa_of`, the "usefulness" rule) is
        the posterior mean of the share of the predicted evidence that arrives, either way, with the prior N(1, 1),
        within [KAPPA_MIN, 1], the rival's chance when the sums start taken as 1/2. What it absorbs is everything
        between the prediction and the meters: the linear model's approximation, the hourly refit of the parameters,
        the forecast of the hour's flows and what the participants physically deliver. The order then counts
        kappa_R e_R (`shrink`): kappa_R acts only through the order's view of each rival's separation, never through
        the targets or the questions. Which way the evidence goes is followed by p_R through the gap, not by kappa. A
        new leader starts the sums again;
     c. order (eq. 15): the participants' offers (households.world, probe_order_exact.menu; at most one a
        participant) maximising
        J = psi sum_R w_R [kappa(delta_R, q_R(u)) - kappa(delta_R, q_R(0))] - cost(u), kappa(delta, q) = E min(delta,
        Z), Z ~ N(q/2, q), the expected evidence of the hour against R counted up to its shortfall (eq. 13; q_R times
        kappa_R of step b), w_R = 2 p_R with p_R = 1 / (1 + e^(g_R / 2)), g_R = H_R - H_lead, the leader's chance of
        being wrong on R with half the gap (HG-W, the half-gap weights, the rule since the second freeze, 2026-12-06,
        and the only one since OF; `question_weights`, recomputed every hour); within the CNY budget, the homes
        limit, the power cap (`order_cap`: AGG_SHARE of the customers' summed mean demand, the consumption before PV
        and batteries in the DER cases), the transformer and every tree's voltage band (`order`): the
        certified per-rival MIQP, until 1% of its bound or 20 s, started from the exact optimum over the 6 customers
        whose best single offer is worth most. With no positive J, no order. (Until OF, 2026-12-19, the last
        hour's fit z under the leader was logged, "fit", node_probe2.hour_fit: log only, read by nothing.)
        (order_oa implements the exact mixed-integer convex reformulation of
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
from topo.runs.node_probe2 import meter_moves
from topo.runs.node_study import BASE_KW, M, join, model_of, node_label, score, union_search
from topo.runs.probe_order_exact import menu as offer_menu, order_miqp, shortlist_exact

CAP_VERSION = 2        # order_cap's revision, recorded in every rung (run_switches "cap"): 1 (until 2026-12-19) the M
                       # set's cap from the demand over the case's hours, a probing day's own realised demand included;
                       # 2 (CAP, the 2026-12-19 audit) from the passive days' demand only (the hours of the day's data)
AGG_SHARE = .25        # an hour's orders move at most this share of the feeder's mean absolute net power (order_cap;
                       # seed-81 iteration 2:
                       # orders of 40-200% made the linear model misfit)
# A question is answered when its gap reaches its target (`target`), and the questions are the rivals within m (the
# user, 2026-12-04, D3: "just drop Z and keep kappa_R"). Until 2026-12-04 (Z_DAY 1.64) the gap had to stay at least m
# to the day's end with 95% confidence if the rest of the day were passive, from each question's passive rate over
# SAMPLE_HOURS (`margin`, `passive_rate`); 0.9% / 0.1% of the orders' value rested on it
# (diagnostics/false_leader_check.md section 9). With Z_DAY = 0 the margin was the target whatever the rate, so the
# rate, the margin, Z_DAY and SAMPLE_HOURS were removed at OF (2026-12-19): probe_cert at 71769df or earlier has them
PLACE_MARGIN = node_probe2.PLACE_MARGIN   # the unmetered load's place is answered at m + ln 50 (`target`)
ORDER_GAP = .01        # the certified MIQP stops within 1% of its bound ...
ORDER_SECONDS = 20.    # ... or after 20 s (seed 81: no hour reached a proof in 20-120 s; diagnostics/order_*_bench)
KAPPA_MIN = .25        # feedback (step 3b): a question's realised share of the predicted evidence, taken no lower ...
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
    power, 130-211 kW, but a smaller cap, 5-11 kW against 8.5-13.6), so an M case now gets its A twin's cap. Over the
    hours of `data` only (CAP_VERSION 2, the 2026-12-19 audit): until then the M demand ran over the case's hours
    (f.hours), so at x + 1 the probing day's own realised demand entered its cap (rows without run_switches "cap")."""
    if f is not None and getattr(f, "der", ""):         # over the hours of `data` only (2026-12-19 audit: it was f.hours,
        H = len(data["P"])                              # the probing day's own realised demand included at x + 1)
        return AGG_SHARE*float(f.demand(0)[0][:4*H].sum(axis=1).mean())
    return AGG_SHARE*float(np.abs(data["P"]).mean(axis=0).sum())


def target(k):
    """The gap at which question k is decided: m, and PLACE_MARGIN (m + ln 50) for the unmetered load's place ("load to
    ...", `load_places`), as Algorithm 1 decides the place (node_probe2.load_place; the user, 2026-12-04)."""
    return PLACE_MARGIN if k.startswith("load") else M


def open_questions(H, lead, need):
    """Step 0's closure: {question: its shortfall, need - gap} for each question whose gap to the leader, H_k - H_lead,
    is below its need (its target, m or PLACE_MARGIN); a gap at the need answers it."""
    return {k: need[k]-(H[k]-H[lead]) for k in need if H[k]-H[lead] < need[k]}


# ------------------------------------------------------------------ the hour's order
def evidence(seps, u):
    """{question: e_R(u)}: the expected evidence of one hour against each rival, q_R(u) / 2 (eq. 13)."""
    return {k: float((d+G@u)@W@(d+G@u))/2 for k, (d, G, W) in seps.items()}


def p_wrong(H, lead, delta):
    """{open question: p_R}, HG-W's chance that the leader is wrong on R at this hour: p_R = 1 / (1 + e^(g_R / 2)),
    g_R = H_R - H_lead from the scores on all data so far (the half gap: STAKES' comment). Logged every hour next to
    the weights ("p_R")."""
    return {k: 1./(1.+math.exp(min(50., (H[k]-H[lead])/2))) for k in delta}


def question_weights(H, lead, delta):
    """Eq. 15's weight of each open question (HG-W, the half-gap weights; the only rule since OF), recomputed every
    hour of the day (probe_day): w_R = 2 p_R (`p_wrong`), and nothing else (no a_R, phi_R - pi_R, 1/n or m / delta_R).
    At a tie 1; a rival scored above the leader (g_R < 0) weighs more than 1."""
    return {k: 2.*p for k, p in p_wrong(H, lead, delta).items()}


def order(model, pred, lead, delta, fc, up, down, cap, budget, weight=None, offers=None):
    """The hour's order (eq. 15 over the offer menu): the certified per-rival MIQP (probe_order_exact.order_miqp, each
    rival's kappa bounded through its own q), stopped within ORDER_GAP of its bound or after ORDER_SECONDS, started
    from the exact optimum over the 6 customers whose best single offer is worth most (shortlist_exact). offers: the
    participants' menus (households.world's menu; None: the room-based blocks within up and down, the legacy
    worlds). The operator's menu (probe_order_exact.menu at this hour's budget) is built once and read by both
    solvers. Returns (u in pu or None, info). info's counts, each without a zero option: "offered", every offer in
    the participants' menus (sum over participants of their offers; the menus hold no zero option; None for the
    room-based blocks of the legacy worlds); "kept", the offers the operator keeps, sum over participants of (their
    group's size - 1), the operator's zero option (no order) left out."""
    t0 = time.perf_counter()
    case = SimpleNamespace(model=model, lead=pred[lead], rivals={k: pred[k] for k in delta}, forecast=fc, up=up,
                           down=down, max_total=cap, now={k: dict(high=M-d, kind="inside") for k, d in delta.items()},
                           margin=M, weight=weight or {}, offers=offers)     # the solver's delta is d at any M
    groups = offer_menu(case, budget)                   # the operator's filter, once: {meter: [(0, 0), offers...]}
    kept = sum(len(g)-1 for g in groups.values())
    J0, u0, _ = shortlist_exact(case, budget, groups=groups)
    info = dict(short6=float(J0), offered=None if offers is None else sum(len(o) for o in offers.values()), kept=kept)
    J, u, _, bound, status = order_miqp(case, budget, seconds=ORDER_SECONDS, start=u0, gap=ORDER_GAP, groups=groups)
    if J0 >= J:
        J, u = J0, u0
    info.update(rule="miqp", J=float(J), bound=float(bound), status=status, seconds=time.perf_counter()-t0)
    return (u if J > 0 and np.any(u) else None), info


# ------------------------------------------------------------------ one day, one ladder
def kappa_of(realised, predicted, p0=0.):
    """kappa_R (step 3b), the realised effectiveness of the predicted probing evidence: the share of eq. 13's predicted
    evidence that an open question has realised, from the sums of its hourly gap changes r_h (S) and predictions e_h
    (E) under the current leader, taken within [KAPPA_MIN, 1] (never above the model's own prediction). It absorbs
    whatever stands between the prediction and the meters: the linear model's approximation, the hourly refit of the
    parameters, the forecast of the hour's flows and the participants' physical delivery. It acts only through the
    order's view of each rival's separation (`shrink`).
    The "usefulness" rule (2026-12-03, the user: "if probing is harmful the probability decreases till the leader
    changes; only if probing is useless may it be helped by kappa"): kappa measures how much evidence arrives, not
    which way. If the leader is right, r_h ~ N(kappa e_h, 2 e_h); if the rival is, r_h ~ N(-kappa e_h, 2 e_h), p0 the
    chance of that when the sums started (the day passes 1/2: the default since 2026-12-04, KAPPA_HALF until OF; with
    p0 = p_R a gap moving the rival's way as predicted was read half as failed orders, so kappa fell just before the
    leader changed: gap 2 -> 0 at 0.4 an hour gave 0.73, with 1/2 0.92). Evidence that goes the rival's way is
    evidence: p_R follows it through the gap, and kappa stays high. Only gaps that move less than predicted, either
    way, lower kappa.
    The posterior of kappa >= 0 with the prior N(1, 1) is proportional to
        exp(-(kappa - 1)^2 / 2 - kappa^2 E / 4) [(1 - p0) e^(kappa S / 2) + p0 e^(-kappa S / 2)];
    its mean (on a grid over [0, 2], where the prior is symmetric, so no data gives 1).
    (The rule until 2026-12-03, "leader", and its switch KAPPA were removed at OF, 2026-12-19: probe_cert at 71769df
    or earlier has them.)"""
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


def built(model, tree, seconds=SECONDS, up=None):
    """The questions from `tree` itself (no polish, no climb): `questions` within m, as climb's first pass builds them
    from its polished tree. Returns (the rivals with `tree` as "T", {question: meter}, {question: H})."""
    trees, meters = questions(model, tree, seconds, within=M, up=up)
    return trees, meters, {k: score(model, T) for k, T in trees.items()}


def ask(model, tree, seconds=SECONDS, up=None, led=(), attached=(), status=None, climb_it=True):
    """Step 1 from `tree`: `climb`; the trees that led earlier in the day (`led`) stay rivals ("led j"; M1_0: a
    confirmed lateral, 37-39, stays a question until its removal is answered, or the end of the day's decided step
    drops it again); with ATTACH each attached line L (Algorithm 1's undecided lines) is the rival T + L ("undecided
    j"). Keep those not answered: a gap below the question's target (`target`, step 0). Returns {question: tree},
    with the leader as "T" (until OF, 2026-12-19, also {question: meter} and the passive rates, which nothing read).
    status: a list that receives each attached line's fate, in order: "asked" (a question), "held" (the climbed tree
    has it), "crossing" (T + L crosses), "duplicate" (T + L is another question's tree) or "out of reach" (T + L's gap
    already reaches its target: answered without probing).
    climb_it False (phase S's D1 / D3): the questions from `tree` itself (`built`), no polish and no climb."""
    trees, _, H = built(model, tree, seconds, up)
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
    trees = {k: T for k, T in trees.items() if k == "T" or H[k]-H["T"] < target(k)}
    if status is not None:
        status.extend(fate[j] or ("asked" if f"undecided {j}" in trees else "out of reach") for j in sorted(fate))
    return trees


def probe_day(f, sim, data, tree, first_hour, seconds=SECONDS, attached=(), world=None):
    """One probing day from `tree` on `data`, with the questions `attached` to it (lines: ATTACH, `ask`). world: the
    participants (households.world: what they offer each hour and deliver; FLEX_MODEL.md, 2026-12-06; None: the
    case's own). Every hour the participants form their menus (world.menu: the A set's homes and, since OF,
    2026-12-19, the M set's microgrids alike; None in the legacy worlds, the room-based order), and the orders (`order`,
    the baselines) choose among the offers the operator keeps; the questions keep rating() (each meter's largest
    possible offer). Returns (data with the day, the hourly log, the day's targets, the leader's tree at the
    end of the day). RANDOM (None in the method): the baselines' orders in place of eq. 15's (phase Q's random order;
    P0's RAND-H, RAND-F and EXC with their targets and carry, logged per hour in "baseline" and for the day in
    targets["baseline"]); FREEZE_QUESTIONS (False in the method): FQ, no rebuild of the questions. With the unmetered
    load, the day keeps one decision on modelling it (the gate at its start, or a start tree that holds it), so every
    tree of the day has the same leaves. A crossing start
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
    trees = ask(model, tree, seconds, up=up, attached=attached, status=fates, climb_it=False)
    cap = order_cap(data, f)
    cap_hour, cap_day = node_probe2.CAPS[node_probe2.ARM]      # CNY (main_cases' --budget)
    lead, log, spent, led, asks = "T", [], 0., [], 0
    acc, last = {}, {}                  # step 3b: {question: [sum r, sum e, p_R when the sums began]}, {question: (gap, e)}
    questions0, lines0 = len(trees)-1, len(cabinet_lines(trees["T"]))
    for h in range(24):
        model, _ = model_of(data, load=load)
        H = {k: score(model, T) for k, T in trees.items()}
        prev, best = lead, min(H, key=H.get)
        lead = best if H[best] < H[prev]-LEAD_MARGIN else prev          # a new leader only by LEAD_MARGIN (m)
        asked = lead != "T" and H["T"]-H[lead] >= SWITCH_MARGIN
        if asked:                                       # the leader beats the questions' tree (by m, STEADY): its own
            led.append(trees["T"])                      # one-edit rivals (step 1 from it), the trees the questions
            trees = ask(model, trees[lead], seconds, up=up, led=led, attached=attached,     # were built from stay
                        climb_it=False)                                                 # rivals
            H = {k: score(model, T) for k, T in trees.items()}
            lead, acc, asks = "T", {}, asks+1           # the evidence sums restart
        elif lead != prev:                              # a new leader within the same questions: the sums restart
            acc = {}
        else:                                           # last hour's realised gap change against its prediction
            for k, (g, e) in last.items():              # (the rival's chance when the sums start: 1/2, kappa_of)
                a = acc.setdefault(k, [0., 0., .5])
                a[0], a[1] = a[0]+H[k]-H[lead]-g, a[1]+e
        last = {}
        kappa = {k: kappa_of(*acc[k]) if k in acc else 1. for k in trees if k != lead}    # the order's view (`shrink`)
        need = {k: target(k) for k in trees if k != lead}                   # step 0: answered at its target
        delta = open_questions(H, lead, need)
        entry = dict(hour=h, lead=lead, open={k: round(H[k]-H[lead], 2) for k in delta},
                     need={k: round(need[k], 2) for k in delta}, kappa={k: round(kappa[k], 2) for k in delta},
                     asked=asked, order=None, cost=0.)
        u, budget = None, min(cap_hour, cap_day-spent)
        offers = world.menu(h)                          # the participants' menus (None: room-based blocks, legacy)
        if delta and budget > 1e-6:
            fc = dict(probe.forecast(data, *leaf_flows(data, model), first_hour+h), tan=world.tan)
            pred = {k: probe.prediction(model, trees[k], fc) for k in [lead, *delta]}
            felt = {lead: pred[lead], **{k: shrink(pred[lead], pred[k], kappa[k]) for k in delta}}
            weight = question_weights(H, lead, delta)                         # HG-W (STAKES=0, UW: every rival 1)
            u, info = order(model, felt, lead, delta, fc, up, down, cap, budget, weight, offers)
            if weight:                                  # this hour's w_R and p_R = w_R / 2 (HG-W's w_R = 2 p_R: halving
                entry["weight"] = {k: round(w, 4) for k, w in weight.items()}          # is exact, no recomputation)
                entry["p_R"] = {k: round(w/2, 4) for k, w in weight.items()}
            seps ={k: probe.separation(pred[lead], pred[k], model.sigma2) for k in delta}     # eq. 13 as it is
            e = evidence(seps, np.zeros(model.n) if u is None else u)
            last = {k: (H[k]-H[lead], e[k]) for k in delta}
            entry.update(solver={k: round(v, 3) if isinstance(v, float) else v for k, v in info.items()},
                         passive={k: round(x, 3) for k, x in (e if u is None else evidence(seps, np.zeros(model.n))
                                                              ).items()})                                  # a record
            if u is not None:                           # (this hour's passive evidence, e_R(0): E4b's aim checks)
                entry.update(order={int(i): float(u[i]) for i in np.flatnonzero(u)}, cost=world.committed(u, offers),
                             expect={k: round(e[k], 3) for k in delta})
        dp, dq, delivery = world.deliver(h, u)          # what the participants deliver on the actual load (and the
        if delivery:                                    # rebound of earlier orders); the meters measure it
            entry["delivery"] = delivery
            entry["fuse_cut"] = delivery.get("fuse_cut", 0.)
        spent += entry["cost"]                          # the day budgets with the committed cost; settled (the
        log.append(entry)                               # delivery log's) is the reported expenditure and P0's plans',
        data = join(data, sim.hours(first_hour+h, 1, dp, dq))     # carry's and r_S's basis; both full precision
    model, _ = model_of(data, load=load)
    H = {k: score(model, T) for k, T in trees.items()}
    top = min(H, key=H.get)
    lead = top if H[top] < H[lead]-LEAD_MARGIN else lead                # the day's leader changes by LEAD_MARGIN too
    targets = dict(questions=questions0, lines=lines0,
                   attached=[list(L) for L in attached], attached_status=fates, asks=asks, led=len(led),
                   lead=lead, lead_tree=[list(C) for C in trees[lead]],
                   end={k: round(H[k]-H[lead], 2) for k in H if k != lead and H[k]-H[lead] < 2*M})
    return data, log, targets, trees[lead]


def run_switches():
    """What this worker runs, recorded in every rung: the day's switches and Algorithm 1's settings inside probing.
    Until 2026-12-02 the rows did not record them, and main_cases' probing ran arm D and no stakes whatever the run
    meant. `code`: the commit and whether the checkout differs from it (since 2026-12-04, F3). Since OF (2026-12-19)
    `weights` is the record "HG-W" (the one rule; rows before it hold half_gap True with weights "accuracy", and the
    removed switches a_r, root, pi, kappa_half, phi, passive_hours and devices), and `kappa` the record "usefulness"
    (kappa_of's one rule; its switch KAPPA was removed at OF, rows before it hold the switch's value, "usefulness"
    since 2026-12-03)."""
    from topo.runs.node_study import code_version
    st = node_probe2.ST
    return dict(code=code_version(), steady=True, lead_margin=LEAD_MARGIN, new_lines=True, end_climb=True,
                stakes=True, weights="HG-W", kappa="usefulness", rb_max=probe.RB_MAX, p_s=2,
                attach=True, cap=dict(version=CAP_VERSION, share=AGG_SHARE),
                world=dict(kind='battery', share=households.SHARE, battery_share=households.BATTERY_SHARE,
                           battery=[households.BAT_KW, households.BAT_KWH, households.BAT_START],
                           export_auth=households.EXPORT_AUTH, load=[households.LOAD_KW, households.LOAD_KWH],
                           defer=households.DEFER, rebound=households.REBOUND, sizes=households.SIZES,
                           prices=[node_probe.PS.price_up, node_probe.PS.price_down],
                           **{"battery_world": households.battery_world()}),
                order_seconds=ORDER_SECONDS, order_gap=ORDER_GAP,
                **{},                                                           # FQ (P0, D8): only when on
                refit=dict(labels=st.labels, first_votes=st.first_votes, first_seconds=st.first_seconds,
                           rounds=st.rounds, until_stable=st.until_stable, select_loop=st.select_loop,
                           loop_prune=st.loop_prune, node_seconds=st.node_seconds, node_swap=st.node_swap,
                           select=st.select, root_swap=st.root_swap, end_prune=st.end_prune,
                           prev_root_swap=st.prev_root_swap, prev_prune=st.prev_prune,     # phase O: its end steps
                           prev_margin=st.prev_margin))                     # phase P: the day end's margin (VAL0: 0)


def battery_days(f, days, kind=None):
    """Refuses more than one probing day of an M case in the "battery" world (kind; None: households.WORLD): its
    participants (households.Microgrids) start each day from the passive history's charge, so a second day in a row
    would silently drop the first day's executed charge and its rebound (the review of 4538c48, F1). Multi-day M
    probing in that world needs its own registration first, then each day's Microgrids state carried into the next
    day's world (split_rung) and the worlds chained the same way in rebuild_day's callers. Called before any work by
    split_rung, one, main_cases.full and the diagnostics that rebuild a rung's days."""
    kind = 'battery' if kind is None else kind
    if days > 1 and kind == "battery" and getattr(f, "der", "") and not households.flat_only(f):
        raise NotImplementedError(f"{f.name}: {days} probing days of an M case in the battery world; it runs one day "
                                  "per passive history (the second day would start from the passive charge)")


def rises(undecided):
    """[(line, rise), ...] (node_probe2.refit's `undecided`) as row entries."""
    return [dict(line=[int(i) for i in C], rise=round(float(r), 2)) for C, r in undecided]
