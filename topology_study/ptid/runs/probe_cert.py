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
import zlib

import gurobipy as gp
import numpy as np

from ptid.method import probe
from ptid.method import model as model_module
from ptid.method.model import balance, env
from ptid.method.sets import basis, canonical, children, laminar
from ptid.method.search import node_miqp
from ptid.runs import households, node_probe, node_probe2
from ptid.runs.node_probe2 import meter_moves, outcome, polish
from ptid.runs.node_study import BASE_KW, M, Simulator, join, model_of, node_label, score, union_search
from ptid.runs.probe_order_exact import kappa_slope, menu as offer_menu, order_miqp, shortlist_exact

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
ORDER_TAN = float(np.tan(np.arccos(.95)))   # orders draw Q at the loads' power factor (the case's 0.95)
ORDER_GAP = .01        # the certified MIQP stops within 1% of its bound ...
ORDER_SECONDS = 20.    # ... or after 20 s (seed 81: no hour reached a proof in 20-120 s; diagnostics/order_*_bench)
KAPPA_MIN = .25        # feedback (step 3b): a question's realised share of the predicted evidence, taken no lower ...
ADDITIONS = True       # the one-edit rivals include "add a lateral" (`additions`; off only for the ablation of
                       # diagnostics/lateral_question_check.py). Seed 81, M1_0, 7 + 1: the day asked "add 37 38 39",
                       # confirmed it and ended with 52 of 52 meters right (49 without, and at 8 + 0)
CLIMB = 10             # step 1 moves to a better one-edit rival and asks again, at most this many times
STEADY = True          # the combined day (2026-12-01, the user: combine the old and the simplified day): the day's
                       # working tree changes only on decided evidence. Its questions are rebuilt only when the leader
                       # beats the tree they were built from by m, the climb takes only a rival better by m, and the
                       # rebuild's polish moves a meter only for m. Seed 81, M2s_0, 7 + 1, simplified day: 12 rebuilds
                       # on near-ties re-placed home 47 hour by hour; it ended across the inner cabinet at a gap of 0.3
                       # (68 -> 31 right paths). The hourly leader and the day's result change by LEAD_MARGIN.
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
STAKES = True          # eq. 15 weighs each open question by its HG-W weight (`question_weights`); off (STAKES=0 in
                       # day_replay, P0's UW ablation): every open question weighs 1. The name is the switch's since
                       # 2026-12-02, when the weight was a question's stakes (the share of meters whose path differs);
                       # its weights since are HG-W's (the second freeze, 2026-12-06). HG-W, the half-gap weights
                       # (the user: "fix the g/2 + A2-W as the main probing way, give it a new name"): every open
                       # question weighs w_R = 2 p_R, p_R = 1 / (1 + e^(g_R / 2)), g_R = H_R - H_lead, recomputed every
                       # hour, and nothing else. The half gap is p_R calibrated against the truth
                       # (diagnostics/p_r_calibration.py, phase B's 96 days on 48 feeders: the chance R is closer to
                       # the truth falls as 1/(1 + e^(0.07 + 0.54 g)), the slope's 95% interval 0.40-0.74), where
                       # 1/(1 + e^g) made questions near m nearly weightless (the user: "1/(1+exp{g_R}) is too huge for
                       # questions nearly dropped"). A rival scored above the leader (g_R < 0; the leader changes only
                       # by m) takes the same formula (the user: "just use g/2 for all"). Seed 81, E4's 16 cases at
                       # 7 + 1, replayed from the same starts (e4b_parts_phalf.jsonl): every meter kept on all 16, no
                       # false line at the end, 11 of 20 questions certified as with A2-W, 15% less spend. The first
                       # freeze's weights (a_R 2 p_R (phi_R - pi_R) / n * m / delta_R, with the passive and order
                       # rates' pi_R and phi_R) and the earlier "stakes" and "context" weights, with their switches
                       # (WEIGHTS, A_R, ROOT, PI, PHI, HALF_GAP, PASSIVE_HOURS), were removed at OF (2026-12-19): no
                       # run since the second freeze read them. probe_cert at 71769df or earlier has them
END_CLIMB = True       # the end of the day climbs from the leader on all data (`climb`, as step 1 does) before Algorithm
                       # 1's rerun is weighed against it. Seed 81, M2p_1, 7 + 1, combined day: the orders refuted the
                       # leader (70 of 74 right, a 4-home lateral missing) by 62 against the truth, but no question held
                       # the lateral; the rerun fell to a 21-of-74 tree and replaced it. The climb reached the truth
                       # (diagnostics/end_climb_check.py, 10 min)
NEW_LINES = True       # the one-edit rivals also include, at every node with NEW_LINE_KIDS or more children, the node
NEW_LINE_KIDS = 5      # MIQP's best new line there (`new_lines`; 2026-12-01, the user: test it). Seed 81, M2p_1, 6 + 1: the
                       # 6-day tree had no cabinet line, the questions could only add laterals of 2-4 homes, and the day
                       # ordered in 5 hours; a missing cabinet line is a union of many children, which the node MIQP finds
ATTACH = True          # questions attached to the day's start tree (2026-12-06, the user: "when the probing day receiving
                       # a topo, we can attach questions; and when use ALG1 to generate topo, we can pass the questions"):
                       # each line L that Algorithm 1's decided step dropped (node_probe2.refit's `undecided`: removing L
                       # cost less than m, so T + L scores better than T by less than m) is the question "undecided j",
                       # T + L, at every build of the day (`ask`), unless T holds L or T + L would cross. Algorithm 1 at
                       # the split's start passes its dropped lines to day 1, each day's end to the next day. Off: the
                       # questions come from the tree alone (the frozen day of 2026-12-04). Seed 81's 8 + 0 trees with
                       # p_s = 2 dropped one line on 16 feeders (e9_ps2_base), so few days see one
RANDOM = None          # phase Q, the budget-matched random probing baseline (2026-12-16, the user: "add one on
                       # development seeds 81-86 at 5 + 1, matching procurement expenditure, resource availability,
                       # physical constraints, initial trees and exogenous data"). None: the proposed day. Else
                       # dict(plan={hour: CNY}, rep=k): in each hour of the plan (the proposed day's order hours with the
                       # CNY it committed there) the order is random (`random_order`) within that CNY and the hour's own
                       # limits; nothing is bought in other hours. The questions, the leader, the feedback and the day's
                       # end stay the proposed day's. day_replay.py --random sets it; the frozen method never does.
                       # P0's labelled baselines (2026-12-18, D6 and D22; day_replay.py --baseline): dict(rule=
                       # "RAND-H" | "RAND-F" | "EXC", plan={hour: CNY}, rep=k, basis="settled" | "committed"[,
                       # fill="repair" | "largest"]): in a plan hour h the target is T_h = plan_h + the carry
                       # (`fill_order`: random participants and directions, each its largest eligible offer, with fill
                       # "repair" (registered; the default) then the spend repair and the fill again, with "largest"
                       # (the labelled spend comparison) the fill alone; `exc_order`: the most sum |u|, then the most
                       # CNY, two exact MILPs) within T_h and the hour's own limits; the carry is T_h less what the hour settled (or
                       # committed) and goes to the next plan hour; nothing is bought outside the plan hours. A dict
                       # without "rule" stays phase Q's random order (replays of its rows)
RANDOM_SEED = 20261216 # the random orders' stream: (RANDOM_SEED, rep, the case's name, hour), one stream per hour
BASELINE_SEED = 20261218   # P0's baseline streams (D6): (BASELINE_SEED, mode, rep, crc32(case name), slot); rep 1, 2, ...
BASELINE_MODES = {"RAND-H": 1, "RAND-F": 2}     # the fill's stream by hour (slot h); mode 3 (slot 24): RAND-F's hours
FILLS = ("repair", "largest")   # RAND's fill, the registered one first (2026-12-18 ~16:25 UTC, the main session's A2,
                       # before any row: D6 needs a feasible spend-filling procedure registered before any row and a
                       # median settled ratio of at least 0.95; the fill alone reached about 0.86-0.90 in M, where the
                       # power cap binds): "repair" (registered, the default of a baseline dict without "fill": each
                       # drawn participant's largest eligible offer in the drawn direction, then, while the target is
                       # not spent, an ordered participant drawn at random moves to its dearest eligible offer, and the
                       # fill runs again; `fill_order`); "largest" (the fill alone: a labelled spend comparison only,
                       # never a reported baseline)
EXC_TOL_KW = 1e-3      # kW (registered: the main session approved the 1 W rule, A5, 2026-12-18 ~16:25 UTC; the 10 W
                       # run, EXC_TOL_KW=0.01, is an info sensitivity only): EXC's first MILP proves the largest sum
                       # |u| to this absolute gap (1 W, the resolution the offered ranges are logged to), and its second MILP takes the most CNY among the orders within
                       # this of the first's sum |u|. So EXC is in effect "the most CNY among the orders within 1 W of
                       # the largest sum |u|"; in an hour where the power cap binds, the dearest fill of the cap. The
                       # literal rule (the most CNY among the exact maximisers, MIPGap 0) is degenerate there: the
                       # largest sum |u| is one subset sum of block sizes at the cap, reached by few orders. At a gap
                       # of 1e-9 pu, 8 seed-81 hours (A1_0, M2p_1, targets 300-2000 CNY, P0 check) took 3-40 s, 6 of 16
                       # MILPs stopped, and in 7 of the 8 hours the second MILP bought less (19-41 CNY) than at 1 W
                       # (26-68 CNY; all 16 proved in 0.1 s, the sum |u| within 0.8 W of the largest)
EXC_GAP_CNY = 1e-2     # CNY: EXC's second MILP proves the most CNY to this (absolute gap)
EXC_CUTS = 50          # EXC: at most this many solutions refused by the exact check (a Gurobi tolerance) per MILP
SOLVER_TOL = 1e-9      # EXC's MILPs: Gurobi's feasibility and integrality tolerances. The rows are the exact test's
                       # (no tightening: an offer exactly at a band edge stays as buyable as for RAND and the proposed
                       # order); a solution the exact test (`baseline_ok`) refuses at the solver's tolerance is cut off
                       # by a no-good cut and the MILP solved again
FREEZE_QUESTIONS = False   # FQ (D8, P0 2026-12-18; a labelled ablation, off in the method): the day keeps its hour-0
                           # question set all day: no rebuild when the leader beats the questions' tree by
                           # SWITCH_MARGIN, while the leader may still change within the set by LEAD_MARGIN. It gates
                           # the rebuild only (SWITCH_MARGIN = 1e9 would also make the day end's End Climb a no-op).
                           # day_replay's FREEZE_QUESTIONS=1
AIM_LOG = True        # log only, the day never reads it (2026-12-03, E4b's aim checks): each build's questions against
                       # the truth (`truth_direction`) and every hour the answered questions' gaps. The standalone code
                       # folds it off
# Simplified 2026-12-01 (the user: one rule per part). Gone: the re-search on a 95% evidence shortfall (REFRESH; off
# since 2026-11-30, it changed no certificate), the model check that halved the order power after a misfit hour (it
# acted in 11 of 1254 seed-81 order hours) and the shortlist's "enough" acceptance (the MIQP now always runs; order
# solves are 2-3% of a ladder's time); the re-ask only for "add" leaders and its "drop A" questions are now the
# general rule (a new leader's one-edit rivals plus the trees that led earlier that day).
OA_GAP = .01           # order_oa (the DC reformulation; benchmark and tests only): stop within 1% of the bound
OA_ROUNDS = 200        # outer-approximation rounds at most
OA_SECONDS = 30.       # and seconds at most (the best order found is used)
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
    if ADDITIONS and up is not None:
        for name, T in additions(model, tree, up).items():
            if take(T):
                seen.add(T)
                trees[name] = T
    if NEW_LINES:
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


def random_order(case, budget, rng):
    """The random baseline's order for one hour (RANDOM): the offers the proposed order may choose from
    (probe_order_exact.menu: each offer alone within the budget, the transformer and every tree's voltage band; the
    participants' own menus, or the room-based blocks), then the participants in a random order, each taking one of
    its offers drawn at random among those that keep the order within the budget, the power cap (case.max_total), the
    homes limit (probe_order_exact.HOMES) and every tree's voltage band (node_probe.band_ok); a participant with no
    such offer is passed over. Returns u (pu per meter) or None."""
    from ptid.runs import probe_order_exact
    groups = probe_order_exact.menu(case, budget)
    preds = [case.lead, *case.rivals.values()]
    u, spent, power = np.zeros(case.model.n), 0., 0.
    for i in rng.permutation(sorted(groups)).tolist():
        if np.count_nonzero(u) >= probe_order_exact.HOMES:
            break
        opts = [(a, c) for a, c in groups[i][1:] if spent+c <= budget+1e-9 and power+abs(a) <= case.max_total+1e-12]
        for j in rng.permutation(len(opts)).tolist():
            a, c = opts[j]
            v = u.copy()
            v[i] = a
            if node_probe.band_ok(preds, v, case.forecast, case.model.sigma2):
                u, spent, power = v, spent+c, power+abs(a)
                break
    return u if np.any(u) else None


def random_seed(name, rep, h):
    """The random order's stream for case `name`, repetition `rep`, hour h of the day."""
    return np.random.default_rng([RANDOM_SEED, int(rep), zlib.crc32(name.encode()), int(h)])


def baseline_seed(name, rep, mode, slot):
    """P0's baseline stream (D6): case `name`, repetition `rep`, mode (BASELINE_MODES: 1 a RAND-H hour, 2 a RAND-F hour;
    3 RAND-F's draw of the hours) and slot (the hour; 24 for RAND-F's hours)."""
    return np.random.default_rng([BASELINE_SEED, int(mode), int(rep), zlib.crc32(name.encode()), int(slot)])


def baseline_menu(case, menu_budget):
    """The offers P0's baselines choose from: the menu the proposed order would see at this state
    (probe_order_exact.menu at the day's own hourly budget `menu_budget`: the participants' own menus, the A set's homes
    and the M set's microgrids alike since OF, 2026-12-19, as the operator keeps them; until then the four blocks of
    each hour's range in the M set's battery world), less the offers smaller than households.MIN_KW (0.01 kW, below
    which the A households make no offer: in the battery world a range found by bisection can be a few nW, whose
    blocks are numerical dust that would take a participant's place). {meter: [(0, 0), (signed pu, CNY), ...]} with
    at least one offer each."""
    from ptid.runs import probe_order_exact as poe
    out = {}
    for i, opts in poe.menu(case, menu_budget).items():
        kept = [(a, c) for a, c in opts[1:] if abs(a)*BASE_KW >= households.MIN_KW]
        if kept:
            out[i] = [(0., 0.), *kept]
    return out


def baseline_ok(case, u):
    """The exact test of an order P0's baselines buy (`fill_order`, `exc_order`) apart from its CNY (the callers test
    that), with the proposed order's limits: summed |u| within the power cap (case.max_total), at most
    probe_order_exact.HOMES participants, and every tree's predicted voltage band with the PCC within the transformer
    (node_probe.band_ok). u: pu per meter."""
    from ptid.runs import probe_order_exact as poe
    return (np.count_nonzero(u) <= poe.HOMES and float(np.abs(u).sum()) <= case.max_total+1e-12
            and node_probe.band_ok([case.lead, *case.rivals.values()], u, case.forecast, case.model.sigma2))


STOPS = ("homes", "no offer", "target", "cap", "transformer", "band", "open")    # order_limit's causes


def order_limit(case, groups, u, spent, target):
    """Why the order u (committed `spent` CNY) takes no further participant (P0's spend readout, D6; logging only):
    "homes" (HOMES participants ordered), else over the offers of `groups` at the meters not in u, the first limit in
    the order target, power cap, transformer, band that leaves none of them: "no offer" (no meter left with an offer),
    "target" (none within the CNY left), "cap" (some within the CNY left, none also within the power cap left: the cap
    binds), "transformer", "band" (each tree's predicted band, the exact test `baseline_ok`), or "open" (an offer still
    fits). Returns (the cause, {left_cny: the target less `spent`, left_kw: the power cap left, min_kw: the smallest
    offer within the CNY left (kW), when one is})."""
    from ptid.runs import probe_order_exact as poe
    power = float(np.abs(u).sum())
    left = dict(left_cny=target-spent, left_kw=(case.max_total-power)*BASE_KW)
    if np.count_nonzero(u) >= poe.HOMES:
        return "homes", left
    rest = [(i, a, c) for i in sorted(groups) if u[i] == 0. for a, c in groups[i][1:]]
    if not rest:
        return "no offer", left
    rest = [o for o in rest if spent+o[2] <= target+1e-9]
    if not rest:
        return "target", left
    left["min_kw"] = min(abs(a) for _, a, _ in rest)*BASE_KW
    meters = np.arange(len(u))
    for cause, fits in (("cap", lambda i, a: power+abs(a) <= case.max_total+1e-12),
                        ("transformer", lambda i, a: case.forecast["pcc"]+u.sum()+a <= node_probe.PS.transformer),
                        ("band", lambda i, a: baseline_ok(case, np.where(meters == i, a, u)))):
        rest = [o for o in rest if fits(o[0], o[1])]
        if not rest:
            return cause, left
    return "open", left


def fill_order(case, menu_budget, target, rng, repair=False):
    """RAND-H and RAND-F's order for one hour (P0, D6; a labelled baseline, never the method): the offers of
    `baseline_menu`, then, until no participant has an eligible offer or HOMES participants are ordered: a participant
    drawn uniformly among those not yet ordered that have an eligible offer, a direction drawn uniformly among its
    directions with one, and its largest eligible offer there (the largest |u|, then the most CNY: spend filling; the
    size depends on no question). Eligible: with the offer added, the committed CNY within `target`, summed |u| within
    the power cap, at most HOMES participants, the transformer and every tree's predicted band (`baseline_ok`; an
    incremental test first, then the exact one for the drawn offer: an offer the exact test refuses at a floating-point
    edge is left out and the draw repeated).
    repair (fill "repair", the registered fill (A2, before any row); False: the fill above alone, "largest", the
    labelled spend comparison): when the fill stops, the spend repair: while an ordered participant has an eligible
    offer dearer than its own (the order with that offer in place of its own within the target and every limit above), a participant is
    drawn uniformly among those and moves to its dearest such offer (then the largest |u|); then the fill runs again,
    until neither changes the order (each step adds a participant or raises the committed CNY, so it ends). Who is
    ordered and the first direction stay random; the repair spends the target where the power cap or the homes limit
    binds (a cheap up offer moved to a dearer down offer of the same participant).
    Returns (u or None, info: committed CNY, draws, why it stopped (order_limit: "homes", "target", "cap", ...; with
    the CNY and the power cap left and the smallest offer within the CNY left), the menu's participants and offers, the
    offers the exact test refused, and with repair the repairs)."""
    from ptid.runs import probe_order_exact as poe
    groups = baseline_menu(case, menu_budget)
    low, high, y, dy = poe.predictions(case)            # every tree's band, stacked (band_ok's test)
    ps, n = node_probe.PS, case.model.n
    u, v, spent, power, draws, refused, paid, repairs = np.zeros(n), y.copy(), 0., 0., 0, set(), {}, 0
    while True:
        while np.count_nonzero(u) < poe.HOMES:          # the fill
            elig = {}
            for i in sorted(groups):
                if u[i] != 0.:
                    continue
                for a, c in groups[i][1:]:
                    if ((i, a) in refused or spent+c > target+1e-9 or power+abs(a) > case.max_total+1e-12
                            or case.forecast["pcc"]+u.sum()+a > ps.transformer):
                        continue
                    w = v+dy[:, i]*a
                    if np.all((w >= low) & (w <= high)):
                        elig.setdefault(i, {}).setdefault(1 if a > 0 else -1, []).append((a, c))
            if not elig:
                break
            keys = sorted(elig)
            i = keys[int(rng.integers(len(keys)))]
            sides = sorted(elig[i])
            a, c = max(elig[i][sides[int(rng.integers(len(sides)))]], key=lambda o: (abs(o[0]), o[1]))
            w = u.copy()
            w[i] = a
            if not baseline_ok(case, w):                # the exact test (a floating-point edge of the incremental one)
                refused.add((i, a))
                continue
            u, spent, power, draws, paid[i] = w, spent+c, power+abs(a), draws+1, c
            v = y+dy@u
        if not repair:
            break
        moved = False
        while True:                                     # the spend repair (fill "repair" only)
            dearer = {}
            for i in sorted(paid):
                for a, c in groups[i][1:]:
                    if (c <= paid[i] or (i, a) in refused or spent-paid[i]+c > target+1e-9
                            or power-abs(u[i])+abs(a) > case.max_total+1e-12
                            or case.forecast["pcc"]+u.sum()-u[i]+a > ps.transformer):
                        continue
                    w = v+dy[:, i]*(a-u[i])
                    if np.all((w >= low) & (w <= high)):
                        dearer.setdefault(i, []).append((a, c))
            if not dearer:
                break
            keys = sorted(dearer)
            i = keys[int(rng.integers(len(keys)))]
            a, c = max(dearer[i], key=lambda o: (o[1], abs(o[0])))
            w = u.copy()
            w[i] = a
            if not baseline_ok(case, w):
                refused.add((i, a))
                continue
            u, spent, power, paid[i] = w, spent-paid[i]+c, power-abs(u[i])+abs(a), c
            v, repairs, moved = y+dy@u, repairs+1, True
        if not moved:
            break
    stop, left = order_limit(case, groups, u, spent, target)
    return (u if np.any(u) else None), dict(committed=spent, draws=draws, stop=stop, **left, participants=len(groups),
                                             offers=sum(len(o)-1 for o in groups.values()), refused=len(refused),
                                             **({"repairs": repairs} if repair else {}))


GRB_STATUS = {2: "optimal", 3: "infeasible", 9: "time limit", 11: "interrupted"}


def exc_order(case, menu_budget, target, seconds=ORDER_SECONDS):
    """EXC's order for one hour (P0, D22; a labelled question-agnostic baseline, never the method): over the offers of
    `baseline_menu` (the proposed order's menu less the dust), the order that maximises sum_i |u_i| (pu, held over the
    hour) and, among the orders within EXC_TOL_KW of that, the most committed CNY (spend filling), within the same
    limits as RAND-H and the proposed order: committed CNY within `target`, summed |u| within the power cap, at most
    HOMES participants with one offer each, the transformer, and every tree's predicted voltage band (the leader and the
    day's open questions; binding only when something is bought, as order_miqp's). Topology enters the feasible set
    (the band) only, never the objective. Two Gurobi MILPs (binary offers, one thread, `seconds` each), proved to an
    absolute gap of EXC_TOL_KW (the first) and EXC_GAP_CNY (the second), on the exact test's rows (feasibility and
    integrality tolerance SOLVER_TOL); a solution the exact test (`baseline_ok`) refuses at the solver's tolerance is cut
    off (a no-good cut: it is infeasible, so no feasible order is lost) and the MILP solved again, at most EXC_CUTS
    times (then the best exactly feasible solution the solver found, status "cut limit"). A stopped MILP keeps its best
    exactly feasible order (logged with its bound). Returns (u or None, info: the offers, each MILP's status
    ("optimal": proved to its gap), objective and bound (1: sum |u| in kW of the first MILP's order, 2: CNY of the order
    bought), cuts, the committed CNY, seconds, and why the order takes no further participant: order_limit's cause,
    the CNY and the power cap left)."""
    from ptid.runs import probe_order_exact as poe
    t0 = time.perf_counter()
    groups = baseline_menu(case, menu_budget)
    offers = [(i, a, c) for i in sorted(groups) for a, c in groups[i][1:] if c <= target+1e-9]
    info = dict(offers=len(offers), status=[], obj=[], bound=[], cuts=[], committed=0., seconds=0.)
    if not offers:
        stop, left = order_limit(case, groups, np.zeros(case.model.n), 0., target)
        return None, dict(info, stop=stop, **left)
    n, N, ps, tol = case.model.n, len(offers), node_probe.PS, SOLVER_TOL
    P = np.zeros((n, N))
    for k, (i, a, _) in enumerate(offers):
        P[i, k] = a
    cost, size = np.array([c for *_, c in offers]), np.abs(P).sum(0)
    low, high, y, dy = poe.predictions(case)
    D = dy@P
    big = np.abs(D).sum(1)+np.abs(y)+abs(low)+abs(high)+1.
    B = big[:, None]
    exact = lambda sel: float(cost@sel) <= target+1e-9 and baseline_ok(case, P@sel)
    with gp.Model(env=env()) as m:
        m.Params.OutputFlag, m.Params.Threads, m.Params.MIPGap = 0, 1, 0.
        m.Params.FeasibilityTol, m.Params.IntFeasTol = tol, tol
        x = m.addMVar(N, vtype=gp.GRB.BINARY)
        buy = m.addMVar(1, vtype=gp.GRB.BINARY)
        for i in sorted(groups):
            idx = [k for k, o in enumerate(offers) if o[0] == i]
            if idx:
                m.addConstr(x[idx].sum() <= 1)
        m.addConstr(x.sum() <= poe.HOMES*buy[0])
        m.addConstr(cost@x <= target)
        m.addConstr(size@x <= case.max_total+1e-12)     # the exact test's rows (baseline_ok)
        m.addConstr(P.sum(0)@x <= ps.transformer-case.forecast["pcc"])
        m.addConstr(D@x-B@buy >= low-y-big)             # the band binds only when something is bought
        m.addConstr(D@x+B@buy <= high-y+big)

        def solve(objective, gap, start, value):
            """One MILP: (an exactly feasible selection or None, status, bound, cuts)."""
            m.setObjective(objective, gp.GRB.MAXIMIZE)
            m.Params.MIPGapAbs = gap
            t, cuts, spare = time.perf_counter(), 0, None
            while True:
                m.Params.TimeLimit = max(1., seconds-(time.perf_counter()-t))
                if start is not None:
                    x.Start, buy.Start = start.astype(float), np.ones(1)
                m.optimize()
                status = GRB_STATUS.get(m.Status, str(m.Status))
                if m.SolCount == 0:
                    return spare, status, None, cuts
                sel = x.X > .5
                if exact(sel):
                    return sel, status, float(m.ObjBound), cuts
                for k in range(1, m.SolCount):          # the solver's other solutions: the best exactly feasible one
                    m.Params.SolutionNumber = k         # is kept in case the cut limit is reached
                    alt = np.asarray(x.Xn) > .5
                    if exact(alt) and (spare is None or value(alt) > value(spare)):
                        spare = alt
                if cuts >= EXC_CUTS:
                    return spare, "cut limit", float(m.ObjBound), cuts
                cuts += 1                               # refused at a solver tolerance (infeasible): cut it off
                m.addConstr(x[np.flatnonzero(sel)].sum()-x[np.flatnonzero(~sel)].sum() <= int(sel.sum())-1)

        sel, status, bound, cuts = solve(size@x, EXC_TOL_KW/BASE_KW, None, lambda s: float(size@s))   # 1: the most power
        info["status"].append(status)
        info["cuts"].append(cuts)
        info["bound"].append(None if bound is None else round(bound*BASE_KW, 6))
        if sel is None or not sel.any():
            info["obj"].append(0.)
            stop, left = order_limit(case, groups, np.zeros(n), 0., target)
            return None, dict(info, stop=stop, **left, seconds=round(time.perf_counter()-t0, 3))
        best = float(size@sel)
        info["obj"].append(round(best*BASE_KW, 6))
        m.addConstr(size@x >= best-EXC_TOL_KW/BASE_KW+tol)
        first = sel
        sel, status, bound, cuts = solve(cost@x, EXC_GAP_CNY, first, lambda s: float(cost@s))   # 2: the most CNY
        info["status"].append(status)
        info["cuts"].append(cuts)
        info["bound"].append(None if bound is None else round(bound, 6))
        if sel is None or float(size@sel) < best-EXC_TOL_KW/BASE_KW or float(cost@sel) < float(cost@first):
            sel = first                                 # (the first MILP's order is feasible in the second: kept)
        info["obj"].append(round(float(cost@sel), 6))
    u = P@sel
    assert exact(sel)
    stop, left = order_limit(case, groups, u, float(cost@sel), target)
    return u, dict(info, committed=float(cost@sel), stop=stop, **left, seconds=round(time.perf_counter()-t0, 3))


def cost_of(u):
    """CNY for one hour: extra consumption at price_up, reduced consumption at price_down (per kWh)."""
    ps = node_probe.PS
    return float(np.sum(np.where(u > 0, ps.price_up, ps.price_down)*np.abs(u)))*BASE_KW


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


def climb(model, tree, seconds=SECONDS, up=None):
    """Polish `tree` (with STEADY, moves of m or more) and take its one-edit rivals within m (the load's places within
    PLACE_MARGIN) (`questions`); while one of them scores better (by m with STEADY), start again from it (at most
    CLIMB times). Returns (the rivals with the climbed tree as "T", {question: meter}, {question: H})."""
    step = SWITCH_MARGIN if STEADY else 0.      # a change of the working tree needs this much
    passes, last_moved = 0, False
    for _ in range(CLIMB):
        passes += 1
        tree, _ = polish(model, tree, model.n, max(step, 1e-3))
        trees, meters = questions(model, tree, seconds, within=M, up=up)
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
    trees, _, H = climb(model, tree, seconds, up) if climb_it else built(model, tree, seconds, up)
    for j, T in enumerate(led):
        T = canonical(T)
        if T not in trees.values() and laminar(T):
            trees[f"led {j}"] = T
            H[f"led {j}"] = score(model, T)
    fate = {}
    for j, L in enumerate(attached if ATTACH else ()):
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


def truth_direction(f, trees):
    """Log only: the day never reads it (2026-12-03, the user: E4b checks whether each part of probing does what it is
    meant to do, EXPERIMENTS.md "E4b: each part's aim"). For each question R of a build, how much closer to the truth
    R's tree is than the tree T the questions were built from: [MAST distance of T minus R's, R's meters with the right
    path minus T's] (ptid.method.mast; a meter's path is the set of lines that hold it, as main_cases.right_paths counts
    it); R is toward the truth when the first is positive, as in diagnostics/question_census.py. Leaves beyond the
    meters (an unmetered load) are left out of both trees. Any feeder: node_study.truth answers for both kinds."""
    from ptid.method import mast
    from ptid.runs.node_study import truth
    n, true = f.n, canonical(truth(f)[0])

    def on_meters(T):
        return canonical(tuple(i for i in C if i < n) for C in T if sum(i < n for i in C) >= 2)

    def right(T):
        return sum({C for C in T if i in C} == {C for C in true if i in C} for i in range(n))

    base = on_meters(trees["T"])
    d0, r0 = mast.agreement(base, true, n)[0], right(base)
    out = {}
    for k, T in trees.items():
        if k != "T":
            T = on_meters(T)
            out[k] = [d0-mast.agreement(T, true, n)[0], right(T)-r0]
    return out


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
    trees = ask(model, tree, seconds, up=up, attached=attached, status=fates, climb_it=START_CLIMB)
    if AIM_LOG:                                         # log only (the hour of each build)
        toward = truth_direction(f, trees)
    cap = order_cap(data, f)
    cap_hour, cap_day = node_probe2.CAPS[node_probe2.ARM]      # CNY (main_cases' --budget)
    lead, log, spent, led, asks = "T", [], 0., [], 0
    if RANDOM is not None:                              # P0's baselines (off in the proposed day): CNY carried to the
        carry = 0.                                      # next plan hour
    acc, last = {}, {}                  # step 3b: {question: [sum r, sum e, p_R when the sums began]}, {question: (gap, e)}
    questions0, lines0 = len(trees)-1, len(cabinet_lines(trees["T"]))
    for h in range(24):
        model, _ = model_of(data, load=load)
        H = {k: score(model, T) for k, T in trees.items()}
        prev, best = lead, min(H, key=H.get)
        lead = best if H[best] < H[prev]-LEAD_MARGIN else prev          # a new leader only by LEAD_MARGIN (m)
        asked = not FREEZE_QUESTIONS and lead != "T" and H["T"]-H[lead] >= (SWITCH_MARGIN if STEADY else 0.)
        if asked:                                       # the leader beats the questions' tree (by m, STEADY): its own
            led.append(trees["T"])                      # one-edit rivals (step 1 from it), the trees the questions
            trees = ask(model, trees[lead], seconds, up=up, led=led, attached=attached,     # were built from stay
                        climb_it=SWITCH_CLIMB)                                          # rivals
            if AIM_LOG:                                 # (log only)
                toward = truth_direction(f, trees)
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
        if AIM_LOG:                                     # log only: this build's questions against the truth, and the
            if h == 0 or asked:                         # answered questions' gaps (E4b's calibration check follows a
                entry["toward"] = toward                # question through the hour it is answered)
            entry["closed"] = {k: round(H[k]-H[lead], 2) for k in trees if k != lead and k not in delta}
        u, budget = None, min(cap_hour, cap_day-spent)
        offers = world.menu(h)                          # the participants' menus (None: room-based blocks, legacy)
        if RANDOM is not None:                          # the baselines (off in the proposed day): phase Q's random order
            rule = RANDOM.get("rule")                   # within the proposed day's CNY of this hour (rule None), or
            if rule is None:                            # P0's RAND-H, RAND-F and EXC (D6, D22) within the hour's target
                rb = min(budget, RANDOM["plan"].get(h, 0.))
            elif h in RANDOM["plan"]:                   # a plan hour: T_h = plan_h + the carry, within the day's own
                goal = RANDOM["plan"][h]+carry          # hourly budget
                rb = min(budget, goal)
                entry["baseline"] = dict(rule=rule, plan=RANDOM["plan"][h], carry_in=carry, target=rb, committed=0.,
                                         kw=0., meters=0, cap_kw=cap*BASE_KW)     # cap_kw: the hour's power cap
                if rb <= 1e-6:                          # nothing to buy: the hour's target or the day's budget is 0
                    entry["baseline"]["stop"] = "target" if goal <= 1e-6 else "budget"
            else:                                       # nothing is bought outside the plan hours
                rb = 0.
            if rb > 1e-6:
                fc = dict(probe.forecast(data, *leaf_flows(data, model), first_hour+h), tan=world.tan)
                pred = {k: probe.prediction(model, trees[k], fc) for k in [lead, *delta]}
                case = SimpleNamespace(model=model, lead=pred[lead], rivals={k: pred[k] for k in delta}, forecast=fc,
                                       up=up, down=down, max_total=cap, offers=offers)
                if rule is None:
                    u = random_order(case, rb, random_seed(f.name, RANDOM["rep"], h))
                    entry["random"] = round(rb, 1)
                else:                                   # the menu at the day's own hourly budget, as the proposed
                    u, binfo = (exc_order(case, budget, rb) if rule == "EXC" else   # order sees it
                                fill_order(case, budget, rb, baseline_seed(f.name, RANDOM["rep"], BASELINE_MODES[rule], h),
                                           repair=RANDOM.get("fill", FILLS[0]) == "repair"))
                    entry["baseline"].update(binfo, kw=0. if u is None else float(np.abs(u).sum())*BASE_KW,
                                             meters=0 if u is None else int(np.count_nonzero(u)))
                if delta:                               # the feedback's prediction of this hour, as the day keeps it
                    seps = {k: probe.separation(pred[lead], pred[k], model.sigma2) for k in delta}
                    e = evidence(seps, np.zeros(model.n) if u is None else u)
                    last = {k: (H[k]-H[lead], e[k]) for k in delta}
                if u is not None:
                    entry.update(order={int(i): float(u[i]) for i in np.flatnonzero(u)}, cost=world.committed(u, offers))
                    if delta:
                        entry["expect"] = {k: round(e[k], 3) for k in delta}
        elif delta and budget > 1e-6:
            fc = dict(probe.forecast(data, *leaf_flows(data, model), first_hour+h), tan=world.tan)
            pred = {k: probe.prediction(model, trees[k], fc) for k in [lead, *delta]}
            felt = {lead: pred[lead], **{k: shrink(pred[lead], pred[k], kappa[k]) for k in delta}}
            weight = question_weights(H, lead, delta) if STAKES else None     # HG-W (STAKES=0, UW: every rival 1)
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
        if RANDOM is not None and "baseline" in entry:  # P0's baselines: the hour's spend and the carry on the basis
            b = entry["baseline"]                       # registered (settled: the delivery log's, its committed cost
            paid = float(entry["cost"] if RANDOM.get("basis") == "committed" else      # where a world logs none)
                         (delivery or {}).get("settled", entry["cost"]))
            carry = max(0., goal-paid)
            b.update(committed=entry["cost"], over=entry["cost"]-rb, settled=float((delivery or {}).get(
                "settled", entry["cost"])), kwh_delivered=float((delivery or {}).get("kwh_delivered", b["kw"])),
                     carry_out=carry)
        spent += entry["cost"]                          # the day budgets with the committed cost; settled (the
        log.append(entry)                               # delivery log's) is the reported expenditure and P0's plans',
        data = join(data, sim.hours(first_hour+h, 1, dp, dq))     # carry's and r_S's basis; both full precision
    model, _ = model_of(data, load=load)
    H = {k: score(model, T) for k, T in trees.items()}
    top = min(H, key=H.get)
    lead = top if H[top] < H[lead]-LEAD_MARGIN else lead                # the day's leader changes by LEAD_MARGIN too
    targets = dict(questions=questions0, lines=lines0,
                   attached=[list(L) for L in attached] if ATTACH else [], attached_status=fates, asks=asks, led=len(led),
                   lead=lead, lead_tree=[list(C) for C in trees[lead]],
                   end={k: round(H[k]-H[lead], 2) for k in H if k != lead and H[k]-H[lead] < 2*M})
    if RANDOM is not None and RANDOM.get("rule") is not None:      # P0's baselines: the day's plan and what was left
        targets["baseline"] = dict(rule=RANDOM["rule"], rep=RANDOM["rep"], basis=RANDOM.get("basis", "settled"),
                                   plan_hours=len(RANDOM["plan"]), plan_total=float(sum(RANDOM["plan"].values())),
                                   unspent=carry, **({} if RANDOM["rule"] == "EXC" else
                                                     {"fill": RANDOM.get("fill", FILLS[0])}))
    return data, log, targets, trees[lead]


def rebuild_day(f, sim, data, first_hour, hourly, kind="flat"):
    """The data of a logged probing day joined to `data`: each hour's logged order (`hourly`, kW per meter) delivered
    by the world the row ran in (kind: households.kind_of(the rung's switches); "flat": held over the hour at the
    loads' power factor; "menus": the participants' delivery on the actual load, the states carried through the day,
    the logged orders snapped to the offers they were; "battery": as "menus" for the A set, and the M set's batteries
    run again hour by hour from the passive history with the accepted kW their delivery log holds unrounded (the
    hourly order: to 1e-6 kW), so the day is rebuilt as it ran)."""
    world = households.world(f, sim, first_hour, kind)
    world.hold_room = False                             # deliver the logged orders as the day did (an M row made before
    exact = isinstance(world, households.Microgrids)    # the P0 fix, 2026-12-17, ordered at homes without a battery)
    for e in hourly:                                    # (the M set's battery world: its menu, version 2 since OF, or
        o, u = e.get("order") or {}, None               # the ranges, version 1, never changes the accepted kW, so both
        if exact and o:                                 # rebuild as they ran, unsnapped)
            o = e["delivery"]["accepted"]
        if o:
            u = np.zeros(f.n)
            for i, a in o.items():
                u[int(i)] = a/BASE_KW
        world.menu(e["hour"])
        dp, dq, _ = world.deliver(e["hour"], u if exact else world.snap(u))
        data = join(data, sim.hours(first_hour+e["hour"], 1, dp, dq))
    return data


def head(f, D_tree, seconds=SECONDS):
    """The ladder's 8 + 0 rows from the proposed tree: as identified (`proposed`: Algorithm 1's own tree, E1's, which
    every comparison of x + 1 with (x + 1) + 0 uses since 2026-12-04, F2 of EXPERIMENTS.md section 6), and after the
    root swap and polish once more (`proposed_finished`, a log only: X240 already ends with them). The root swap gets
    Algorithm 1's node MIQP limit (node_probe2.ST.node_seconds; `seconds` until 2026-12-04, F1). The ladder's parts
    (head, passive_rung, split_rung) share nothing (the Simulator is stateless), so main_cases runs them side by side;
    one() runs them in a row."""
    t0 = time.perf_counter()
    model, _ = model_of(Simulator(f).history())
    dec = node_probe2.DECIDED and node_probe2.ST.decided_step    # XSF (2026-12-11): the arm's decided step
    if dec:                                     # rows made before Algorithm 1 ended with the decided tree
        D_tree = node_probe2.decided(model, D_tree)[0]
    ref, moves = node_probe2.finish(model, D_tree, node_probe2.ST.node_seconds, node_probe2.end_margin(node_probe2.ST),
                                    gamma=node_probe2.ST.root_gamma,
                                    **node_probe2.off_root(node_probe2.ST.root_swap))     # phase O: the arm's root swap
    if dec:
        ref = node_probe2.decided(model, ref)[0]
    return dict(feeder=f.name, rule="cert", proposed=outcome(model, D_tree, f, seconds),
                proposed_finished=dict(**outcome(model, ref, f, seconds), moves=moves), splits={},
                head_seconds=time.perf_counter()-t0)


def passive_rung(f, seconds=SECONDS):
    """The fair 8 + 0: the ladder's own Algorithm 1 run on the 8 passive days."""
    t0 = time.perf_counter()
    data = Simulator(f).history()
    passive, model, passive_moves, _ = node_probe2.refit(data, seconds)   # its model (the gate as Algorithm 1 decided)
    return dict(**outcome(model, passive, f, seconds), moves=passive_moves, seconds=time.perf_counter()-t0,
                switches=run_switches())


def run_switches():
    """What this worker runs, recorded in every rung: the day's switches and Algorithm 1's settings inside probing.
    Until 2026-12-02 the rows did not record them, and main_cases' probing ran arm D and no stakes whatever the run
    meant. `code`: the commit and whether the checkout differs from it (since 2026-12-04, F3). Since OF (2026-12-19)
    `weights` is the record "HG-W" (the one rule; rows before it hold half_gap True with weights "accuracy", and the
    removed switches a_r, root, pi, kappa_half, phi, passive_hours and devices), and `kappa` the record "usefulness"
    (kappa_of's one rule; its switch KAPPA was removed at OF, rows before it hold the switch's value, "usefulness"
    since 2026-12-03)."""
    from ptid.runs.node_study import code_version
    st = node_probe2.ST
    return dict(code=code_version(), steady=STEADY, lead_margin=LEAD_MARGIN, new_lines=NEW_LINES, end_climb=END_CLIMB,
                stakes=STAKES, weights="HG-W", kappa="usefulness", rb_max=probe.RB_MAX, p_s=model_module.P_S,
                attach=ATTACH, cap=dict(version=CAP_VERSION, share=AGG_SHARE),
                world=dict(kind=households.WORLD, share=households.SHARE, battery_share=households.BATTERY_SHARE,
                           battery=[households.BAT_KW, households.BAT_KWH, households.BAT_START],
                           export_auth=households.EXPORT_AUTH, load=[households.LOAD_KW, households.LOAD_KWH],
                           defer=households.DEFER, rebound=households.REBOUND, sizes=households.SIZES,
                           prices=[node_probe.PS.price_up, node_probe.PS.price_down],
                           **({"battery_world": households.battery_world()} if households.WORLD == "battery" else {})),
                order_seconds=ORDER_SECONDS, order_gap=ORDER_GAP,
                **({"freeze_questions": True} if FREEZE_QUESTIONS else {}),     # FQ (P0, D8): only when on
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
    kind = households.WORLD if kind is None else kind
    if days > 1 and kind == "battery" and getattr(f, "der", "") and not households.flat_only(f):
        raise NotImplementedError(f"{f.name}: {days} probing days of an M case in the battery world; it runs one day "
                                  "per passive history (the second day would start from the passive charge)")


def split_rung(f, k, seconds=SECONDS, days=None):
    """(8 - k) + k: Algorithm 1 on the first 8 - k days, then k probing days (or the first `days` of them: 6 + 1 is
    k = 2, days = 1, against 7 passive days), each ended by Algorithm 1. An M case in the "battery" world runs one
    probing day only (battery_days)."""
    battery_days(f, k if days is None else min(days, k))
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
    if END_CLIMB:                               # on the day's leaves (with the load when the leader holds it)
        model, load = model_of(data)
        if not load and any(max(C) >= model.n for C in lead):
            model, load = model_of(data, load=True)
        lead = node_probe2.on_leaves(lead, model)
        climbed = climb(model, lead, seconds, node_probe.participants(f)[0])[0]["T"]
        lead = climbed
    tree, model, moves, kept = node_probe2.refit(data, seconds, prev=lead, undecided=undecided)
    return tree, model, moves, kept, None if climbed is None else [list(C) for C in climbed]


def solve_counts(log):
    """Logging only: the MIQPs of a solve log by step and kind ("hourly/node"): proved (Gurobi's status 2), stopped,
    and each stopped one's gap in H (incumbent - bound, the units of m; None without one)."""
    out = {}
    for x in log:
        if x["kind"] in ("node", "tree"):
            c = out.setdefault(f"{x['step']}/{x['kind']}", dict(proved=0, stopped=0, stopped_gaps_h=[]))
            c["proved" if x["status"] == 2 else "stopped"] += 1
            if x["status"] != 2:
                c["stopped_gaps_h"].append(x["gap"])
    return out


def probing_day(f, sim, data, tree, first_hour, d=1, seconds=SECONDS, attached=(), undecided=None, world=None):
    """Day d of a split: probe_day from `tree` with the questions `attached` (lines, ATTACH) and the participants
    `world` (None: households.world), then the end of the day's Algorithm 1 (kept only by m), whose undecided lines
    go into `undecided` (a list; the next day's attached questions) and the row. Returns (data with the day, the
    day's tree, the day's row)."""
    from ptid.method import solvelog
    CLIMBS.clear()                              # phase S (log only): the day's climbs
    before = len(solvelog.LOG)
    data, log, targets, lead = probe_day(f, sim, data, tree, first_hour, seconds, attached, world)
    undecided = [] if undecided is None else undecided
    in_day = solve_counts(solvelog.LOG[before:])        # the 2026-12-22 review (logging only): the hours' solves
    solvelog.LOG.clear()                        # phase O (logging only): the day end's solves, apart from the hours'
    tree, model, moves, kept, targets["climbed"] = day_end(f, data, lead, seconds, undecided)
    targets["climbs"] = dict(n=len(CLIMBS), max_passes=max((p for p, _ in CLIMBS), default=0),
                             limit_hit=sum(1 for p, mv in CLIMBS if p >= CLIMB and mv), passes=[p for p, _ in CLIMBS])
    end_trace = dict(node_probe2.LAST_REFIT, solve_log=list(solvelog.LOG))   # the new tree's and the leader's steps
    ended = len(solvelog.LOG)
    with solvelog.stage("certificate"):                 # (labels the solve log only)
        accuracy = outcome(model, tree, f, seconds)
    end_trace.update(hourly_solves=in_day, certificate_log=solvelog.LOG[ended:])        # the 2026-12-22 review: DUAL
    orders = [e for e in log if e["order"] is not None]         # reuses these certificates, whose solves went unlogged
    return data, tree, dict(day=d, **accuracy, targets=targets, moves=moves, kept=kept,
                            end_trace=end_trace,
                            undecided=rises(undecided),
                            cost=sum(e["cost"] for e in log),
                            settled=sum(e.get("delivery", {}).get("settled", e["cost"]) for e in log),
                            hours=len(orders), homes=sum(len(e["order"]) for e in orders),
                            kwh=sum(abs(a) for e in orders for a in e["order"].values())*BASE_KW,
                            kwh_delivered=sum(e.get("delivery", {}).get("kwh_delivered", sum(
                                abs(a) for a in (e["order"] or {}).values())*BASE_KW) for e in log),
                            fuse_cut=sum(e.get("fuse_cut", 0.) for e in log),
                            rivals=[len(e["open"]) for e in log],
                            hourly=[dict(e,     # cost (committed CNY) at full precision (to 0.1 until OF's point 7,
                                         order={i: round(a*BASE_KW, 6) for i, a in (e["order"] or {}).items()})
                                    for e in log])      # 2026-12-19); kW to 1e-6 (to 0.01 until 2026-12-06)


def assemble(top, passive, splits):
    """The ladder row from its parts; "seconds" is the parts' total (the time one worker would take)."""
    row = dict(top, splits={str(k): s for k, s in splits.items()})
    if passive is not None:                     # main_cases full --no-fair: no fair 8 + 0
        row["passive"] = passive
    row["seconds"] = top["head_seconds"]+(passive or {}).get("seconds", 0.)+sum(s["seconds"] for s in splits.values())
    return row


def one(f, D_tree, splits=(1, 2), seconds=SECONDS):
    """The equal-data ladder (node_probe2.one's row format): 8 + 0 is the proposed tree on 8 passive days; k + (8-k)
    runs Algorithm 1 on the first 8 - k days and then k probing days (an M case in the "battery" world: k = 1 only,
    refused before any part runs: battery_days)."""
    battery_days(f, max(splits, default=0))
    return assemble(head(f, D_tree, seconds), passive_rung(f, seconds), {k: split_rung(f, k, seconds) for k in splits})
