"""Algorithm 1 (Identify), revised 2026-12-02: arms S, SL and S2 (standalone/algorithms.tex), and the components it
shares with the earlier Algorithm 1 (anchored.py: arms B, L, D, N, P, which identify hands over to). Development only.

Lines of Algorithm 1 (algorithms.tex) and where they are:
  1     the gate: the unmetered power is modelled when |its mean| >= 1% of the metered power     model.load_share
  2     the model: balance, M, noise variance, price                                             model.Model
  3-4   the nine builder trees (builders.py) and their votes; the pool keeps lines with at least first_votes votes;
        with a load, every grouping with and without it, and the load placed in each builder tree at its best place
        (with_load, place_load)
  5-6   first tree: local search to convergence, the tree MIQP from it, its claims checked        solve
  7-14  passes: line generation and the selection (price), swaps (swaps, search.node_swap), with S2 the one-meter
        polish and prune; until a pass leaves the tree unchanged                                  passes
  15-19 the end steps and the certificate (runs/node_probe2: finish, decided, certify; runs/main_cases: prune)
  with a load: its path, its places (place_costs), and its evidence with bounds (evidence)
"""
from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

from collections import Counter
from dataclasses import asdict, dataclass
import math
import time

import gurobipy as gp
import numpy as np

from . import search as _search
from . import solvelog
from .builders import builder_trees
from .labels import grouping
from .miqp import tree_miqp
from .model import GATE, Fitter, Model, balance, load_share
from .search import best_addition, local_search, node_swap, pair_swap
from .sets import canonical, crossing_map, lines_of
from .search import node_price                  # WG and WS (price_select)
from .sets import basis, children


@dataclass(frozen=True)
class Settings:
    gate: float = GATE           # load modelled only above this share of the metered power (prior setting)
    lam: float = 1.96            # structural prior, half-BIC units (ln(1/rho), rho = 0.141 on 84 real feeders)
    m: float = 4.6               # margin for labels and anchors in score units
    K: int = 9                   # nodes with at most K units (children in pricing) are searched by all their unions;
                                 # wider tree nodes are priced by the node MIQP
    rounds: int = 2              # anchored searches at most (lines 4-8)
    large_n: int = 35            # beyond this many meters the time limits are doubled
    short_seconds: float = 120.  # tree MIQP limit up to large_n meters
    long_seconds: float = 240.   # beyond large_n meters
    flip_seconds: float = 0.     # 0: the tree MIQP's limit (the user's choice of 2026-11-26: at least that)
    tighten: bool = True         # per-meter response bounds in every MIQP (False: the ablation)
    start_seconds: float = 20.   # first pass of the local search per start (doubled beyond large_n meters); the best
                                 # start is then searched to convergence
    repairs: int = 10            # lines added by pricing per round
    node_seconds: float = 60.    # node MIQP limit
    evidence: bool = True        # with a load: solve the no-load model too, for the evidence and its bounds
    seed: int = 7
    node_refinement: bool = True  # disable node pricing for the paired tree-only comparison
    p_s: int | None = None       # None uses the measured P/Q rule; 1 or 2 fixes the penalty dimension
    wide_node_miqp: bool = True  # False keeps narrow pricing and records wide nodes as untested
    node_gamma: float = 0.       # > 0: a line found at a node with c children pays gamma ln(2^c - c - 2) more
                                 # (extended BIC; search.node_price). 0 keeps the draft's price.
    node_price_from: int = 0     # W0-W2 (2026-12-17): where line generation charges node_gamma's price. 0: at nodes of
                                 # more than K children (the method, W1); k > 0: at every node of k or more children
                                 # (W2: 3). K, the enumeration / node-MIQP cutoff, is set apart and stays 9
    node_swap: bool = False      # True: after pricing, swap each tree line for the best union at its own node while
                                 # one lowers the score (search.node_swap; node MIQP beyond K children unless
                                 # wide_node_miqp is False). False keeps the draft's Algorithm 1.
    swap_passes: int = 3         # swap passes per round at most (each pass visits every line once)
    labels: bool = True          # False: no flip-test labels and so no anchors (each round's search runs over the
                                 # pool, the tree and the narrow nodes' unions); the ablation of 2026-12-02 (88% of
                                 # the first tree's labels were unsettled at 30 s, 11 of 16 seed-81 cases had none)
    first_votes: int = 1         # the pool keeps only lines held by at least this many of the builders' trees (the
                                 # user, 2026-12-02: "the first tree need not be complete, only a start with few wrong
                                 # lines for the node MIQP; use lines with at least 3 votes"). 98% of the pool lines that
                                 # cross a true line have 1-2 votes (diagnostics/vote_calibration.py). With the load
                                 # the votes count meter groupings, before with_load (anchored.py: no load only).
    first_seconds: float = 0.    # line 3's tree MIQP limit (0: the round solves' limit)
    until_stable: bool = False   # True: the rounds stop as soon as one leaves the tree unchanged (at most `rounds`); the
                                 # convergence rule of Lemma 3 needs proved solves, which never came at 52-74 meters
    select_loop: bool = False    # True (the user, 2026-12-02): a pass is line generation, then the tree MIQP over the
                                 # pass's starting lines and the lines it added (a selection: which old lines still pay
                                 # beside the new ones), then the swaps; no re-solve over the whole pool (it returned its
                                 # start in every traced run)
    loop_prune: bool = False     # True: each pass ends with the one-meter polish and prune, so the stable tree is also
                                 # stable under leaf moves (meters and the load) and removals
    first_extra: float = 0.      # line 3 only: each pool line pays this much more (H units) in the first solve, less
    vote_credit: float = 0.      # this much per builder tree that holds it (never below the normal price); the later
                                 # steps price lines as before (2026-12-02, the user: "raise beta in the first tree
                                 # MIQP to build fewer lines, and a -vote term so lines more builders hold come first").
                                 # A line crossing a true line can pay the normal price with part of that line's
                                 # evidence and then block it at its node (first_step_check.py: 11 of 21 cabinet
                                 # lines blocked on seed 81). No load only.
    wide_node_greedy: bool = False  # True: a greedy union search (search.greedy_union: best pair, then one-child
                                 # moves) in place of the node MIQP at wide nodes, in pricing and swaps; the baseline
                                 # arm that shows what exactness adds. False: the method.
    node_warm: bool = False      # True: each node MIQP in pricing starts from the greedy union (search.greedy_union),
                                 # so it never returns a worse union than the greedy search. False: cold start.
    pair_swap: bool = False      # True (2026-12-03, the user): when a pass leaves the tree unchanged, try the pair swap
                                 # (search.pair_swap: one line out, up to two disjoint lines in at its parent, one node
                                 # MIQP); if it lowers H, the passes go on. It escapes a compromise across two sibling
                                 # lines that pay more together, which no one-line or one-meter move can
    node_threads: int = 1        # Gurobi threads per node MIQP (search.THREADS); 1 when evaluations run side by side
    cert_seconds: float = 0.     # the certificate's node flip test limit in main_cases.one (0: its label_seconds). The
                                 # user (2026-12-03): give the node MIQP time to converge, above all on the hard cases;
                                 # Gurobi stops as soon as it proves the optimum, so a long limit only binds there
    select: bool = True          # False (ablation, 2026-12-02): line generation's lines stay without the selection (the
                                 # tree MIQP over the pass's lines and the added ones)
    end_steps: bool = True       # False (ablation): main_cases.one skips the end steps (root swap, polish, prune)
    decided_step: bool = True    # False (ablation): main_cases.one skips the decided step; since 2026-12-11 (XSF) the
                                 # probing day's Algorithm 1 too (node_probe2.refit, probe_cert.head), so no attached
                                 # questions (they are the lines the decided step drops)
    prune_gamma: float = .5      # the wide-node price in prune (main_cases.prune's gamma), in Algorithm 1's end steps,
                                 # S2's passes and the probing day's end (2026-12-11, XSF: 0; until then always 0.5,
                                 # so XS and X0 of phases J and K kept the price in prune)
    node_pairs: bool = False     # True (2026-12-02, M2p_1): line generation at a wide node also solves for the best two
                                 # sibling lines at once (search.node_miqp_multi), each at its price; the pair is added
                                 # when it gains more than every single line. Two cabinets side by side pay more together,
                                 # and their best single line can be a compromise across both that blocks both.
    root_gamma: float = .5       # the wide-node price of the line the end steps' root swap ADDS at a root wider than K
                                 # (node_ladder.final_tree; until 2026-12-13 fixed at node_ladder.GAMMA = 0.5 for every
                                 # arm, so XS, XSF and X0F kept it). 0 only in XDP (phase N: the price off everywhere)
    # Phase O (2026-12-14, the user: "investigate whether XD can be simplified further"): the end steps' root swap and
    # prune each as a setting, apart for the two places they run. A NEWLY IDENTIFIED tree is finished after the search
    # (main_cases.one; node_probe2.refit's new tree: a rung's start and the tree a probing day's end identifies; the
    # head's log). The PREVIOUS LEADER is refined on the updated data at a probing day's end (node_probe2.refit with
    # prev, KEEP_BETTER) and kept when the new tree does not beat it by m. True everywhere reproduces XD (the tag's
    # code path); none of these is read before the search ends, so arms that differ in them alone share one search.
    root_swap: bool = True       # False: a new tree's end steps skip the root swap (the polish alone)
    end_prune: bool = True       # False: a new tree's end steps skip prune
    prev_root_swap: bool = True  # False: the previous leader's refinement skips the root swap (the polish at m alone)
    prev_prune: bool = True      # False: the previous leader's refinement skips prune
    # Phase P (2026-12-16, the user: "Use B (margin 0)", after the day-end rule study on seeds 81-86): the day's end
    # weighs the refined previous leader against the new tree with margin 0, apart from the two other uses of m (the
    # hourly leader switching of Algorithm 2 and the certificates keep m). True reproduces every earlier arm.
    prev_margin: bool = True     # False: the new tree replaces the previous leader when its H is lower at all (a tie
                                 # keeps the leader); True: only when lower by node_probe2.KEEP_MARGIN (m)
    # Phase R (2026-12-16, the user: "move Polish into Algorithm 1's main loop. Execute it after line swaps and before
    # the convergence check. Remove the final out-of-loop Polish"): a development variant of VAL0, not the method.
    # False / True reproduce VAL0 (the fourth freeze).
    loop_polish: bool = False    # True: each pass ends with the one-meter polish (moves gaining more than 1e-3), after
                                 # the swaps and before the stability check (loop_prune's polish without its prune)
    end_polish: bool = True      # False: a new tree's end steps skip the polish (node_probe2.end_margin: no move taken)
    # Phase S (2026-12-17, the user: "execute the Tree MIQP Re-selection exactly once in every refinement pass,
    # immediately after Line Generation and before Line Swaps, regardless of whether any new line has been generated")
    reselect_every: bool = False  # True: price()'s re-selection runs in every pass, over the pass's own lines when line
                                  # generation added none (a line the swaps or the polish made redundant can go)
    # WG and WS (2026-12-18, the user: "test whether moving the node-price penalty from candidate generation to
    # Re-selection improves the balance between structural discovery and false-line suppression"; registered in the
    # notes, c857b2e). "" (every arm until then): node_gamma's price is charged in line generation where node_price_from
    # says. "gen" (WG) / "start" (WS): line generation by W0's rule (no price), and the Re-selection charges every line it
    # newly selects node_gamma ln(2^c - c - 2) where node_price_from says, c the width of the line's parent node at the
    # scan that generated it ("gen") or in the pass-start tree T_k ("start"); the pass keeps T_k unless the penalised
    # selection is strictly lower (price_select)
    select_price: str = ""


END_ONLY = ("root_swap", "end_prune", "prev_root_swap", "prev_prune", "prev_margin",  # read only after the search
            "end_polish")


# ------------------------------------------------------------------ the load as a leaf
def with_load(groupings, n):
    """Every meter grouping as a line without and with the load (leaf n); the load beside each meter ({i, n}); and
    all meters without the load (the load at the PCC)."""
    out = [tuple(range(n))]
    for M in groupings:
        out += [tuple(M), (*M, n)]
    out += [(i, n) for i in range(n)]
    return lines_of(out, n+1)


def load_options(meter_tree, n):
    """The admissible places of the load in a meter tree: below one of its lines, below the trunk, or at the PCC
    (beside the trunk). Returns [(place, lines over n + 1 leaves)]."""
    options = []
    for D in [*meter_tree, None]:
        options.append((D, lines_of([(*C, n) if D is not None and set(D) <= set(C) else C for C in meter_tree], n+1)))
    options.append(("pcc", lines_of([*meter_tree, tuple(range(n))], n+1)))
    return options


def place_load(model, meter_tree):
    """The best of load_options by crit: (lines, crit)."""
    options = load_options(meter_tree, model.n)
    fit = Fitter(model, [C for _, o in options for C in o])
    return min(((o, fit.crit(o)) for _, o in options), key=lambda x: x[1])


# ------------------------------------------------------------------ the searches
def solve(model, pool, starts, seconds, st, require=(), extra=None):
    """Lines 3 and 6: a first pass of local search from the empty tree and every start; the best of them searched to
    convergence (no single removal or swap of a pool line lowers the score); the tree MIQP started from it and
    tightened at its level; the MIQP's tree, when better, searched to convergence too. The MIQP's claims are checked:
    a bound above the converged tree's score, or an "optimum" that the local search still improves, is a numerical
    failure (status NUMERIC, no bound). Every tree keeps a line of each `require` group. Returns (lines, info);
    info["bound"] is the MIQP's lower bound over this pool, None when there is none to trust.
    extra: line -> price on top of alpha (crit units, >= 0), in the local search and the tree MIQP alike."""
    lines = lines_of(pool, model.leaves)
    fitter, crosses = Fitter(model, lines, extra), crossing_map(lines)
    ok = lambda S: all(any(C in S for C in group) for group in require)
    per = st.start_seconds*(1 if model.n <= st.large_n else 2)
    tried, stopped, t0 = [], 0, time.perf_counter()
    for s in [frozenset(), *starts]:          # phase N (logging only): how many starts' searches hit their limit
        if ok(s):
            deadline = time.perf_counter()+per
            tried.append(local_search(fitter, crosses, s, deadline, require))
            stopped += time.perf_counter() >= deadline
    solvelog.note("local", 9 if stopped else 2, len(tried), time.perf_counter()-t0, stopped=stopped)
    chosen, value = local_search(fitter, crosses, min(tried, key=lambda x: x[1])[0], math.inf, require)
    warm_tree, warm_crit = lines_of(chosen, model.leaves), value
    r = tree_miqp(model, lines, seconds, require=require, seed=st.seed, warm=chosen, known=value,
                  tighten_at=value if st.tighten else None, extra=extra)
    status, bound = r["status"], r["bound"]
    solver_tree, solver_crit = None, None
    if r["family"] is not None:
        found = frozenset(lines_of(r["family"], model.leaves))
        found_value = fitter.crit(found)
        solver_tree, solver_crit = lines_of(found, model.leaves), found_value
        if found_value < value:
            chosen, value = local_search(fitter, crosses, found, math.inf, require)
            if status == gp.GRB.OPTIMAL and value < found_value-1e-4*abs(found_value):
                status, bound = gp.GRB.NUMERIC, None       # the claimed optimum is improved by one move
    if bound is not None and bound > value+1e-5*(1.+abs(value)):
        status, bound = gp.GRB.NUMERIC, None
    if bound is not None:
        bound = min(bound, value)
    # Tree MIQP uses a relative gap of 1e-4 and an absolute gap of 1e-7 (crit units).
    tolerance = max(1e-7, 1e-4*abs(value))
    closed = status in (gp.GRB.OPTIMAL, gp.GRB.TIME_LIMIT) and bound is not None and value-bound <= tolerance
    tree = lines_of(chosen, model.leaves)
    return tree, dict(status=status, miqp_seconds=r["seconds"], pool=len(lines), tree=tree, crit=value, bound=bound,
                      warm_tree=warm_tree, warm_crit=warm_crit, solver_tree=solver_tree, solver_crit=solver_crit,
                      gap_tolerance=tolerance, gap_closed=closed,
                      domain=dict(lines=lines, require=require))


def price(model, tree, universe, require, seconds, st):
    """Line 7: add the best paying line while one exists (at most st.repairs); after additions, solve again over the
    universe and the new lines and keep the better tree (the score never rises). Returns (tree, info); info is the last
    scan's, and its "certified" holds only when the solve kept the scanned tree (2026-12-02: the scan that followed a
    changed tree only filled this record, and the next pass scans again, so it is gone)."""
    if st.select_price:                     # WG and WS (2026-12-18): the node price in the Re-selection
        return price_select(model, tree, universe, require, seconds, st)
    if not st.node_refinement:
        return tree, dict(disabled=True, certified=False, added=[], still_paying=None, re_solve=None,
                          enumerated=0, by_miqp=0, evaluated=0, unproved=0, wide_nodes=[])
    added, re_solve = [], None
    scan = lambda T: best_addition(model, T, st.K, st.node_seconds, wide_node_miqp=st.wide_node_miqp,
                                   node_gamma=st.node_gamma, wide_greedy=st.wide_node_greedy, node_warm=st.node_warm,
                                   node_pairs=st.node_pairs, price_from=st.node_price_from)
    with solvelog.stage("generation"):
        best, info = scan(tree)
        scans = [info]
        while best is not None and len(added) < st.repairs:
            new = [best]+([info["pair"]] if info.get("pair") else [])    # a pair of sibling lines (Settings.node_pairs)
            tree = lines_of([*tree, *new], model.leaves)
            added += new
            best, info = scan(tree)
            scans.append(info)
    removed = []
    if (added or st.reselect_every) and st.select:      # phase S: reselect_every, also when nothing was added (over
        t1 = time.perf_counter()                        # the pass's own lines: a line made redundant can go)
        with solvelog.stage("reselect"):
            again, re_solve = solve(model, [*universe, *tree], [frozenset(tree)], seconds, st, require)
        re_solve["seconds"] = time.perf_counter()-t1
        fit = Fitter(model, [*again, *tree])
        if fit.crit(again) < fit.crit(tree)-1e-12:
            removed = [list(C) for C in tree if C not in set(again)]
            tree, best = again, None
            info = dict(info, certified=False)          # the scan was of the tree before the selection
    return tree, dict(info, scans=scans, added=[list(C) for C in added], still_paying=None if best is None else list(best),
                      re_solve=re_solve, reselect_removed=removed)


def parent_width(model, tree, C):
    """The number of children of line C's parent node in `tree` (C laminar with the tree's lines and not one of them):
    the parent is the smallest support of the tree with its basis that strictly holds C (the root at most); its
    children are search.best_addition's kids of that node (sets.children)."""
    leaves = model.leaves
    family = canonical([*basis(leaves), *lines_of(tree, leaves)])
    parent = min((v for v in family if set(C) < set(v)), key=len)
    return len(children(family, leaves)[parent])


def price_select(model, tree, universe, require, seconds, st):
    """WG and WS (2026-12-18; registered in the notes, c857b2e): price() with the node price moved from line generation
    to the Re-selection. T_k = `tree`, the pass-start tree (passes() calls price with universe = T_k). Line generation
    adds the best line while one lowers H at all (W0's rule: the scan's gamma 0; at most st.repairs lines), A_k. The
    Re-selection solves min over the laminar T in P_k = T_k + A_k of H(T) + the sum of w_C over C in T and not in T_k,
    w_C = node_price(c_C) where node_price_from charges it (c >= 3 in W2's rule, so w_C >= 0.5 ln 3 H), c_C the width
    of C's parent at the scan that generated it (select_price "gen", WG) or in T_k ("start", WS); the prices are fixed in
    the solve (solve's extra), its starts are T_k and T_k + A_k. The result replaces T_k only when its penalised value
    is lower than H(T_k) by more than 1e-12 (crit); otherwise the pass keeps T_k. An accepted tree therefore has a lower
    H than T_k. Returns (tree, info) as price(), with info["priced_select"] the record of the prices and the decision."""
    if st.select_price not in ("gen", "start"):
        raise ValueError(f"select_price must be '', 'gen' or 'start', not {st.select_price!r}")
    if not (st.select_loop and st.select and st.node_refinement):
        raise ValueError("select_price needs the revised Algorithm 1 with line generation and the Re-selection on "
                         "(select_loop, select, node_refinement); without them no price would be charged")
    leaves = model.leaves
    start = lines_of(tree, leaves)                                  # T_k
    if set(lines_of(universe, leaves)) != set(start):
        raise ValueError("select_price: the Re-selection's pool must be the pass-start tree and its new lines "
                         "(universe = T_k, as passes() calls price)")
    priced = (lambda c: c >= st.node_price_from) if st.node_price_from else (lambda c: c > st.K)
    half = model.N/2
    added, c_gen, raw_h = [], {}, {}
    scan = lambda T: best_addition(model, T, st.K, st.node_seconds, wide_node_miqp=st.wide_node_miqp, node_gamma=0.,
                                   wide_greedy=st.wide_node_greedy, node_warm=st.node_warm, node_pairs=st.node_pairs,
                                   price_from=st.node_price_from)
    with solvelog.stage("generation"):
        best, info = scan(start)
        scans = [info]
        current = start
        while best is not None and len(added) < st.repairs:
            new = [best]+([info["pair"]] if info.get("pair") else [])    # a pair of sibling lines (Settings.node_pairs)
            for C in new:
                key = lines_of([C], leaves)[0]
                c_gen[key] = parent_width(model, current, key)              # its node's width at this scan
                raw_h[key] = info.get("best_raw_h") if C is best else None
            current = lines_of([*current, *new], leaves)
            added += [lines_of([C], leaves)[0] for C in new]
            best, info = scan(current)
            scans.append(info)
    c_start = {C: parent_width(model, start, C) for C in added}     # its node's width in T_k
    width = c_gen if st.select_price == "gen" else c_start
    other = c_start if st.select_price == "gen" else c_gen         # the other rule's widths (logging only)
    w = lambda c: node_price(model, c, st.node_gamma) if priced(c) else 0.     # crit units
    extra = {C: w(width[C]) for C in added}
    generated = current
    final, re_solve, removed = start, None, []
    record = dict(rule=st.select_price, gamma=st.node_gamma,
                  lines=[dict(line=list(C), c_gen=c_gen[C], c_start=c_start[C], w_gen_h=round(w(c_gen[C])*half, 4),
                              w_start_h=round(w(c_start[C])*half, 4), charged_h=round(extra[C]*half, 4),
                              raw_h=raw_h[C]) for C in added],
                  H_start=_H(model, start), H_generated=_H(model, generated),
                  widths_differ=any(c_gen[C] != c_start[C] for C in added),
                  cap_reached=len(added) >= st.repairs and best is not None)   # the last scan still had a line
    if added or st.reselect_every:          # the Re-selection (with reselect_every also when nothing was added)
        t1 = time.perf_counter()
        with solvelog.stage("reselect"):
            again, re_solve = solve(model, [*start, *generated], list(dict.fromkeys([frozenset(start), frozenset(generated)])),
                                    seconds, st, require, extra=extra)
        re_solve["seconds"] = time.perf_counter()-t1
        re_solve["penalised"] = any(v > 0 for v in extra.values())  # its crit and bound include the new lines' prices
        again = lines_of(again, leaves)
        fit = Fitter(model, [*start, *generated, *again], extra)
        pen_again, pen_start = fit.crit(again), fit.crit(start)      # no line of T_k is charged: pen(T_k) = H(T_k)
        if pen_again < pen_start-1e-12:
            final = again
        # logging only: the selection's tree (also when T_k is kept), and the generated and selected trees under the
        # other rule's prices (a pass whose decision the other rule might change; its own optimum needs its own solve)
        alt = Fitter(model, [*start, *generated, *again], {C: w(other[C]) for C in added})
        record.update(pen_selected_h=round(pen_again*half, 4), H_selected=_H(model, again),
                      pen_generated_h=round(fit.crit(generated)*half, 4), status=re_solve.get("status"),
                      penalised=re_solve["penalised"],
                      selection_new=[list(C) for C in again if C not in set(start)],
                      selection_dropped=[list(C) for C in start if C not in set(again)],
                      other_pen_selected_h=round(alt.crit(again)*half, 4),
                      other_pen_generated_h=round(alt.crit(generated)*half, 4),
                      other_accepts_selected=bool(alt.crit(again) < pen_start-1e-12))
    else:
        final = generated                  # nothing added and no Re-selection: T_k itself
    kept = set(final)
    removed = [list(C) for C in generated if C not in kept]
    record.update(kept_start=kept == set(start) and set(generated) != set(start),
                  selected_new=[list(C) for C in added if C in kept],
                  rejected_new=[list(C) for C in added if C not in kept],
                  dropped_old=[list(C) for C in start if C not in kept],
                  charged_h=round(sum(extra[C] for C in added if C in kept)*half, 4))
    if kept != set(generated):              # the last scan was of the generated tree, which the pass did not keep
        best = None
        info = dict(info, certified=False)
    return final, dict(info, scans=scans, added=[list(C) for C in added], still_paying=None if best is None else list(best),
                       re_solve=re_solve, reselect_removed=removed, priced_select=record)


def swaps(model, tree, require, st):
    """Line swaps at their own nodes (search.node_swap), pass after pass until none lowers the score or swap_passes
    passes were made; the anchors stay. Returns (tree, info) with every swap made and the last pass's unresolved ones."""
    made, passes = [], 0
    keep = [C for group in require for C in group]
    for passes in range(1, st.swap_passes+1):
        tree, info = node_swap(model, tree, st.K, st.node_seconds, wide_node_miqp=st.wide_node_miqp, keep=keep,
                               wide_greedy=st.wide_node_greedy)
        made += info["swaps"]
        if not info["swaps"]:
            break
    return tree, dict(swaps=made, passes=passes, enumerated=info["enumerated"], by_miqp=info["by_miqp"],
                      skipped=info["skipped"], unresolved=info["unresolved"])


def evidence(model, tree, pool, seconds, st):
    """Line 12, eq. (12): the load's evidence D = min H0 - min H (half-BIC units), with L0 - U1 <= D <= U0 - L1 over
    the pools searched. H0 is the no-load model (same data, same sigma2, u = 0), solved over the meter groupings of
    the pool; H is the load model, solved again over the whole pool from the tree. [L, U]: the MIQP's bound and the best
    tree found (the tree itself, when it is better)."""
    half = model.N/2
    off = model.without_load()
    meter_tree = canonical(g for g in (grouping(C, model.n) for C in tree) if g)
    meter_pool = [g for g in (grouping(C, model.n) for C in pool) if g]
    tree0, info0 = solve(off, meter_pool, [frozenset(meter_tree)], seconds, st)
    _, info1 = solve(model, pool, [frozenset(tree)], seconds, st)
    U0 = min(info0["crit"], Fitter(off, meter_tree).crit(meter_tree))
    U1 = min(info1["crit"], Fitter(model, tree).crit(tree))
    L0, L1 = info0["bound"], info1["bound"]
    return dict(estimate=half*(U0-U1), lower=None if L0 is None else half*(L0-U1),
                upper=None if L1 is None else half*(U0-L1), no_load_tree=[list(C) for C in tree0],
                status=(info0["status"], info1["status"]))


# ------------------------------------------------------------------ Algorithm 1
def identify(P, Q, Y, V0sq, Ppcc=None, Qpcc=None, st=Settings(), log=None, *, paired_first=None):
    """Algorithm 1 on all slots of one feeder (P, Q, Y = V0^2 - V^2: T x n; V0sq: T; Ppcc, Qpcc: T or None).

    With Settings.select_loop, the revised Algorithm 1 (arms S, SL, S2): the gate, the model, the builders and their
    votes, the pool, the first tree (solve), then the passes (passes). Without it, the earlier Algorithm 1 with labels
    and anchors (anchored.identify_anchored: arms B, L, D, N, P), which this function hands over to.
    Returns dict(gate, tree (meter groupings), lines and pool (over all leaves), first, anchors, labels, rounds, stop,
    scope, model, settings, timing) and, with a load, dict(path, places, evidence) as well. The revised Algorithm 1 has
    no labels, anchors or scope (empty, None)."""
    if not st.select_loop:
        from .anchored import identify_anchored     # arm D's code (the standalone code, which runs S and S2, has none)
        return identify_anchored(P, Q, Y, V0sq, Ppcc, Qpcc, st, log, paired_first=paired_first)
    if st.labels or st.first_extra > 0. or paired_first is not None:
        raise ValueError("the revised Algorithm 1 (select_loop) has no labels, first-solve price or shared first solve")
    say = log or (lambda *_: None)
    started = time.perf_counter()
    model, gate, pool, tree, first, timing = first_tree(P, Q, Y, V0sq, Ppcc, Qpcc, st, say)    # lines 1-6
    n, load = model.n, gate["load"]
    seconds = st.short_seconds if n <= st.large_n else st.long_seconds
    tree, pool, rounds, stop = passes(model, tree, pool, st, say)            # lines 7-14
    meter_tree = canonical(g for g in (grouping(C, n) for C in tree) if g)
    out = dict(gate=gate, tree=meter_tree, lines=tree, pool=pool, first=first, anchors=(), rounds=rounds, stop=stop,
               scope=None, labels=[],
               model=dict(sigma2=model.sigma2, alpha=model.alpha, gamma=model.gamma, p_s=model.p_s, N=model.N,
                          crit=Fitter(model, tree).crit(tree)), settings=asdict(st))
    if load:                                                                 # with a load: its path, places, evidence
        out["places"] = [(gap, str(D)) for gap, D, _ in place_costs(model, meter_tree)]
        out["path"] = [list(tuple(i for i in C if i < n)) for C in sorted(tree, key=len, reverse=True) if n in C]
        if st.evidence:
            with solvelog.stage("evidence"):
                out["evidence"] = evidence(model, tree, pool, seconds, st)
    timing["total"] = time.perf_counter()-started
    out["timing"] = timing
    return out


def first_tree(P, Q, Y, V0sq, Ppcc=None, Qpcc=None, st=Settings(), say=lambda *_: None):
    """Lines 1-6 of the revised Algorithm 1: the gate, the model, the builders and their votes, the pool and the first
    tree (solve). identify runs the passes on it; phase S (2026-12-17) also starts them from a second tree on the same
    model (the dual initialisation at a probing day's end). Returns (model, gate, pool, tree, first, timing)."""
    started = time.perf_counter()
    _search.THREADS = st.node_threads
    P, Q, Y, V0sq = (np.asarray(a, float) for a in (P, Q, Y, V0sq))
    n = P.shape[1]
    u, gate = None, dict(share=None, threshold=st.gate, load=False)
    if Ppcc is not None:                                                     # line 1: the gate
        u = balance(P, Q, Y, V0sq, np.asarray(Ppcc, float), np.asarray(Qpcc, float))
        gate.update(share=load_share(P, u), load=abs(load_share(P, u)) >= st.gate)
        if not gate["load"]:
            u = None
    say(f"  gate: share {gate['share']}, load modelled: {gate['load']}")
    model = Model(P, Q, Y, V0sq, u, st.lam, p_s=st.p_s)                     # line 2
    load = u is not None
    seconds = st.short_seconds if n <= st.large_n else st.long_seconds
    timing = dict(model=time.perf_counter()-started)

    t0 = time.perf_counter()
    trees = builder_trees(P, Q, Y, V0sq, u)                                  # line 3
    groupings = canonical(C for t in trees for C in t)
    if st.first_votes > 1:                  # line 4: the vote pool (on the meter groupings; with the load, before with_load)
        votes = Counter(C for t in trees for C in set(canonical(t)))
        groupings = canonical(C for C in groupings if votes[C] >= st.first_votes)
    if load:
        pool = with_load(groupings, n)
        starts = [frozenset(place_load(model, t)[0]) for t in trees]
    else:
        pool, starts = groupings, [frozenset(t) for t in trees]

    timing["builders"] = time.perf_counter()-t0
    t0 = time.perf_counter()
    with solvelog.stage("first_tree"):
        tree, first = solve(model, pool, list(dict.fromkeys(starts)), st.first_seconds or seconds, st)   # lines 5-6
    timing["first_tree"] = time.perf_counter()-t0
    say(f"  first tree: {len(tree)} lines over {first['pool']} candidates, MIQP status {first['status']}")
    return model, gate, pool, tree, first, timing


def _H(model, tree):
    """H of a tree (half-BIC units, node_study.score) for the passes' log; None for a test double without N."""
    N = getattr(model, "N", None)
    if N is None:
        return None
    T = lines_of(tree, model.leaves)
    return round(float(Fitter(model, T).crit(T))*N/2, 4)


def pass_log(x):
    """W0-W2 (2026-12-17, logging only): one pass's record for the rows. H at its stages (start; after generation and
    the selection; after the swaps; after the polish), its trees at those stages, the lines added and the lines the
    selection removed, the swaps (gains in crit units) and polish moves, and every generation scan (the accepted line
    with its raw gain and price in H, the best union before any price, and search.best_addition's node_gains)."""
    p = x.get("price") or {}
    return dict(H=x.get("H"), trees=x.get("trees"), added=p.get("added", []), removed=p.get("reselect_removed", []),
                reselect=(p.get("re_solve") or {}).get("status"),
                swaps=[{k: s.get(k) for k in ("old", "new", "gain", "children")}
                       for s in (x.get("swap") or {}).get("swaps", [])],
                swaps_unresolved=(x.get("swap") or {}).get("unresolved", []),      # not ruled out by the solver's bounds
                polish_moves=x.get("polish_moves"),
                scans=[dict(best=s.get("best"), raw_h=s.get("best_raw_h"), price_h=s.get("best_price_h"),
                            raw_best=s.get("raw_best"), nodes=s.get("node_gains", []))
                       for s in p.get("scans", [])],
                **({"priced": p["priced_select"]} if p.get("priced_select") else {}))    # WG and WS only


def passes(model, tree, pool, st, say=lambda *_: None):
    """Lines 7-14 of the revised Algorithm 1: at most st.rounds passes. A pass is line generation and the selection
    (price, over the pass's starting lines and the lines it added), the swaps (Settings.node_swap), and with
    Settings.loop_prune (S2) the one-meter polish and prune; with until_stable, a pass that leaves the tree unchanged
    ends them. Returns (tree, the pool with every line added, the passes' records, the stop reason)."""
    seconds = st.short_seconds if model.n <= st.large_n else st.long_seconds
    rounds, stop = [], "round limit"
    for rnd in range(st.rounds):
        solvelog.set_pass(rnd)                  # phase N: the pass of every solve logged in it (logging only)
        t0 = time.perf_counter()
        round_start, start_lines = set(canonical(tree)), lines_of(tree, model.leaves)
        record, snap = dict(round=rnd), {"start": [list(C) for C in start_lines]}   # start: phase N, for the rows
        hs = {"start": _H(model, tree)}         # W0-W2 (logging only): H at each stage of the pass
        tree, pinfo = price(model, tree, start_lines, [], seconds, st)       # generation, then the selection
        snap["price"] = [list(C) for C in tree]
        hs["price"] = _H(model, tree)
        t1 = time.perf_counter()
        sel = (pinfo.get("re_solve") or {}).get("seconds", 0.)
        times = dict(generation=t1-t0-sel, selection=sel)                     # where the pass's time goes
        if st.node_swap:
            with solvelog.stage("swap"):
                tree, record["swap"] = swaps(model, tree, [], st)
            snap["swap"] = [list(C) for C in tree]
            hs["swap"] = _H(model, tree)
        times["swap"] = time.perf_counter()-t1
        t1 = time.perf_counter()
        if st.loop_prune:                                               # S2 (with the load too: leaf moves)
            from ptid.runs.main_cases import prune
            from ptid.runs.node_probe2 import polish
            T, moves = polish(model, canonical(tree), model.n)
            T, removed = prune(model, T, gamma=st.prune_gamma)
            tree = lines_of(T, model.leaves)
            record.update(polish=len(moves), pruned=[list(C) for C in removed])
            snap["prune"] = [list(C) for C in tree]
        elif st.loop_polish:                                            # phase R: the polish alone, in the loop
            from ptid.runs.node_probe2 import polish, score as score_of
            h0 = score_of(model, tree)
            T, moves = polish(model, canonical(tree), model.n)
            tree = lines_of(T, model.leaves)
            record.update(polish=len(moves), polish_gain=round(h0-score_of(model, tree), 3),
                          polish_moves=[dict(m, gain=round(m["gain"], 3)) for m in moves])
            snap["polish"] = [list(C) for C in tree]
            hs["polish"] = _H(model, tree)
        times["polish_prune"] = time.perf_counter()-t1
        record["times"] = times
        record["H"] = hs
        pool = lines_of([*pool, *pinfo["added"], *tree], model.leaves)
        record.update(trees=snap, universe={}, solve=pinfo["re_solve"] or dict(gap_closed=False, status=None),
                      price=pinfo, search_seconds=time.perf_counter()-t0)
        say(f"  pass {rnd}: +{len(pinfo['added'])} lines, {len(record.get('swap', {}).get('swaps', []))} swaps, "
            f"{record['search_seconds']:.0f} s")
        rounds.append(record)
        if st.until_stable and set(canonical(tree)) == round_start:
            if st.pair_swap:                    # stable under one-line moves: one line out, up to two in
                t1 = time.perf_counter()
                with solvelog.stage("pair_swap"):
                    tree, record["pair_swap"] = pair_swap(model, tree, st.K, st.node_seconds, node_gamma=st.node_gamma)
                record["pair_swap"]["seconds"] = round(time.perf_counter()-t1, 1)
                record["times"]["pair_swap"] = time.perf_counter()-t1
                if record["pair_swap"]["swap"]:
                    s = record["pair_swap"]["swap"]
                    say(f"  pair swap: a {len(s['old'])}-leaf line out, {[len(C) for C in s['new']]} in")
                    pool = lines_of([*pool, *tree], model.leaves)
                    continue
            stop = "stable: a pass left the tree unchanged"
            break
    solvelog.set_pass(None)
    say(f"  stop: {stop}")
    return tree, pool, rounds, stop


def place_costs(model, meter_tree):
    """Line 12: every place of the load in the tree, [(gap to the best in half-BIC units, place, lines)], best first."""
    options = load_options(meter_tree, model.n)
    fit = Fitter(model, [C for _, o in options for C in o])
    costs = sorted((fit.crit(o), str(D), o) for D, o in options)
    return [(model.N/2*(c-costs[0][0]), D, o) for c, D, o in costs]
