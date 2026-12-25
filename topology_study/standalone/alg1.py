"""Algorithm 1 of PROP, the proposed method: topology identification with the node MIQP.

Each block below is one line of Algorithm 1 in algorithms.tex (the tags "Alg. 1, line k"); the components are the
study's code in topo/ (CORRESPONDENCE.md maps every line to its function and file). With an unmetered load (the
gate) the same lines run with the load as leaf n of every tree (UNMETERED_LOAD.md has the mathematics).

PROP (the user, 2026-12-19; the study's arm WGT): the pool keeps the lines held by at least 3 of the nine builders'
trees; the first tree MIQP gets 3600 s. Then passes, until a pass leaves the tree unchanged (at most 8):
  - line generation: the best union that lowers H at all, without a price (all unions up to K = 9 children, the node
    MIQP beyond, 3600 s each), at most 10 lines;
  - the Re-selection, in every pass: the tree MIQP over the pass's starting lines and the added ones (60 s) charges
    each added line it selects the node price gamma ln(2^c - c - 2), gamma = 0.5, c the width of the line's parent
    node when the line was generated, at c >= 3; its tree replaces the pass's starting tree only when its penalised
    value is lower than that tree's H;
  - the swaps; the polish (single-leaf moves gaining more than 1e-3).
No end step follows the loop, then the certificate. Gurobi stops a solve when it proves the optimum, so the 3600 s
limits bind only on hard solves. Until 2026-12-19 the standalone ran VAL0 (the fourth freeze, 2026-12-16), whose line
generation charged the price at nodes wider than K, whose Re-selection ran only after an addition, and which polished
once after the loop.

Run one case:  python run_case.py --layout M2p --draw 0 --seed 81
"""
from __future__ import annotations

import time
from collections import Counter
from dataclasses import replace

from topo.method import search, solvelog
from topo.method.builders import builder_trees
from topo.method.identify import Settings, evidence, place_load, price_select, solve, swaps, with_load
from topo.method.model import Model, balance, load_share
from topo.method.sets import canonical, lines_of
from topo.runs.node_probe2 import certify, end_margin, finish, load_place, meter_lines, off_root, polish
from topo.runs.node_study import M, score
from topo.runs.probe_cert import cabinet_lines

# PROP's settings, where they differ from identify.Settings' defaults. In the study they are the arm "WGT"
# (main_cases.arm_settings(limits("mid"))["WGT"]; check_equivalence.py compares them field by field); make_topo.py folds
# their on/off settings into topo/. WGT = WG with node_seconds and first_seconds 3600; WG = W2 with select_price "gen";
# W2 = VLPE with node_price_from 3; VLPE = VLP with reselect_every; VLP = VAL0 with loop_polish and no end polish. The
# last five are the end steps of VAL0's family, all off: no decided step, no root swap or prune for a new tree, and the
# previous leader's refinement at a probing day's end (which PROP's day does not run: its end is DUAL, alg2.py)
PROPOSED = dict(first_votes=3, first_seconds=3600., rounds=8, until_stable=True, select_loop=True, labels=False,
                evidence=False, node_gamma=.5, node_price_from=3, select_price="gen", reselect_every=True,
                loop_polish=True, end_polish=False, node_swap=True, node_warm=True, node_seconds=3600.,
                short_seconds=60, long_seconds=60, flip_seconds=30, start_seconds=5, decided_step=False,
                root_swap=False, end_prune=False, prev_root_swap=False, prev_prune=False, prev_margin=False)


def settings():
    """PROP's settings: 3600 s per node MIQP and for the first tree MIQP, 60 s per Re-selection."""
    return replace(Settings(), **PROPOSED)


def first_tree(data, st=None):
    """Alg. 1, lines 1-6 on the readings `data` (dict P, Q, Y = V0^2 - V^2: hours x meters; V0sq; Ppcc, Qpcc): the
    gate, the model, the builders, the pool and the first tree. Returns dict(model, load, share, pool, tree, first,
    seconds), the tree's lines over the model's leaves."""
    st = st or settings()
    search.THREADS = st.node_threads                  # Gurobi threads per node MIQP (1), as identify.first_tree sets it
    P, Q, Y, V0sq = data["P"], data["Q"], data["Y"], data["V0sq"]
    n = P.shape[1]
    # Alg. 1, line 1: the gate: u = PCC power - the meters' power - losses (model.balance); the unmetered load is
    # modelled, as leaf n, when its mean is at least 1% of the metered mean power in size (negative: generation)
    u = balance(P, Q, Y, V0sq, data["Ppcc"], data["Qpcc"])
    share = load_share(P, u)
    load = abs(share) >= st.gate
    u = u if load else None
    # Alg. 1, line 2: the model and its score H(T) = RSS / (2 sigma^2) + beta k(T), beta = 1/2 ln[N (1 + (N - 1)
    # eta_s)] (the P2 price, folded: model.Model; eta_s from the first model.ETA_HOURS hours, all hours when None);
    # with the load, its flow u enters every line that holds leaf n, and sigma^2 comes from the saturated fit with the
    # load's terms free
    model = Model(P, Q, Y, V0sq, u, st.lam, p_s=st.p_s)
    seconds = st.short_seconds if n <= st.large_n else st.long_seconds
    # Alg. 1, line 3: the nine builders' trees (over the meters; with the load, its profiles removed first) and each
    # line's votes
    trees = builder_trees(P, Q, Y, V0sq, u)
    votes = Counter(C for t in trees for C in set(canonical(t)))
    # Alg. 1, line 4: the pool, the lines held by at least first_votes (3) builder trees; with the load, each of them
    # with and without leaf n, the load beside each meter and the trunk (identify.with_load), and as starts the
    # builder trees with the load at its best place (identify.place_load)
    pool = canonical(C for C in canonical(C for t in trees for C in t) if votes[C] >= st.first_votes)
    starts = [frozenset(t) for t in trees]
    if load:
        pool, starts = with_load(pool, n), [frozenset(place_load(model, t)[0]) for t in trees]
    # Alg. 1, lines 5-6: local search over the pool from the empty tree and each start, the best to convergence; then
    # the tree MIQP over the pool from it (first_seconds, 3600 s), the better kept (identify.solve)
    with solvelog.stage("first_tree"):
        T, first = solve(model, pool, list(dict.fromkeys(starts)), st.first_seconds or seconds, st)
    return dict(model=model, load=load, share=share, pool=pool, tree=T, first=first, seconds=seconds)


def refine(model, T, st=None, say=None):
    """Alg. 1, lines 7-14 from the tree T (lines over the model's leaves): the passes. Returns (tree, passes, stop)."""
    st = st or settings()
    say = say or (lambda *_: None)
    seconds = st.short_seconds if model.n <= st.large_n else st.long_seconds
    passes, stop = [], "round limit"
    for k in range(st.rounds):                        # Alg. 1, line 7: at most R = 8 passes
        solvelog.set_pass(k)
        Tk = set(canonical(T))                        # Alg. 1, line 8: the pass's starting tree T_k
        start_lines = lines_of(T, model.leaves)
        # Alg. 1, lines 9-11: line generation without a price (the best union that lowers H at all: all unions
        # up to K children, the node MIQP beyond; with the load among a node's children, unions may hold it; at most 10
        # lines, each with its parent's width c at generation), then the Re-selection in every pass: the tree MIQP over
        # T_k and the added lines, each added line it selects charged the node price at c (c >= 3), its tree kept only
        # when its penalised value is below H(T_k) (identify.price_select, select_price "gen")
        T, pinfo = price_select(model, T, start_lines, [], seconds, st)
        # Alg. 1, line 12: swaps (each line replaced by the best other union at its node; at most 3 sweeps)
        with solvelog.stage("swap"):
            T, sinfo = swaps(model, T, [], st)
        # Alg. 1, line 13: the polish inside the loop: single-leaf moves (a meter, or the load's place), the best first,
        # while one lowers H by more than 1e-3
        T, moves = polish(model, canonical(T), model.n)
        T = lines_of(T, model.leaves)
        sel = pinfo["re_solve"]
        record = dict(added=[list(C) for C in pinfo["added"]],
                      selection=None if sel is None else dict(status=sel["status"], gap_closed=sel["gap_closed"]),
                      priced=dict(selected=pinfo["priced_select"]["selected_new"],
                                  rejected=pinfo["priced_select"]["rejected_new"],
                                  dropped=pinfo["priced_select"]["dropped_old"]),
                      swaps=len(sinfo["swaps"]), polish=len(moves))
        passes.append(record)
        say(f"pass {k}: +{len(record['added'])} lines, {record['swaps']} swaps, {record['polish']} polish moves")
        if set(canonical(T)) == Tk:                   # Alg. 1, line 14: a pass that changes nothing ends the loop
            stop = "stable: a pass left the tree unchanged"
            break
    solvelog.set_pass(None)
    return T, passes, stop


VERIFIED_H = .01      # status 2 with logged gap <= this many H (m = 4.6)


def solver_check(log):
    """The solver check of one run (topo.method.solvelog's entries): the topology search's MIQPs (the first tree, line
    generation, the Re-selection, the swaps: solvelog.TOPOLOGY) and the certificate's, by kind (tree: the tree MIQP;
    node: a node MIQP), each proved (Gurobi status 2) or stopped (the time limit), the stopped ones' gaps in H
    (half-BIC units, the units of m = 4.6; None: no incumbent) and how many of those gaps are at least m."""
    out = {}
    for part, steps in (("topology", solvelog.TOPOLOGY), ("certificate", ("certificate",))):
        for kind in ("tree", "node"):
            xs = [x for x in log if x["step"] in steps and x["kind"] == kind]
            stopped = [x for x in xs if x["status"] != 2]
            done = [x for x in xs if x["status"] == 2]
            out[f"{part}_{kind}"] = dict(n=len(xs), proved=len(xs)-len(stopped), stopped=len(stopped),
                                         # "proved" is Gurobi's status 2: optimal within its MIPGap, not gap 0;
                                         # verified: status 2 and a logged gap at most VERIFIED_H in H
                                         verified=sum(x["gap"] is not None and x["gap"] <= VERIFIED_H for x in done),
                                         proved_gap_max_h=max((x["gap"] for x in done if x["gap"] is not None),
                                                              default=None),
                                         statuses=sorted({int(x["status"]) for x in xs}),
                                         gaps_h=[x["gap"] for x in stopped],
                                         gap_unknown=sum(x["gap"] is None for x in stopped),
                                         gap_at_least_m=sum(x["gap"] is not None and x["gap"] >= M for x in stopped))
    return out


def algorithm1(data, certificate_seconds=60., log=None):
    """Algorithm 1 on the readings `data` (dict P, Q, Y = V0^2 - V^2: hours x meters; V0sq; Ppcc, Qpcc).
    With an unmetered load (the gate of line 1) the load is leaf n of every tree: the pool holds each line with and
    without it, the node MIQP's unions may hold it, the polish moves it as it moves a meter, cabinet lines are
    certified on their meters, and the load's place is reported and certified by its own moves (UNMETERED_LOAD.md).
    Returns dict(tree (the meter groupings), lines (over n + 1 leaves with the load; else the tree), certified (cabinet
    line -> certificate), first
    (the first tree and its MIQP), passes, stop, load (None, or the load's share, path, place, place gap, evidence),
    score, solver (solver_check), seconds (all, search, certificate))."""
    say = log or (lambda *_: None)
    st = settings()
    t0 = time.perf_counter()
    solvelog.LOG.clear()                              # this run's solves (as main_cases.one empties it for each arm)
    solvelog.STAGE[:] = ["other", None]
    one = first_tree(data, st)                        # Alg. 1, lines 1-6
    model, load, pool, first = one["model"], one["load"], one["pool"], one["first"]
    n = model.n
    say(f"first tree: {len(one['tree'])} lines from {len(pool)} pool lines, MIQP status {first['status']}")
    T, passes, stop = refine(model, one["tree"], st, say)     # Alg. 1, lines 7-14
    # No end step (PROP polishes inside the loop and has no root swap, prune or decided step). main_cases.one still
    # calls finish() with PROP's end settings, no root swap (off_root) and the polish margin inf (end_margin), which
    # moves nothing: the tree in canonical order. The call stays so that the path is the study's
    T = [tuple(C) for C in finish(model, [tuple(C) for C in canonical(T)], st.node_seconds, end_margin(st),
                                  gamma=st.root_gamma, **off_root(st.root_swap))[0]]
    t1 = time.perf_counter()
    # Alg. 1, line 15: the certificate of every cabinet line, on its meters (the node flip test without the union that
    # differs only by the load, and the one-meter check, both by m)
    with solvelog.stage("certificate"):
        certified = {str(list(L)): certify(model, T, L, n, certificate_seconds) for L in cabinet_lines(T)}
    # Alg. 1, line 16 (with the load): its place: its path (the lines that hold it), the place gap (every move of the
    # load scores at least this much worse; decided at m + ln 50 = 8.5, node_probe2.PLACE_MARGIN: the place is chosen
    # among about 50 rivals) and its evidence (the no-load model against the load's, identify.evidence)
    with solvelog.stage("evidence"):
        place = None if not load else dict(share=one["share"], **load_place(model, T),
                                           evidence=evidence(model, T, lines_of([*pool, *T], model.leaves),
                                                             one["seconds"], st))
    t2 = time.perf_counter()
    return dict(tree=[list(C) for C in meter_lines(T, n)[0]], lines=[list(C) for C in canonical(T)],
                certified=certified,                  # Alg. 1, line 17: the tree, its certified lines, the load
                first=dict(tree=[list(C) for C in first["tree"]], status=first["status"], bound=first["bound"],
                           pool=len(pool)),
                passes=passes, stop=stop, load=place, score=score(model, canonical(T)),
                solver=solver_check(solvelog.LOG),
                seconds=t2-t0, seconds_search=t1-t0, seconds_certificate=t2-t1)
