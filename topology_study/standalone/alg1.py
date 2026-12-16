"""Algorithm 1: topology identification with the node MIQP, as proposed.

Each block below is one line of Algorithm 1 in algorithms.tex (the tags "Alg. 1, line k"); the components are the
study's code in topo/ (CORRESPONDENCE.md maps every line to its function and file). With an unmetered load (the
gate) the same lines run with the load as leaf n of every tree (UNMETERED_LOAD.md has the mathematics).

The pool keeps the lines held by at least 3 of the nine builders' trees; the first tree MIQP gets 900 s; then passes of
line generation (the node MIQP, 240 s each), selection (the tree MIQP over the pass's lines and the lines it added,
60 s) and swaps, until a pass leaves the tree unchanged (at most 8); then the polish (the end step) and the certificate.
The proposed version is VAL0 (the fourth freeze, 2026-12-16): no root swap, no prune and no decided step at the end.

Run one case:  python run_case.py --layout M2p --draw 0 --seed 81
"""
from __future__ import annotations

import time
from collections import Counter
from dataclasses import replace

from topo.method.builders import builder_trees
from topo.method.identify import Settings, evidence, place_load, price, solve, swaps, with_load
from topo.method.model import Model, balance, load_share
from topo.method.sets import canonical, lines_of
from topo.runs.main_cases import prune
from topo.runs.node_probe2 import certify, decided, finish, load_place, meter_lines, off_root
from topo.runs.probe_cert import cabinet_lines
from topo.runs.node_study import score

# The proposed settings, where they differ from identify.Settings' defaults. In the study they are the arm "VAL0"
# (main_cases.arm_settings(limits("mid"))["VAL0"], the fourth freeze; until 2026-12-16 the arm X240, which also had the
# root swap, prune and the decided step at the end; check_equivalence.py compares them field by field); make_topo.py
# folds their on/off settings into topo/. The last six are the end steps: a new tree gets the polish alone (no root
# swap, no prune, no decided step), and a probing day's end refines the previous leader by the polish at m alone and
# replaces it by the new tree when the new tree's H is lower (prev_margin False: margin 0; a tie keeps the leader)
PROPOSED = dict(first_votes=3, first_seconds=900., rounds=8, until_stable=True, select_loop=True, labels=False,
            evidence=False, node_gamma=.5, node_swap=True, node_warm=True, node_seconds=240., short_seconds=60,
            long_seconds=60, flip_seconds=30, start_seconds=5, decided_step=False, root_swap=False, end_prune=False,
            prev_root_swap=False, prev_prune=False, prev_margin=False)


def settings():
    """Algorithm 1's settings: 240 s per node MIQP, 60 s per pass solve, 900 s for the first tree MIQP."""
    return replace(Settings(), **PROPOSED)


def algorithm1(data, certificate_seconds=60., log=None):
    """Algorithm 1 on the readings `data` (dict P, Q, Y = V0^2 - V^2: hours x meters; V0sq; Ppcc, Qpcc).
    With an unmetered load (the gate of line 1) the load is leaf n of every tree: the pool holds each line with and
    without it, the node MIQP's unions may hold it, polish moves it as it moves a meter, cabinet lines are certified on
    their meters, and the load's place is reported and certified by its own moves (UNMETERED_LOAD.md).
    Returns dict(tree (the meter groupings), lines (over n + 1 leaves with the load; else the tree), certified (cabinet
    line -> certificate), undecided (the lines a decided step would drop; VAL0 has none, so it is empty: the field is
    kept for the study's row format), first (the first tree and its MIQP), passes, stop,
    load (None, or the load's share, path, place, place gap, evidence), score, seconds)."""
    say = log or (lambda *_: None)
    st = settings()
    t0 = time.perf_counter()
    P, Q, Y, V0sq = data["P"], data["Q"], data["Y"], data["V0sq"]
    n = P.shape[1]
    # Alg. 1, line 1: the gate: u = PCC power - the meters' power - losses (model.balance); the unmetered load is
    # modelled, as leaf n, when its mean is at least 1% of the metered mean power in size (negative: generation)
    u = balance(P, Q, Y, V0sq, data["Ppcc"], data["Qpcc"])
    share = load_share(P, u)
    load = abs(share) >= st.gate
    u = u if load else None
    # Alg. 1, line 2: the model and its score H(T) = RSS / (2 sigma^2) + beta k(T), beta = p_s/2 ln N - lambda with
    # p_s = 2 on every feeder (r and x: each line priced as two parameters; model.Model); with the load, its flow u
    # enters every line that holds leaf n, and sigma^2 comes from the saturated fit with the load's terms free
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
    # the tree MIQP over the pool from it (first_seconds), the better kept (identify.solve)
    T, first = solve(model, pool, list(dict.fromkeys(starts)), st.first_seconds or seconds, st)
    say(f"first tree: {len(T)} lines from {len(pool)} pool lines, MIQP status {first['status']}")
    passes, stop = [], "round limit"
    for k in range(st.rounds):                        # Alg. 1, line 7: at most R = 8 passes
        Tk = set(canonical(T))                        # Alg. 1, line 8: the pass's starting tree
        start_lines = lines_of(T, model.leaves)
        # Alg. 1, lines 9-11: line generation (the best paying union at every node: all unions up to K children, the
        # node MIQP beyond; with the load among a node's children, unions may hold it; at most 10 per pass), then the
        # selection: Solve over T_k and the added lines (identify.price with the pass's lines as its universe)
        T, pinfo = price(model, T, start_lines, [], seconds, st)
        # Alg. 1, line 12: swaps (each line replaced by the best other union at its node; at most 3 sweeps)
        T, sinfo = swaps(model, T, [], st)
        record = dict(added=[list(C) for C in pinfo["added"]], selection=None if pinfo["re_solve"] is None else
                      dict(status=pinfo["re_solve"]["status"], gap_closed=pinfo["re_solve"]["gap_closed"]),
                      swaps=len(sinfo["swaps"]))
        passes.append(record)
        say(f"pass {k}: +{len(record['added'])} lines, {record['swaps']} swaps")
        if set(canonical(T)) == Tk:                   # Alg. 1, line 13: a pass that changes nothing ends the loop
            stop = "stable: a pass left the tree unchanged"
            break
    # Alg. 1, line 14: the end step, the polish (finish without the root swap: leaf moves that lower H, the load's
    # place among them), as main_cases.one runs it for VAL0. The fourth freeze (2026-12-16) has no root swap, no prune
    # and no decided step (identify.Settings root_swap, end_prune, decided_step: False), so U, the undecided lines, is
    # empty; the branches below are the study's, folded by these settings
    T = [tuple(C) for C in finish(model, [tuple(C) for C in canonical(T)], st.node_seconds, gamma=st.root_gamma,
                                  **off_root(st.root_swap))[0]]
    if st.end_prune:
        T = [tuple(C) for C in prune(model, T, gamma=st.prune_gamma)[0]]
    T, undecided = decided(model, T) if st.decided_step else (T, [])
    T = [tuple(C) for C in T]
    # Alg. 1, line 15: the certificate of every cabinet line, on its meters (the node flip test without the union that
    # differs only by the load, and the one-meter check, both by m)
    certified = {str(list(L)): certify(model, T, L, n, certificate_seconds) for L in cabinet_lines(T)}
    # Alg. 1, line 16 (with the load): its place: its path (the lines that hold it), the place gap (every move of the
    # load scores at least this much worse; decided at m + ln 50 = 8.5, node_probe2.PLACE_MARGIN: the place is chosen
    # among about 50 rivals) and its evidence (the no-load model against the load's, identify.evidence)
    place = None if not load else dict(share=share, **load_place(model, T),
                                       evidence=evidence(model, T, lines_of([*pool, *T], model.leaves), seconds, st))
    return dict(tree=[list(C) for C in meter_lines(T, n)[0]], lines=[list(C) for C in canonical(T)],
                certified=certified,                  # Alg. 1, line 17: the tree, its certified lines, the load,
                undecided=[dict(line=list(C), rise=round(r, 2)) for C, r in undecided],   # and the undecided lines
                first=dict(tree=[list(C) for C in first["tree"]], status=first["status"], bound=first["bound"],
                           pool=len(pool)),
                passes=passes, stop=stop, load=place, score=score(model, canonical(T)),
                seconds=time.perf_counter()-t0)
