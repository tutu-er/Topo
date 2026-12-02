"""Algorithm 1 (revised 2026-12-02): topology identification with the node MIQP, variants S and S2.

Each block below is one line of Algorithm 1 in algorithms.tex (the tags "Alg. 1, line k"); the components are the
study's code in topo/ (CORRESPONDENCE.md maps every line to its function and file). Without an unmetered load
(the main cases) the lines are written out here; with one, topo.method.identify runs the same settings (the vote pool
and the polish/prune in the loop are not used there).

    S    the pool keeps lines held by at least 3 of the nine builders' trees; the first tree MIQP gets 900 s; passes of
         line generation, selection (the tree MIQP over the pass's lines and the lines it added) and swaps, until a
         pass leaves the tree unchanged (at most 8)
    S2   S with the one-meter polish and prune inside each pass

Run one case:  python run_case.py --layout M2p --draw 0 --seed 81 --variant S
"""
from __future__ import annotations

import math
import time
from collections import Counter

from topo.method.builders import builder_trees
from topo.method.identify import identify, price, solve, swaps
from topo.method.model import Model, balance, load_share
from topo.method.sets import canonical, lines_of
from topo.runs.main_cases import arm_settings, limits, prune
from topo.runs.node_probe2 import certify, decided, finish, polish
from topo.runs.probe_cert import cabinet_lines
from topo.runs.node_study import score

VARIANTS = ("S", "S2", "SL")      # SL: S with 1200 s for the first tree MIQP (a shared or slower machine)


def settings(variant):
    """Algorithm 1's settings (topo.runs.main_cases.arm_settings, 'mid' limits: 60 s node MIQP and pass solves)."""
    if variant not in VARIANTS:
        raise ValueError(f"variant {variant}: one of {VARIANTS}")
    return arm_settings(limits("mid"))[variant]


def algorithm1(data, variant="S", certificate_seconds=60., log=None):
    """Algorithm 1 on the readings `data` (dict P, Q, Y = V0^2 - V^2: hours x meters; V0sq; Ppcc, Qpcc).
    Returns dict(tree, certified (cabinet line -> certificate), first (the first tree and its MIQP), passes, stop,
    seconds)."""
    say = log or (lambda *_: None)
    st = settings(variant)
    t0 = time.perf_counter()
    P, Q, Y, V0sq = data["P"], data["Q"], data["Y"], data["V0sq"]
    n = P.shape[1]
    # Alg. 1, line 1: the gate (an unmetered load is modelled when it is at least 1% of the metered power)
    u = balance(P, Q, Y, V0sq, data["Ppcc"], data["Qpcc"])
    load = load_share(P, u) >= st.gate
    if load:                      # the study's identify() with the same settings (no vote pool, no prune in the loop)
        out = identify(P, Q, Y, V0sq, data["Ppcc"], data["Qpcc"], st)
        return dict(tree=[list(C) for C in out["tree"]], certified={}, first=out["first"], passes=list(out["rounds"]),
                    stop=out["stop"], load=True, seconds=time.perf_counter()-t0)   # passes: a list, as below
    # Alg. 1, line 2: the model and its score H(T) = RSS / (2 sigma^2) + beta k(T)
    model = Model(P, Q, Y, V0sq, None, st.lam, p_s=st.p_s)
    seconds = st.short_seconds if n <= st.large_n else st.long_seconds
    # Alg. 1, line 3: the nine builders' trees and each line's votes
    trees = builder_trees(P, Q, Y, V0sq, None)
    votes = Counter(C for t in trees for C in set(canonical(t)))
    # Alg. 1, line 4: the pool, the lines held by at least first_votes (3) builder trees
    pool = canonical(C for C in canonical(C for t in trees for C in t) if votes[C] >= st.first_votes)
    # Alg. 1, lines 5-6: local search over the pool from the empty tree and each builder tree, the best to
    # convergence; then the tree MIQP over the pool from it (first_seconds), the better kept (identify.solve)
    T, first = solve(model, pool, list(dict.fromkeys(frozenset(t) for t in trees)), st.first_seconds or seconds, st)
    say(f"first tree: {len(T)} lines from {len(pool)} pool lines, MIQP status {first['status']}")
    passes, stop = [], "round limit"
    for k in range(st.rounds):                        # Alg. 1, line 7: at most R = 8 passes
        Tk = set(canonical(T))                        # Alg. 1, line 8: the pass's starting tree
        start_lines = lines_of(T, model.leaves)
        # Alg. 1, lines 9-11: line generation (the best paying union at every node: all unions up to K children, the
        # node MIQP beyond; at most 10 per pass), then the selection: Solve over T_k and the added lines
        # (identify.price with the pass's lines as its universe)
        T, pinfo = price(model, T, start_lines, [], seconds, st)
        # Alg. 1, line 12: swaps (each line replaced by the best other union at its node; at most 3 sweeps)
        T, sinfo = swaps(model, T, [], st)
        record = dict(added=[list(C) for C in pinfo["added"]], selection=None if pinfo["re_solve"] is None else
                      dict(status=pinfo["re_solve"]["status"], gap_closed=pinfo["re_solve"]["gap_closed"]),
                      swaps=len(sinfo["swaps"]))
        if st.loop_prune:                             # Alg. 1, line 13 (S2 only): polish, then prune
            T2, moves = polish(model, canonical(T), n)
            T2, removed = prune(model, T2)
            T = lines_of(T2, model.leaves)
            record.update(polish=len(moves), pruned=[list(C) for C in removed])
        passes.append(record)
        say(f"pass {k}: +{len(record['added'])} lines, {record['swaps']} swaps")
        if set(canonical(T)) == Tk:                   # Alg. 1, line 14: a pass that changes nothing ends the loop
            stop = "stable: a pass left the tree unchanged"
            break
    # Alg. 1, lines 15-17: the end steps: root swap and one-meter polish (finish), prune, the decided tree
    T = [tuple(C) for C in finish(model, [tuple(C) for C in canonical(T)], seconds)[0]]
    T = [tuple(C) for C in prune(model, T)[0]]
    T = [tuple(C) for C in decided(model, T)[0]]
    # Alg. 1, line 18: the certificate of every cabinet line (node flip test and one-meter check, both by m)
    certified = {str(list(L)): certify(model, T, L, n, certificate_seconds) for L in cabinet_lines(T)}
    return dict(tree=[list(C) for C in canonical(T)], certified=certified,          # Alg. 1, line 19
                first=dict(tree=[list(C) for C in first["tree"]], status=first["status"], bound=first["bound"],
                           pool=len(pool)),
                passes=passes, stop=stop, load=False, score=score(model, canonical(T)),
                seconds=time.perf_counter()-t0)
