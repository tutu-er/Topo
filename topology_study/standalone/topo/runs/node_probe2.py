"""N10 (development, after N9): the revised Algorithm 2, compared with the same amount of data.

Design (the user's, 2026-11-28): every arm has the same 8 days of meter readings; probing replaces passive days:
  8 + 0   the proposed method (Algorithm 1, arm D) on 8 passive days: N8's tree, and the same with N9's root swap and
          the single-meter polish below (no new data);
  7 + 1   Algorithm 1 on 7 passive days, then 1 probing day;
  6 + 2   Algorithm 1 on 6 passive days, then 2 probing days;
  5 + 3   Algorithm 1 on 5 passive days, then 3 probing days.
The days are the same simulated days in every arm (the same loads and meter noise); only the orders differ. A passive
(8 - k) + k arm would give Algorithm 1 the same 8 passive days as 8 + 0, so 8 + 0 is its control.

Each probing day (probe_day):
  Start: the day's tree after the single-meter polish; targets on all data so far, fixed for the day:
    a. the root question, as in N9: the tree's largest junction line taken out; at the root, the leading union S, its
       one-child neighbours, and the tree without a line there;
    b. meter placements: for every meter, the tree with it moved to its best other place (out of every line that holds
       it, into every line that holds the destination group, or straight under the root), when that tree scores
       within m of the day's tree;
    c. lateral lines: at every node, the best union of the meters hanging directly from it (2 to 9 such meters,
       enumerated), when the tree with it scores within m.
  Every hourly gate: every candidate tree is refitted on all data so far by the bounded least squares (Fitter: a QP,
    Gurobi when a bound binds), sigma^2 included. Edits (b, c) that improve the leading root tree are applied to the
    whole root family; each edit's rival is the leader with that edit made or undone. The rivals within m of the leader
    set the order by eq. 15 (N6's rule ranked by evidence per CNY), with the raised budget: up to 12 homes per hour,
    150 CNY per hour and 2000 per day ("the cost is not the problem"; psi stays 2000 CNY / 4.6, so an order is still
    bought only when its expected evidence is worth its price).
  End of the day: Algorithm 1 (arm D's settings, node_pipeline.SHORT) runs again on all data, then N9's root swap (the
    node MIQP at the root, adopted when it scores better), then the single-meter polish (the best one-meter move while
    one lowers the score). The next day starts from that tree.
Certificate: a line is decided when the node flip test decides it and no tree with one meter moved across its boundary
scores within m of the tree (the gap N8 found: a line one meter short certified).

The polish and the one-meter check were added after a first check on N8's trees (one meter move lowered the score by
7.0 and fixed the line N8 certified one meter short); the rival building after a smoke test in which a leading move
left no rival within m.

Feeders: development on N8's feeders (their Algorithm 1 results and N9 outcomes are known). Settings chosen here may be
tuned on them; a version to adopt is then registered and confirmed on fresh seeds.

Run from topology_study:
    python -m topo.runs.node_probe2 run --seeds 71 --workers 8        # experiments/node_miqp/probe2_dev.jsonl
    python -m topo.runs.node_probe2 run --limit 1 --out try.jsonl
    python -m topo.runs.node_probe2 summary
"""
from __future__ import annotations
import math

import numpy as np

from topo.method import probe
from topo.method.identify import identify
from topo.method.model import Fitter
from topo.method.sets import canonical
from topo.runs.node_ladder import final_tree, question, root_of
from topo.runs.node_pipeline import SHORT
from topo.runs.node_roots_e2e import settings
from topo.runs.node_study import M, grouping_f1, model_of, node_label, node_scan, root_lines, score, truth

ARM = "greedy12"
CAPS = {ARM: (150., 2000.)}
HOMES = 12
SPLITS, SECONDS = (1, 2, 3), 60.
ST = settings(SHORT)["D"]


# ------------------------------------------------------------------ candidate trees
def move(tree, i, dest, leaves):
    """The tree with leaf i (a meter, or the unmetered load, leaf n, when it is modelled) hung directly from `dest`: i
    leaves every line, then joins every line that holds dest with i taken out of both. A line that holds i and dest
    keeps i, and dest may hold i (i then moves up to it). dest None: under the root. Lines left with fewer than 2
    leaves, or with all `leaves` of them, drop out. The result is a tree (laminar).
    Until 2026-12-02 a line that held both i and dest lost i: moving a meter into a sibling line inside a cabinet made
    the cabinet cross that line (68 of 2274 saved trees crossed), and moves up to a line other than the root were
    missing. Also until then the limit was the number of meters, which with the load as a leaf dropped the trunk (the
    line of all meters, the load outside it)."""
    target = None if dest is None else set(dest)-{i}
    out = []
    for C in tree:
        s = set(C)-{i}
        if target is not None and target <= s:
            s.add(i)
        if 2 <= len(s) < leaves:
            out.append(s)
    return canonical(out)


def meter_options(tree, i, leaves, cross=None):
    """[(dest, moved tree)]: the different trees one move of leaf i away (under the root, or directly under any line of
    the tree); leaves: the number of leaves. cross: a line; then only the moves that take i into or out of it."""
    out = []
    for dest in [None, *tree]:
        if cross is not None and (i in cross) == (dest is not None and set(dest)-{i} <= set(cross)):
            continue
        moved = move(tree, i, dest, leaves)
        if moved != tree and all(moved != T for _, T in out):
            out.append((dest, moved))
    return out


def meter_moves(model, tree, n, cross=None, which=None):
    """{leaf: (gap, destination, moved tree)} for each leaf's best move (meter_options), gap = H(moved) - H(tree) in
    score units. The leaves are the meters and, when the model has it, the unmetered load (leaf model.n): a move of the
    load is a move of its place. n: unused (the model's leaves decide; kept for the callers). cross: a line; then only
    moves that take a leaf into or out of it. which: the leaves to move (default: all)."""
    tree = canonical(tree)
    h0, half = score(model, tree), model.N/2
    best = {}
    for i in (range(model.leaves) if which is None else which):
        cands = meter_options(tree, i, model.leaves, cross)
        if cands:
            fit = Fitter(model, [C for _, T in cands for C in T])
            best[i] = min(((fit.crit(T)*half-h0, dest, T) for dest, T in cands), key=lambda x: x[0])
    return best


def load_place(model, tree):
    """The unmetered load's place in a tree over n + 1 leaves (None without the load): its path (the meter groupings
    of the lines that hold it, smallest first), and the place gap, the least H(moved) - H(tree) over every move of the
    load (to the root or under any line of the tree; inf when it has none): the place is decided when that is at least
    m, as a line's one-meter check is."""
    if model.leaves == model.n:
        return None
    s, tree = model.n, canonical(tree)
    path = [list(i for i in C if i != s) for C in sorted(tree, key=len) if s in C]
    move_ = meter_moves(model, tree, model.n, which=[s]).get(s)
    gap = math.inf if move_ is None else float(move_[0])
    return dict(path=path, place=path[0] if path else "root", gap=gap, decided=gap >= M,
                best_other=None if move_ is None else [list(C) for C in move_[2]])


def polish(model, tree, n, margin=1e-3):
    """Single-leaf moves (a meter, or the unmetered load's place when it is modelled), the best first, while one lowers
    the score by more than `margin` (at most one move per leaf, on average). Returns (tree, moves)."""
    tree, moves = canonical(tree), []
    for _ in range(model.leaves):
        best = min(meter_moves(model, tree, n).items(), key=lambda kv: kv[1][0], default=None)
        if best is None or best[1][0] >= -margin:
            break
        i, (gap, dest, tree) = best
        moves.append(dict(meter=i, dest=None if dest is None else list(dest), gain=-float(gap)))
    return tree, moves


def certify(model, tree, line, n, seconds=SECONDS):
    """The node flip test and the one-meter check across the line's boundary: every move of one meter into or out of
    the line (meter_gap: the least H rise). A line is certified on its meters. With the unmetered load modelled,
    whether the load is behind the line is its place's own question (load_place); node_label likewise does not count
    the line with or without the load as a rival."""
    lab = node_label(model, tree, line, seconds)
    gap = min((g for g, _, _ in meter_moves(model, tree, n, cross=tuple(line), which=range(model.n)).values()),
              default=math.inf)
    return dict(node=lab["decision"], meter_gap=float(gap), decided=lab["decision"] == "decided" and gap >= M)


def meter_lines(tree, n):
    """(the tree's meter groupings, {grouping: its line}): a line over n + 1 leaves without the unmetered load (leaf n);
    a grouping's line is the largest line with it (with the load when the load is below it)."""
    tree, line_of = canonical(tree), {}
    for C in sorted(tree, key=len):
        g = tuple(i for i in C if i < n)
        if len(g) >= 2:
            line_of[g] = C
    return canonical(line_of), line_of


def outcome(model, tree, f, seconds=SECONDS):
    true, flat, _ = truth(f)
    roots, n, tree = root_lines(f), f.n, canonical(tree)
    meter, line_of = meter_lines(tree, n)               # with the load as a leaf, compared on the meters' groupings
    found = [rl in set(meter) for rl in roots]
    cert = [certify(model, tree, line_of[rl], n, seconds) if ok else None for rl, ok in zip(roots, found)]
    extra = [dict(line=list(C), **certify(model, tree, line_of[C], n, seconds)) for C in set(meter)-set(true)
             if len(C) > n/2]
    lats = [tuple(L) for L in flat]
    out = dict(tree=[list(C) for C in tree], found=found, certified=[bool(c and c["decided"]) for c in cert],
               node_certified=[bool(c and c["node"] == "decided") for c in cert],
               meter_gap=[c and c["meter_gap"] for c in cert], extra_big=extra,
               wrong=sum(x["decided"] for x in extra), wrong_node=sum(x["node"] == "decided" for x in extra),
               missing_laterals=sum(L not in set(meter) for L in lats),
               split=sum(any(0 < len(set(C) & set(L)) < len(L) for L in lats) for C in meter),
               f1=grouping_f1(meter, true))
    place = load_place(model, tree)
    if place is not None:                               # the unmetered load: its path, against the truth if known
        out["load"] = place
        if getattr(f, "hidden", ()):
            out["load"]["path_right"] = sorted(map(tuple, place["path"])) == sorted(f.source_lines())
    return out


def hour_fit(model, tree):
    """How well the tree explains the last hour of the data: z = (RSS_h / sigma^2 - n) / sqrt(2 n), RSS_h the last
    row's residual under the tree fitted on all rows (about N(0, 1) when the model holds)."""
    last = dict(p=model.Pt[-1], q=model.Qt[-1], ybar=0.)
    s = probe.prediction(model, tree, last)["s"]
    rss = float(np.sum((model.Yt[-1]-s)**2))/model.sigma2
    return round((rss-model.n)/math.sqrt(2*model.n), 2)


def finish(model, tree, seconds=SECONDS, margin=1e-3):
    """The root swap, then the single-meter polish (moves gaining more than `margin`). Root swap: the largest line
    leaves the tree when it holds another line, and the node MIQP's best union at the root takes its place when it pays
    (final_tree). The tree is kept when the swap does not lower H: a time-limited node MIQP can return a union worse
    than the line taken out (until 2026-12-02 the swap could raise H). The scan needs no runner (flip=False)."""
    tree = canonical(tree)
    flat, L = question(tree)
    node, _ = root_of(model, flat)
    scan = node_scan(model, flat, seconds, node=node, flip=False)
    swapped = final_tree(model, flat, scan, L is not None)
    if score(model, swapped) >= score(model, tree):
        swapped = tree
    return polish(model, swapped, model.n, margin)


AGG_SHARE = None       # main_cases sets it: the hour's orders move at most this share of the feeder's mean hourly load
                       # (seed-81 iteration 2: orders moving 40-200% of a day's energy made the linear model misfit and
                       # Algorithm 1 add false shared lines)
ORDER_RULE = "ratio"   # "ratio": node_probe.choose_order ranked by value per CNY (N10); "shortlist": exact enumeration of
                       # the hour's offers over the 6 customers whose best single offer carries the most evidence value
                       # (probe_order_exact.shortlist_exact; optimal in 64 of 64 benchmark hours, ratio in 18)
DEVICES = 0            # main_cases sets it: temporary flexible devices per probing day, at the meters whose place is most
                       # open and that cannot take an order (place_devices). The user (2026-11-30): when the open question
                       # sits at a meter nobody can adjust, probing cannot settle it, so put flexibility there. Seed 81:
                       # the cabinets' one-meter questions all sat at single homes outside the 40% that take part; on
                       # A2p_0 even the largest order elsewhere gave such a question 0.13 score units an hour.
ORDER_TAN = 0.         # main_cases sets it: an order draws Q = ORDER_TAN * P (an inverter at a set power factor; 0: P
                       # only). The case's loads all have power factor 0.95, so the passive data fixes each line's
                       # r + x tan(phi) but not r and x apart (seed 81: the fit put the cabinet cables at r = 0); a
                       # P-only order was then planned with an arbitrary split and the cabinets' questions got none
MOVES_FIRST = False    # main_cases sets it: the hour's order serves the open meter-place questions (one-meter moves) and
                       # the root family first, the lateral sub-groupings only when none of those is open. A probing day
                       # on A1_1 (devices, orders at the power factor): 16 open sub-groupings such as "are homes 37 and
                       # 38 a sub-lateral?" took the orders all day (none settled) and the device at the cabinet's
                       # single home was ordered in 1 hour of 24; each question's value is capped at its distance to m,
                       # so far-off questions outbid a nearly settled one
BACKOFF = False        # main_cases sets it: feedback on the last hour's data. When the leading tree explains an order
                       # hour badly (hour_fit z > Z_MISFIT) the next orders get half the cap (down to 1/8), and the cap
                       # doubles back after an order hour it explains (seed-81 iteration 2: large orders made the linear
                       # model misfit and Algorithm 1 add false lines). Every hour logs z, the open gaps and the
                       # expected evidence of its order, so realized and expected evidence can be compared.
PRUNE_DAYS = False   # main_cases sets True: the end-of-day tree is pruned (main_cases.prune) like the proposed arm's
KEEP_MARGIN = 0.       # with KEEP_BETTER: the new tree must beat the day's starting tree by this much (m: a change made
                       # only on decided evidence; seed-81 iteration 4: the reruns added undecided unions of 3-5 laterals
                       # inside a cabinet, 23 of 74 meters then on a wrong path)
PREV_POLISH = 1e-3     # the end of a probing day polishes its leader with moves gaining more than this. main_cases sets m
                       # for the certificate-driven day (2026-12-01): a probing day changes its tree only on decided
                       # evidence; seed 81, A2s2_0, 7 + 1: a move of home 47 for 0.07 across the inner cabinet took the
                       # right paths from 68 to 20, the only move below m at the end of 16 logged days
                       # (diagnostics/end_rule_check.py: keeping the start tree unless beaten by m would also undo
                       # M1_1's 15 -> 52 at a margin of 1.79, so that rule was not taken)
KEEP_BETTER = False    # main_cases sets True: at the end of a probing day keep the day's starting tree when Algorithm 1's
                       # new tree scores worse on all data (seed-81 iteration 2, A2p draw 1: the rerun dropped a line)
DECIDED = False        # main_cases sets True: Algorithm 1's last step is the decided tree (`decided`)


def decided(model, tree, margin=M):
    """The decided tree (2026-11-30, night): drop, one at a time, the line whose removal raises H least while that rise
    is below `margin`, so a line is reported only when its existence is decided at m, as the certificate decides. The
    search compares thousands of candidate lines, so some false ones pay the line's price by chance (seed 81, M2s_0: a
    52-meter line above the outer cabinet paid 0.64 above it even on the true tree). Offline on the 8 + 0 trees of seeds
    81-83 (diagnostics/prune_margin_check.py): 13 lines dropped, 12 false; right paths 92.4 -> 99.4% (A), 91.8 ->
    99.6% (M). Returns (tree, [(line, rise), ...] in the order dropped)."""
    tree, dropped = canonical(tree), []
    while tree:
        h = score(model, tree)
        rise = {C: score(model, canonical(D for D in tree if D != C))-h for C in tree}
        C = min(rise, key=rise.get)
        if rise[C] >= margin:
            break
        tree = canonical(D for D in tree if D != C)
        dropped.append((C, rise[C]))
    return tree, dropped


def on_leaves(tree, model):
    """The tree on the model's leaves: without the unmetered load (leaf n) when the model has none; with a load, a tree
    whose lines do not hold it has the load at the root."""
    return canonical(C for C in (tuple(i for i in C if i < model.leaves) for C in tree) if 2 <= len(C) < model.leaves)


def refit(data, seconds=SECONDS, prev=None):
    """Algorithm 1 on all data (ST: the proposed arm's settings), then finish(). With the unmetered load modelled (the
    gate), the tree is identify's lines over n + 1 leaves, so the load keeps its place (until 2026-12-02 the meter
    groupings, which put it back at the root). prev: the tree the day started from; with KEEP_BETTER it is finished on
    all data too and kept when it scores at least as well (by KEEP_MARGIN). Returns (tree, model, moves, whether the
    starting tree was kept)."""
    out = identify(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"], ST)
    model, _ = model_of(data, load=out["gate"]["load"])
    start = out["lines"] if out["gate"]["load"] else out["tree"]
    tree, moves = finish(model, [tuple(g) for g in start], seconds)
    if PRUNE_DAYS:
        from topo.runs.main_cases import prune
        tree = prune(model, tree)[0]
    if DECIDED:
        tree = decided(model, tree)[0]
    if KEEP_BETTER and prev is not None:
        old, old_moves = finish(model, on_leaves(prev, model), seconds, PREV_POLISH)
        if PRUNE_DAYS:
            old = prune(model, old)[0]
        if DECIDED:
            old = decided(model, old)[0]
        if score(model, old) <= score(model, tree)+KEEP_MARGIN:
            return old, model, old_moves, True
    return tree, model, moves, False
