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
    python -m ptid.runs.node_probe2 run --seeds 71 --workers 8        # experiments/node_miqp/probe2_dev.jsonl
    python -m ptid.runs.node_probe2 run --limit 1 --out try.jsonl
    python -m ptid.runs.node_probe2 summary
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import combinations
import math
from pathlib import Path
import time

import numpy as np

from ptid.method import probe
from ptid.method.identify import identify
from ptid.method.model import Fitter
from ptid.method.sets import basis, canonical, children, compatible, laminar
from ptid.runs import node_confirm
from ptid.runs.node_ladder import final_tree, question, root_of
from ptid.runs.node_pipeline import SHORT
from ptid.runs.node_probe import choose_order, hypotheses, participants
from ptid.runs.node_roots_e2e import settings
from ptid.runs.node_study import (BASE_KW, M, Simulator, grouping_f1, join, model_of, node_label, node_scan,
                                  read_rows, root_lines, score, truth, union_search, write_row)

HERE = Path(__file__).resolve().parents[2]/"experiments"/"node_miqp"
OUT = HERE/"probe2_dev.jsonl"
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
        if moved != tree and laminar(moved) and all(moved != T for _, T in out):    # (move keeps a tree laminar)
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


PLACE_MARGIN = M+math.log(50)  # 8.5: the unmetered load's place is decided at this gap (the user, 2026-12-04: "use 8.5
                               # in the source term, similar to the node MIQP"). The place is chosen among about 50
                               # rivals (E5's calibration: the plain places and the copies of the lines), so its margin
                               # is m + ln 50, the form of the node MIQP's price for a line found among many (gamma ln of
                               # the count, search.node_price; there gamma = 1/2, here 1). E5: a wrong place led the true
                               # one by m in 1 of 144 noise draws, by 8 in none (REVIEW_2026-12-02.md section 11).
                               # Until 2026-12-04 the place was decided at m.


def load_place(model, tree):
    """The unmetered load's place in a tree over n + 1 leaves (None without the load): its path (the meter groupings
    of the lines that hold it, smallest first), and the place gap, the least H(moved) - H(tree) over every move of the
    load (to the root or under any line of the tree; inf when it has none): the place is decided when that is at least
    PLACE_MARGIN (m + ln 50; m until 2026-12-04)."""
    if model.leaves == model.n:
        return None
    s, tree = model.n, canonical(tree)
    path = [list(i for i in C if i != s) for C in sorted(tree, key=len) if s in C]
    move_ = meter_moves(model, tree, model.n, which=[s]).get(s)
    gap = math.inf if move_ is None else float(move_[0])
    return dict(path=path, place=path[0] if path else "root", gap=gap, decided=gap >= PLACE_MARGIN,
                best_other=None if move_ is None else [list(C) for C in move_[2]])


def lateral_lines(model, tree, n):
    """[(gap, union)]: at every node, the best union of the meters hanging directly from it (2 to 9 of them, short of
    all the node's children), gap = H(tree + union) - H(tree)."""
    tree = canonical(tree)
    h0, half = score(model, tree), model.N/2
    out = []
    for node, kids in children(canonical([*basis(model.leaves), *tree]), model.leaves).items():
        leaf = [k[0] for k in kids if len(k) == 1]
        if not 2 <= len(leaf) <= 9:
            continue
        cands = [tuple(sorted(S)) for r in range(2, min(len(leaf), len(kids)-1)+1) for S in combinations(leaf, r)]
        cands = [U for U in cands if len(U) < n]
        if cands:
            fit = Fitter(model, [*tree, *cands])
            out.append(min((fit.crit([*tree, U])*half-h0, U) for U in cands))
    return out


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
    return dict(node=lab["decision"], node_gap=float(lab["gap_low"]), meter_gap=float(gap),
                decided=lab["decision"] == "decided" and gap >= M)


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


# ------------------------------------------------------------------ one day
def apply_edits(tree, edits, n):
    """The tree with each edit applied in turn where it applies: ("move", meter, destination group or None), moving the
    meter when its destination is in the tree; ("lateral", union), added when it fits the tree and is not in it."""
    tree = canonical(tree)
    for e in edits:
        if e[0] == "move":
            if e[2] is None or tuple(e[2]) in set(tree):
                tree = move(tree, e[1], e[2], n)
        elif e[1] not in set(tree) and all(compatible(e[1], C) for C in tree):
            tree = canonical([*tree, e[1]])
    return tree


def edit_name(e):
    return f"move {e[1]}" if e[0] == "move" else f"lateral {e[1]}"


def place_devices(moves, room):
    """The meters whose place is most open (their best one-meter move scores within m; smallest gap first) and that
    cannot take an order of DEVICE_KW: up to DEVICES of them get a temporary flexible device for the day (a portable
    controllable load or battery behind the meter). moves: meter_moves' output; room: the meters' headroom (pu)."""
    open_ = sorted((g, i) for i, (g, _, _) in moves.items() if g < M)
    return [i for _, i in open_ if room[i] < DEVICE_KW/BASE_KW][:DEVICES]


def hour_fit(model, tree):
    """How well the tree explains the last hour of the data: z = (RSS_h / sigma^2 - n) / sqrt(2 n), RSS_h the last
    row's residual under the tree fitted on all rows (about N(0, 1) when the model holds)."""
    last = dict(p=model.Pt[-1], q=model.Qt[-1], ybar=0.)
    s = probe.prediction(model, tree, last)["s"]
    rss = float(np.sum((model.Yt[-1]-s)**2))/model.sigma2
    return round((rss-model.n)/math.sqrt(2*model.n), 2)


def probe_day(f, sim, data, tree, arm, first_hour, seconds=SECONDS):
    """One day from `tree` on `data`; returns the data with the day, the hourly log and the day's targets."""
    n = f.n
    model, _ = model_of(data)
    tree, _ = polish(model, tree, n)                # improving one-meter moves first, so the root question sees them
    flat, _ = question(tree)
    node, kids = root_of(model, flat)
    start = node_scan(model, flat, seconds, node=node, flip=False)
    S = frozenset(a for a, kid in enumerate(kids) if start["line"] and set(kid) <= set(start["line"]))
    if len(S) < 2:
        S = union_search(model, flat, kids) or frozenset((0, 1))
    mm = meter_moves(model, tree, n)
    moves = [(i, dest) for i, (g, dest, _) in mm.items() if g < M]
    lats = [U for g, U in lateral_lines(model, tree, n) if g < M]
    cap_hour, cap_day = CAPS.get(arm, (0., 0.))
    up, down = participants(f)
    devices = place_devices(mm, up) if DEVICES else []
    if devices:
        up, down = up.copy(), down.copy()
        up[devices] = down[devices] = DEVICE_KW/BASE_KW
    total = AGG_SHARE*float(data["P"].sum(axis=1).mean()) if AGG_SHARE else None
    spent, settled, log = DEVICE_CNY*len(devices), 0, []
    edits = [("move", i, dest) for i, dest in moves]+[("lateral", U) for U in lats]
    scale, lead_tree = 1., None
    for h in range(24):
        model, _ = model_of(data)
        fit = None if lead_tree is None else hour_fit(model, lead_tree)
        if BACKOFF and fit is not None and log[-1]["order"] is not None:
            scale = max(scale/2, 1/8) if fit > Z_MISFIT else min(2*scale, 1.)
        S, root = hypotheses(model, flat, kids, S, h > 0 and h % 6 == 0, seconds, node)
        H = {k: score(model, T) for k, T in root.items()}
        base = canonical(root[min(H, key=H.get)])
        gain = {e: H[min(H, key=H.get)]-score(model, apply_edits(base, [e], n)) for e in edits}
        taken = [e for e in sorted(edits, key=lambda e: -gain[e]) if gain[e] > 1e-3]   # edits that improve the tree
        trees = {k: apply_edits(T, taken, n) for k, T in root.items()}               # the root family, edits applied
        top = canonical(trees[min(H, key=H.get)])
        for e in edits:                         # each edit's rival: undone if taken, made if not
            T = apply_edits(base, [x for x in taken if x != e], n) if e in taken else apply_edits(top, [e], n)
            if T != top:
                trees[edit_name(e)] = T
        H = {k: score(model, T) for k, T in trees.items()}
        lead = min(H, key=H.get)
        gaps = {k: H[k]-H[lead] for k in H if k != lead}
        settled = settled+1 if all(g >= M for g in gaps.values()) else 0
        lead_tree = trees[lead]
        entry = dict(hour=h, lead=lead, rivals=sum(g < M for g in gaps.values()), order=None, cost=0.,
                     fit=fit, scale=scale, gaps={k: round(g, 2) for k, g in gaps.items() if g < M})
        budget, u = min(cap_hour, cap_day-spent), None
        if arm != "passive" and settled < 2 and budget > 1e-6:
            rivals = [k for k, g in gaps.items() if g < M]
            if MOVES_FIRST:                     # meter places and the root question first, sub-groupings when none is open
                rivals = [k for k in rivals if not k.startswith("lateral")] or rivals
            fc = dict(probe.forecast(data, data["P"], data["Q"], first_hour+h), tan=ORDER_TAN)
            pred = {k: probe.prediction(model, trees[k], fc) for k in [lead, *rivals]}
            now = {k: dict(high=gaps[k], kind="inside") for k in rivals}
            cap_now = None if total is None else total*scale
            if ORDER_RULE == "shortlist":
                from types import SimpleNamespace
                from ptid.runs.probe_order_exact import shortlist_exact
                case = SimpleNamespace(model=model, lead=pred[lead], rivals={k: pred[k] for k in rivals}, now=now,
                                       forecast=fc, up=up, down=down,
                                       max_total=cap_now if cap_now is not None else float("inf"))
                _, u, cost = shortlist_exact(case, budget)
                homes = [int(i) for i in np.flatnonzero(u)]
                u = u if homes else None
            else:
                _, u, cost, homes = choose_order(model, pred[lead], {k: pred[k] for k in rivals}, now, fc, up, down,
                                                 budget, HOMES, ratio=True, max_total=cap_now)
            if u is not None:
                expect = {}                     # each open question's expected evidence from this order (q/2)
                for k in rivals:
                    d0, G, Sinv = probe.separation(pred[lead], pred[k], model.sigma2)
                    expect[k] = round(float((d0+G@u)@Sinv@(d0+G@u))/2, 3)
                entry.update(order={int(i): float(u[i]) for i in homes}, cost=float(cost), expect=expect)
        spent += entry["cost"]
        log.append(entry)
        data = join(data, sim.hours(first_hour+h, 1, u, None if u is None else ORDER_TAN*u))
    return data, log, dict(moves=len(moves), laterals=len(lats), devices=[int(i) for i in devices])


def finish(model, tree, seconds=SECONDS, margin=1e-3, gamma=None, root_swap=True):
    """The root swap, then the single-meter polish (moves gaining more than `margin`). Root swap: the largest line
    leaves the tree when it holds another line, and the node MIQP's best union at the root takes its place when it pays
    (final_tree). The tree is kept when the swap does not lower H: a time-limited node MIQP can return a union worse
    than the line taken out (until 2026-12-02 the swap could raise H). The scan needs no runner (flip=False). A
    crossing tree is refused (ValueError): it is no network, and its polish could only keep it. gamma: the price of an
    added root line (Settings.root_gamma; None: final_tree's GAMMA, 0.5, as before 2026-12-13). root_swap=False
    (phase O, Settings.root_swap / prev_root_swap): no root swap and no node MIQP, the polish alone."""
    tree = canonical(tree)
    if not laminar(tree):
        raise ValueError("finish of a crossing tree")
    if not root_swap:
        LAST_FINISH.clear()
        LAST_FINISH.update(skipped=True, changed=False)
        return polish(model, tree, model.n, margin)
    flat, L = question(tree)
    node, _ = root_of(model, flat)
    scan = node_scan(model, flat, seconds, node=node, flip=False)
    info = {}
    swapped = final_tree(model, flat, scan, L is not None, **({} if gamma is None else dict(gamma=gamma)), info=info)
    keep = score(model, swapped) >= score(model, tree)
    if keep:
        swapped = tree
    LAST_FINISH.clear()                 # phase N (logging only): the root swap's terms for main_cases' rows
    LAST_FINISH.update(info, taken_out=None if L is None else list(L), status=scan.get("status"),
                       max_gain=scan.get("max_gain"), kept_old=bool(keep), changed=set(canonical(swapped)) != set(tree))
    return polish(model, swapped, model.n, margin)


def end_margin(st):
    """finish()'s polish margin for a NEW tree's end steps: 1e-3, or no move at all when the arm polishes inside
    Algorithm 1's loop instead (phase R, Settings.end_polish False)."""
    return 1e-3 if st.end_polish else math.inf


def off_root(on):
    """finish()'s keyword for a root swap setting: nothing when on (the call as before phase O), root_swap=False when
    off."""
    return {} if on else dict(root_swap=False)


LAST_FINISH = {}     # finish()'s last root swap: the line taken out, the scan's union, its gain and price (H), the
                     # root's children, whether the union was added, whether the old tree was kept (H did not fall),
                     # the node MIQP's status and the most any union could gain (from its bound)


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
DEVICE_KW = 3.7        # a device's size: what one 16 A household socket carries (a portable battery or a controllable
                       # heater plugged in for the day; an ordinary appliance's size, below the 3 x EDP homes' peaks).
                       # 7 kW (a 32 A EV wallbox) would need an installation. Seed 81 (true trees): 3.7 kW gives the
                       # single homes' questions 3.4-20 score units a day against shortfalls of 0.3-2.9, except A2s2_0's
                       # meter 47 (3.1 against 4.5)
ORDER_TAN = 0.         # main_cases sets it: an order draws Q = ORDER_TAN * P (an inverter at a set power factor; 0: P
                       # only). The case's loads all have power factor 0.95, so the passive data fixes each line's
                       # r + x tan(phi) but not r and x apart (seed 81: the fit put the cabinet cables at r = 0); a
                       # P-only order was then planned with an arbitrary split and the cabinets' questions got none
DEVICE_CNY = 500.      # its cost for one day (equipment and a crew visit), counted in the day's cost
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
Z_MISFIT = 3.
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


def refit(data, seconds=SECONDS, prev=None, undecided=None, search=None):
    """Algorithm 1 on all data (ST: the proposed arm's settings), then finish(). With the unmetered load modelled (the
    gate), the tree is identify's lines over n + 1 leaves, so the load keeps its place (until 2026-12-02 the meter
    groupings, which put it back at the root). prev: the tree the day started from; with KEEP_BETTER it is finished on
    all data too and kept when it scores at least as well (by KEEP_MARGIN). A crossing prev is never kept (`laminar`;
    until 2026-12-04 a crossing start tree that scored below the truth was kept, M2p_0 s81 in stage 0). The root swap's
    node MIQP gets ST.node_seconds, as in main_cases.one and the standalone's alg1 (F1 of EXPERIMENTS.md section 6: until
    2026-12-04 it got `seconds`, 60 s, so the ladder's start and day-end trees had a weaker root swap than the 8 + 0
    tree); `seconds` is kept for the callers and no longer used here. Returns (tree, model, moves, whether the starting
    tree was kept). `undecided`: a list that receives [(line, rise), ...], the lines the decided step dropped from the
    returned tree (their removal cost less than m): the questions Algorithm 1 leaves open, which the next probing day
    attaches (probe_cert.ATTACH; 2026-12-06, the user: "when use ALG1 to generate topo, we can pass the questions").
    Phase O: ST.root_swap / ST.end_prune finish the new tree, ST.prev_root_swap / ST.prev_prune refine the previous
    leader; LAST_REFIT logs both places step by step (logging only). `search`: (identify's output, its seconds) of an
    earlier refit on the same data with the same search settings (identify.END_ONLY apart), reused instead of a new
    search (day_replay's shared starts); LAST_SEARCH holds this call's."""
    import copy
    from ptid.method import solvelog
    t0 = time.perf_counter()
    if search is None:
        n0 = len(solvelog.LOG)
        out = identify(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"], ST)
        search = (out, time.perf_counter()-t0, [dict(x) for x in solvelog.LOG[n0:]])
    else:                                       # the shared search's solves, as if run here (logging only)
        solvelog.LOG.extend(dict(x) for x in search[2])
    out = copy.deepcopy(search[0])
    LAST_SEARCH[:] = list(search)
    t_end = time.perf_counter()                 # the end steps start here (after a search run or reused)
    model, _ = model_of(data, load=out["gate"]["load"])
    start = out["lines"] if out["gate"]["load"] else out["tree"]
    lst = lambda T: [list(map(int, C)) for C in canonical(T)]
    LAST_REFIT.clear()
    new = LAST_REFIT.setdefault("new", dict(before=lst(tuple(g) for g in start)))
    if ST.loop_polish:                          # phase R (logging only): the passes of the search with the polish in it
        from ptid.method.identify import pass_log
        new.update(stop=out.get("stop"), passes=[dict(added=len((x.get("price") or {}).get("added", [])),
                                                      swaps=len((x.get("swap") or {}).get("swaps", [])),
                                                      polish=x.get("polish"), polish_gain=x.get("polish_gain"),
                                                      log=pass_log(x))          # W0-W2 (logging only)
                                                 for x in out.get("rounds", []) if "trees" in x])
    with solvelog.stage("root_swap"):
        tree, moves = finish(model, [tuple(g) for g in start], ST.node_seconds, end_margin(ST), gamma=ST.root_gamma,
                             **off_root(ST.root_swap))
    new.update(root_swap=dict(LAST_FINISH), polish=len(moves), after_finish=lst(tree))
    if PRUNE_DAYS and ST.end_prune:
        from ptid.runs.main_cases import prune
        tree, cut = prune(model, tree, gamma=ST.prune_gamma)     # XSF (2026-12-11): the arm's price in prune and
        new.update(pruned=lst(cut), after_prune=lst(tree))
    tree, dropped = decided(model, tree) if DECIDED and ST.decided_step else (tree, [])    # its decided step
    if not laminar(tree):                       # Algorithm 1's MIQP forbids crossing lines, and every later step keeps
        raise ValueError("refit made a crossing tree")      # a tree laminar: this would be a bug
    new.update(final=lst(tree), H=round(float(score(model, tree)), 3), seconds_search=round(search[1], 1),
               seconds_end=round(time.perf_counter()-t_end, 1))
    if KEEP_BETTER and prev is not None and laminar(prev):
        t1 = time.perf_counter()
        old0 = on_leaves(prev, model)
        pv = LAST_REFIT.setdefault("prev", dict(before=lst(old0)))
        with solvelog.stage("prev_root_swap"):
            old, old_moves = finish(model, old0, ST.node_seconds, PREV_POLISH, gamma=ST.root_gamma,
                                    **off_root(ST.prev_root_swap))
        pv.update(root_swap=dict(LAST_FINISH), polish=len(old_moves), after_finish=lst(old))
        if PRUNE_DAYS and ST.prev_prune:
            from ptid.runs.main_cases import prune
            old, cut = prune(model, old, gamma=ST.prune_gamma)
            pv.update(pruned=lst(cut), after_prune=lst(old))
        old, old_dropped = decided(model, old) if DECIDED and ST.decided_step else (old, [])
        margin = KEEP_MARGIN if ST.prev_margin else 0.      # phase P: VAL0 weighs the two at margin 0
        keep = score(model, old) <= score(model, tree)+margin
        pv.update(final=lst(old), H=round(float(score(model, old)), 3), kept=bool(keep), margin=margin,
                  seconds=round(time.perf_counter()-t1, 1))
        if keep:
            if undecided is not None:
                undecided.extend(old_dropped)
            return old, model, old_moves, True
    if undecided is not None:
        undecided.extend(dropped)
    return tree, model, moves, False


LAST_REFIT = {}      # phase O (logging only): refit's last call, "new" (the new tree: before the end steps, the root
                     # swap's terms, the polish's moves, after them, prune's cuts, the final tree, its H and seconds) and,
                     # at a probing day's end, "prev" (the previous leader's refinement, the same fields and whether kept)
LAST_SEARCH = [None, 0., []]   # refit's last search (identify's output, seconds, its solves), for shared starts


def one(f, D_tree, splits=SPLITS, seconds=SECONDS):
    t0 = time.perf_counter()
    sim = Simulator(f)
    model, _ = model_of(sim.history())
    ref, moves = finish(model, D_tree, seconds)
    row = dict(feeder=f.name, proposed=outcome(model, D_tree, f, seconds),
               proposed_finished=dict(**outcome(model, ref, f, seconds), moves=moves), splits={})
    for k in splits:
        s0 = time.perf_counter()
        start = f.hours-24*k
        data = sim.hours(0, start)
        tree, model, moves, _ = refit(data, seconds)
        split = dict(start=dict(**outcome(model, tree, f, seconds), moves=moves), days=[])
        for d in range(k):
            data, log, targets = probe_day(f, sim, data, tree, ARM, start+24*d, seconds)
            tree, model, moves, kept = refit(data, seconds, prev=tree)
            split["days"].append(dict(day=d+1, **outcome(model, tree, f, seconds), targets=targets, moves=moves,
                                      cost=sum(e["cost"] for e in log)+DEVICE_CNY*len(targets["devices"]),
                                      hours=sum(e["order"] is not None for e in log),
                                      homes=sum(len(e["order"] or {}) for e in log),
                                      kwh=sum(abs(a) for e in log for a in (e["order"] or {}).values())*BASE_KW,
                                      rivals=[e["rivals"] for e in log], kept=kept,
                                      hourly=[dict(hour=e["hour"], lead=e["lead"], fit=e["fit"], scale=e["scale"],
                                                   cost=round(e["cost"], 1), gaps=e["gaps"], expect=e.get("expect"),
                                                   order={i: round(a*BASE_KW, 2) for i, a in (e["order"] or {}).items()})
                                              for e in log]))
        split["seconds"] = time.perf_counter()-s0
        row["splits"][str(k)] = split
    row["seconds"] = time.perf_counter()-t0
    return row


def run(args):
    out = Path(args.out)
    done = {r["feeder"] for r in read_rows(out)}
    n8 = {r["feeder"]["name"]: r for r in read_rows(args.confirm)}
    todo = [f for f in node_confirm.instances(tuple(node_confirm.LAYOUTS), args.seeds)
            if f.name not in done and f.name in n8][:args.limit or None]
    print(f"{len(todo)} feeders to run ({len(done)} done) -> {out}", flush=True)
    from ptid.runs.main_cases import finished, log_line     # a failed feeder or log line no longer ends the run
    with ProcessPoolExecutor(args.workers) as pool:
        jobs = {pool.submit(one, f, n8[f.name]["arms"]["D"]["tree"]): f for f in todo}
        fin = lambda x: f"{x['found']}/{x['certified']} w{x['wrong']} miss{x['missing_laterals']}"
        for job in as_completed(jobs):
            row = finished(job, jobs[job], "run", out)
            if row is None:
                continue
            write_row(out, row)
            log_line(lambda: f"{row['feeder'][:60]}: 8+0 {fin(row['proposed'])}, finished "
                     f"{fin(row['proposed_finished'])}; "
                     + "; ".join(f"{8-int(k)}+{k} {fin(v['days'][-1])} {sum(d['cost'] for d in v['days']):.0f}CNY"
                                 for k, v in row["splits"].items()) + f"; {row['seconds']/60:.0f} min")


# ------------------------------------------------------------------ summary
def sign_p(a, b):
    n = a+b
    return min(1., 2*sum(math.comb(n, i) for i in range(min(a, b)+1))/2**n) if n else 1.


def summary(args):
    n8 = {r["feeder"]["name"]: r for r in read_rows(args.confirm)}
    rows = read_rows(args.out)
    print(f"{len(rows)} feeders from {args.out}; every arm has 8 days of readings\n")
    lines = [(n8[r["feeder"]], i, r) for r in rows for i, x in enumerate(n8[r["feeder"]]["roots"]) if x["evidence"] > 0]
    arms = {"basic, 8 + 0 (N8 arm B)": None,
            "proposed, 8 + 0 (N8 arm D)": lambda r: r["proposed"],
            "proposed + root swap and polish, 8 + 0": lambda r: r["proposed_finished"]}
    for k in sorted({int(k) for r in rows for k in r["splits"]}):
        arms[f"proposed on {8-k} days, no probing ({8-k} + 0)"] = lambda r, k=str(k): r["splits"][k]["start"]
        arms[f"revised probing, {8-k} + {k}"] = lambda r, k=str(k): r["splits"][k]["days"][-1]
    print(f"Root lines with positive true evidence ({len(lines)}): certified (node flip test and one-meter check) / "
          "found\n")
    print("| method | certified / found | node flip test alone | decided wrong lines over half the meters "
          "(node test alone) | missing lateral groups | groups cutting a lateral | mean F1 | CNY per feeder |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    pct = lambda xs: f"{100*np.mean(xs):.0f}%" if xs else "-"
    for title, get in arms.items():
        if get is None:
            print(f"| {title} | 0% / {pct([p['arms']['B']['found'][i] for p, i, _ in lines])} | 0% | - | - | - | - |"
                  " - |")
            continue
        t = [get(r) for r in rows]
        cost = [sum(d["cost"] for d in r["splits"][title.split("+ ")[-1]]["days"]) for r in rows] \
            if title.startswith("revised") else [0.]
        print(f"| {title} | {pct([get(r)['certified'][i] for _, i, r in lines])} / "
              f"{pct([get(r)['found'][i] for _, i, r in lines])} | {pct([get(r)['node_certified'][i] for _, i, r in lines])}"
              f" | {sum(x['wrong'] for x in t)} ({sum(x['wrong_node'] for x in t)}) | "
              f"{sum(x['missing_laterals'] for x in t)} | {sum(x['split'] for x in t)} | "
              f"{np.mean([x['f1'] for x in t]):.3f} | {np.mean(cost):.0f} |")
    ref = arms["proposed + root swap and polish, 8 + 0"]
    print("\nPaired against 8 + 0 with root swap and polish (certified by one only):")
    for title, get in arms.items():
        if get is None or get is ref or not title.startswith("revised"):
            continue
        a = sum(get(r)["certified"][i] and not ref(r)["certified"][i] for _, i, r in lines)
        b = sum(ref(r)["certified"][i] and not get(r)["certified"][i] for _, i, r in lines)
        print(f"  {title}: {a} to {b}, sign test p = {sign_p(a, b):.3g}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("command", choices=("run", "summary"))
    p.add_argument("--out", default=str(OUT))
    p.add_argument("--confirm", default=str(HERE/"confirm.jsonl"))
    p.add_argument("--seeds", type=lambda s: tuple(int(x) for x in s.split(",")), default=(71,))
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--limit", type=int, default=0, help="run only the first N feeders (a try)")
    args = p.parse_args()
    run(args) if args.command == "run" else summary(args)


if __name__ == "__main__":
    main()
