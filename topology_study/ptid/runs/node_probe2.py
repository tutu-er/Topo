"""N10 (development, after N9): the revised Algorithm 2 on the proposed method's trees.

N9 found that one probing day of N6's kind adds little end to end (root lines certified 40% -> 45%), because half of
the proposed method's trees have lateral errors (missing lateral groups, a meter in the wrong group) and that day asks
only the root question with the children fixed; it also decided 2 wrong lines in such trees. The revision, per day:

  Start of the day: targets on all data so far, fixed for the day:
    a. the root question, as in N9: the tree's largest junction line taken out; at the root, the leading union S, its
       one-child neighbours, and the tree without a line there;
    b. meter placements: for every meter, the tree with it moved to its best other place (out of every line that holds
       it, into every line that holds the destination group, or straight under the root), when that tree scores
       within m of the day's tree;
    c. lateral lines: at every node, the best union of the meters hanging directly from it (2 to 9 such meters,
       enumerated), when the tree with it scores within m.
  Every hourly gate: every candidate tree (the root family, and b and c applied to the leading root tree) is refitted
    on all data so far by the bounded least squares (Fitter: a QP, Gurobi when a bound binds), sigma^2 included; the
    leader is the best of them, and the rivals within m set the order by eq. 15 (N6's rule: up to 6 homes per hour,
    ranked by evidence per CNY, 40 CNY per hour and 200 per day).
  End of the day: Algorithm 1 (arm D's settings, node_pipeline.SHORT) runs again on all data, then N9's root swap
    (the node MIQP at the root, adopted when it scores better), then a single-meter polish (the best one-meter move
    while one lowers the score). The next day starts from that tree. (The polish was added after the first check:
    in an N8 tree moving one meter lowered the score by 7.0, and it fixed the line N8 certified one meter short.)
  Certificate: a line is decided when the node flip test decides it and no tree with one meter moved across its
    boundary scores within m of the tree (the gap N8 found: a line one meter short certified).
  Up to 3 days; the outcome is recorded after each.

Arms: passive (the same days without orders; Algorithm 1 still re-run each day) and greedy6.

Feeders: development on N8's feeders (whose Algorithm 1 results and N9 outcomes are known), starting from N8 arm D's
tree. The history and the first extra day are N9's exactly; later days come from loads_after, an extension of the load
generator (the same per-meter means and daily shape, new random streams), since the frozen generator makes one extra
day only. Settings chosen here may be tuned on these feeders; a version to adopt is then registered and confirmed on
fresh seeds, from Algorithm 1's own output.

Run from topology_study:
    python -m ptid.runs.node_probe2 run --seeds 71 --workers 8        # experiments/node_miqp/probe2_dev.jsonl
    python -m ptid.runs.node_probe2 run --limit 1 --days 1 --out try.jsonl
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
from ptid.method.sets import basis, canonical, children, compatible
from ptid.runs import node_confirm
from ptid.runs.node_ladder import final_tree, question, root_of
from ptid.runs.node_pipeline import SHORT
from ptid.runs.node_probe import choose_order, hypotheses, participants
from ptid.runs.node_roots_e2e import settings
from ptid.runs.node_study import (BASE_KW, M, SEED, Simulator, grouping_f1, join, loads, model_of, node_label,
                                  node_scan, read_rows, root_lines, score, truth, union_search, write_row)

HERE = Path(__file__).resolve().parents[2]/"experiments"/"node_miqp"
OUT = HERE/"probe2_dev.jsonl"
ARMS = ("passive", "greedy6")
CAPS = {"greedy6": (40., 200.)}
HOMES = 6
DAYS, SECONDS = 3, 60.
ST = settings(SHORT)["D"]


# ------------------------------------------------------------------ days after the first
def loads_after(f, days):
    """loads(f) (history and one more day, unchanged) followed by days-1 more days: the same per-meter means and daily
    shape, own load variation and noise from a new random stream."""
    p, q, v0 = loads(f)
    extra = 24*(days-1)
    if extra <= 0:
        return p, q, v0
    key = [SEED, 3, f.n, f.seed, int(round(1e4*f.excitation))]
    mean = f.load_kw/BASE_KW*np.random.default_rng(key).uniform(.6, 1.4, f.n)      # loads(f)'s first draw
    rng = np.random.default_rng([*key, 9])
    t = np.arange(len(p), len(p)+4*extra)
    day = np.sin(2*np.pi*(t/96-.3))
    own = rng.normal(size=(extra, f.n)).repeat(4, axis=0)
    p2 = mean*np.clip(1+.3*day[:, None]+f.excitation*own+.04*rng.normal(size=(4*extra, f.n)), .1, 3.)
    q2 = .3*p2+.05*mean*rng.normal(size=(extra, f.n)).repeat(4, axis=0)
    v02 = 1.02+.002*day+.001*rng.normal(size=extra).repeat(4)
    return np.vstack([p, p2]), np.vstack([q, q2]), np.concatenate([v0, v02])


class LongSimulator(Simulator):
    def __init__(self, f, days):
        super().__init__(f)
        self.p, self.q, self.v0 = loads_after(f, days)


# ------------------------------------------------------------------ candidate trees
def move(tree, i, dest, n):
    """The tree with meter i moved: out of every line that holds it, into every line that holds `dest` (a line of the
    tree without i), or under the root when dest is None. Lines left with fewer than 2 meters, or with all n, drop out."""
    out = []
    for C in tree:
        s = set(C)-{i}
        if dest is not None and i not in C and set(dest) <= set(C):
            s.add(i)
        if 2 <= len(s) < n:
            out.append(s)
    return canonical(out)


def meter_moves(model, tree, n, cross=None):
    """{meter: (gap, destination, moved tree)} for each meter's best move, gap = H(moved) - H(tree) in score units.
    cross: a line; then only moves that take a meter into or out of it."""
    tree = canonical(tree)
    h0, half = score(model, tree), model.N/2
    best = {}
    for i in range(n):
        cands = []
        for dest in [None, *(C for C in tree if i not in C)]:
            if cross is not None and (i in cross) == (dest is not None and set(dest) <= set(cross)):
                continue
            moved = move(tree, i, dest, n)
            if moved != tree:
                cands.append((dest, moved))
        if cands:
            fit = Fitter(model, [C for _, T in cands for C in T])
            best[i] = min(((fit.crit(T)*half-h0, dest, T) for dest, T in cands), key=lambda x: x[0])
    return best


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


def polish(model, tree, n):
    """Single-meter moves, the best first, while one lowers the score by more than 0.001. Returns (tree, moves)."""
    tree, moves = canonical(tree), []
    for _ in range(n):
        best = min(meter_moves(model, tree, n).items(), key=lambda kv: kv[1][0], default=None)
        if best is None or best[1][0] >= -1e-3:
            break
        i, (gap, dest, tree) = best
        moves.append(dict(meter=i, dest=None if dest is None else list(dest), gain=-float(gap)))
    return tree, moves


def certify(model, tree, line, n, seconds=SECONDS):
    """The node flip test and the one-meter check across the line's boundary."""
    lab = node_label(model, tree, line, seconds)
    gap = min((g for g, _, _ in meter_moves(model, tree, n, cross=tuple(line)).values()), default=math.inf)
    return dict(node=lab["decision"], meter_gap=float(gap), decided=lab["decision"] == "decided" and gap >= M)


def outcome(model, tree, f, seconds=SECONDS):
    true, flat, _ = truth(f)
    roots, n, tree = root_lines(f), f.n, canonical(tree)
    found = [rl in set(tree) for rl in roots]
    cert = [certify(model, tree, rl, n, seconds) if ok else None for rl, ok in zip(roots, found)]
    extra = [dict(line=list(C), **certify(model, tree, C, n, seconds)) for C in set(tree)-set(true) if len(C) > n/2]
    lats = [tuple(L) for L in flat]
    return dict(tree=[list(C) for C in tree], found=found, certified=[bool(c and c["decided"]) for c in cert],
                node_certified=[bool(c and c["node"] == "decided") for c in cert],
                meter_gap=[c and c["meter_gap"] for c in cert], extra_big=extra,
                wrong=sum(x["decided"] for x in extra), wrong_node=sum(x["node"] == "decided" for x in extra),
                missing_laterals=sum(L not in set(tree) for L in lats),
                split=sum(any(0 < len(set(C) & set(L)) < len(L) for L in lats) for C in tree),
                f1=grouping_f1(tree, true))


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
    moves = [(i, dest) for i, (g, dest, _) in meter_moves(model, tree, n).items() if g < M]
    lats = [U for g, U in lateral_lines(model, tree, n) if g < M]
    cap_hour, cap_day = CAPS.get(arm, (0., 0.))
    up, down = participants(f)
    spent, settled, log = 0., 0, []
    edits = [("move", i, dest) for i, dest in moves]+[("lateral", U) for U in lats]
    for h in range(24):
        model, _ = model_of(data)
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
        entry = dict(hour=h, lead=lead, rivals=sum(g < M for g in gaps.values()), order=None, cost=0.)
        budget, u = min(cap_hour, cap_day-spent), None
        if arm != "passive" and settled < 2 and budget > 1e-6:
            rivals = [k for k, g in gaps.items() if g < M]
            fc = probe.forecast(data, data["P"], data["Q"], first_hour+h)
            pred = {k: probe.prediction(model, trees[k], fc) for k in [lead, *rivals]}
            now = {k: dict(high=gaps[k], kind="inside") for k in rivals}
            _, u, cost, homes = choose_order(model, pred[lead], {k: pred[k] for k in rivals}, now, fc, up, down,
                                             budget, HOMES, ratio=True)
            if u is not None:
                entry.update(order={int(i): float(u[i]) for i in homes}, cost=float(cost))
        spent += entry["cost"]
        log.append(entry)
        data = join(data, sim.hours(first_hour+h, 1, u))
    return data, log, dict(moves=len(moves), laterals=len(lats))


def refit(data, seconds=SECONDS):
    """Algorithm 1 on all data (arm D's settings), the root swap of N9, then the single-meter polish."""
    out = identify(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"], ST)
    tree = canonical(tuple(g) for g in out["tree"])
    model, _ = model_of(data)
    flat, L = question(tree)
    node, _ = root_of(model, flat)
    scan = node_scan(model, flat, seconds, node=node)
    tree, moves = polish(model, final_tree(model, flat, scan, L is not None), model.n)
    return tree, model, moves


def one(f, D_tree, days=DAYS, seconds=SECONDS):
    t0 = time.perf_counter()
    sim = LongSimulator(f, days)
    hist = sim.history()
    model, _ = model_of(hist)
    polished, moves = polish(model, D_tree, f.n)
    row = dict(feeder=f.name, days=days, day0=outcome(model, D_tree, f, seconds),
               day0_polished=dict(**outcome(model, polished, f, seconds), moves=moves), arms={})
    for arm in ARMS:
        data, tree, out = hist, canonical(tuple(C) for C in D_tree), []
        for d in range(days):
            s0 = time.perf_counter()
            data, log, targets = probe_day(f, sim, data, tree, arm, f.hours+24*d, seconds)
            tree, model, moves = refit(data, seconds)
            out.append(dict(day=d+1, **outcome(model, tree, f, seconds), targets=targets, moves=moves,
                            cost=sum(e["cost"] for e in log), hours=sum(e["order"] is not None for e in log),
                            homes=sum(len(e["order"] or {}) for e in log),
                            kwh=sum(abs(a) for e in log for a in (e["order"] or {}).values())*BASE_KW,
                            rivals=[e["rivals"] for e in log], seconds=time.perf_counter()-s0))
        row["arms"][arm] = out
    row["seconds"] = time.perf_counter()-t0
    return row


def run(args):
    out = Path(args.out)
    done = {r["feeder"] for r in read_rows(out)}
    n8 = {r["feeder"]["name"]: r for r in read_rows(args.confirm)}
    todo = [f for f in node_confirm.instances(tuple(node_confirm.LAYOUTS), args.seeds)
            if f.name not in done and f.name in n8][:args.limit or None]
    print(f"{len(todo)} feeders to run ({len(done)} done) -> {out}", flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        jobs = {pool.submit(one, f, n8[f.name]["arms"]["D"]["tree"], args.days): f for f in todo}
        for job in as_completed(jobs):
            row = job.result()
            write_row(out, row)
            print(f"{row['feeder'][:60]}: day 0 found {row['day0']['found']} cert {row['day0']['certified']}; "
                  + "; ".join(f"{k} " + " ".join(f"d{x['day']} {x['found']}/{x['certified']} w{x['wrong']} "
                                                  f"miss{x['missing_laterals']} {x['cost']:.0f}CNY" for x in v)
                              for k, v in row["arms"].items()) + f"; {row['seconds']/60:.0f} min", flush=True)


# ------------------------------------------------------------------ summary
def summary(args):
    n8 = {r["feeder"]["name"]: r for r in read_rows(args.confirm)}
    rows = read_rows(args.out)
    print(f"{len(rows)} feeders from {args.out}\n")
    lines = []                                  # (n8 row, root index, ladder row)
    for r in rows:
        p = n8[r["feeder"]]
        lines += [(p, i, r) for i, x in enumerate(p["roots"]) if x["evidence"] > 0]
    days = max((r["days"] for r in rows), default=0)
    print(f"Root lines with positive true evidence ({len(lines)}): certified (node flip test and one-meter check) / "
          "found; node flip test alone in brackets\n")
    print("| method | certified / found | (node flip test alone) | decided wrong lines over half the meters | "
          "missing lateral groups | groups cutting a lateral | mean F1 | CNY per feeder |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    pct = lambda xs: f"{100*np.mean(xs):.0f}%" if xs else "-"

    def line(title, get_line, get_tree, cost):
        c = [get_line(p, i, r)["certified"][i] for p, i, r in lines]
        f = [get_line(p, i, r)["found"][i] for p, i, r in lines]
        nc = [get_line(p, i, r)["node_certified"][i] for p, i, r in lines]
        t = [get_tree(r) for r in rows]
        print(f"| {title} | {pct(c)} / {pct(f)} | ({pct(nc)}) | {sum(x['wrong'] for x in t)} "
              f"(node test alone {sum(x['wrong_node'] for x in t)}) | {sum(x['missing_laterals'] for x in t)} | "
              f"{sum(x['split'] for x in t)} | {np.mean([x['f1'] for x in t]):.3f} | {cost} |")

    print(f"| basic (no node MIQP, N8) | 0% / {pct([p['arms']['B']['found'][i] for p, i, _ in lines])} | - | - | - | "
          f"- | - | - |")
    line("proposed (N8 arm D)", lambda p, i, r: r["day0"], lambda r: r["day0"], 0)
    line("proposed + single-meter polish (no new data)", lambda p, i, r: r["day0_polished"],
         lambda r: r["day0_polished"], 0)
    for arm in ARMS:
        for d in range(days):
            line(f"proposed + {arm}, day {d+1}", lambda p, i, r, a=arm, d=d: r["arms"][a][d],
                 lambda r, a=arm, d=d: r["arms"][a][d],
                 f"{np.mean([sum(x['cost'] for x in r['arms'][arm][:d+1]) for r in rows]):.0f}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("command", choices=("run", "summary"))
    p.add_argument("--out", default=str(OUT))
    p.add_argument("--confirm", default=str(HERE/"confirm.jsonl"))
    p.add_argument("--seeds", type=lambda s: tuple(int(x) for x in s.split(",")), default=(71,))
    p.add_argument("--days", type=int, default=DAYS)
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--limit", type=int, default=0, help="run only the first N feeders (a try)")
    args = p.parse_args()
    run(args) if args.command == "run" else summary(args)


if __name__ == "__main__":
    main()
