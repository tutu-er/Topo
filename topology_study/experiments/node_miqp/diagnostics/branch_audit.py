"""Why were some true branches never found? (the user, 2026-12-07: "You should first investigate why some branches have
not been searched, the cabinet lines, the terminal lines, consider it".) Offline, on the trees the proposed arm (X240)
delivered; the method and its rows are unchanged, and nothing here may tune the frozen method.

For every true line L missing from a delivered tree X (on the model X was made from, the meters as run):
  kind      cabinet (a root line of the case), terminal (no true line inside it: its children are homes), or middle;
  history   how many of the nine builders hold L (the vote pool takes 3 or more), and whether the passes ever added it,
            swapped it in, pruned it or left it undecided (x + 0 rows record these);
  at X      blocked: lines of X cross L, so line generation, which adds unions of a node's current children, can never
            propose it while they stand (the blockers' sizes, and whether they are true);
            its node p: the smallest line of X holding L (or the root), and its c children (lines and homes).
  judged    by the method's own rules: a move is applied to X, then the end steps that keep or drop lines (prune: a line
            must raise H by its wide-node price 0.5 ln(2^c - c - 2) when taken out, at a node of c > K = 9 children;
            the decided step: by m = 4.6), as at the end of Algorithm 1. g = H(X) - H(the move's tree after them).
            No false line in the way (not blocked, p true): line generation evaluates L at X (each union when p has at
            most 9 children, the node MIQP's best union beyond). The move: X + L. Class: no gain (adding L does not
            lower H), stopped by the price (prune drops L), below m (the decided step drops L), missed (L kept and
            g >= m: a search failure), missed, < m (L kept, 0 < g < m).
            A false line in the way (blocked, or p false): one swap, those lines out and L in (g_swap, before the end
            steps); the joint move: the false lines in the way of L out and every missing true line that meets them
            in, closed under the same rule, then the end steps. Class: joint pays (L kept, g >= m: a search failure),
            joint pays, < m (L kept, 0 < g < m), joint: L stopped by the price, joint: L below m, joint does not pay.
Run from topology_study (PYTHONPATH set):
    python -B experiments/node_miqp/diagnostics/branch_audit.py OUT WORKERS ROWS [ROWS ...]
    python -B experiments/node_miqp/diagnostics/branch_audit.py --summary OUT [OUT ...]
ROWS: main_cases run rows (the x + 0 tree) or probing rung rows (the x-day start and the x + 1 end trees).
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
import json
import math
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

K, GAMMA, M = 9, .5, 4.6


def on_meters(tree, n):
    return {C for C in (tuple(sorted(i for i in D if i < n)) for D in tree) if 2 <= len(C) < n}


def crosses(A, B):
    a, b = set(A), set(B)
    return bool(a & b) and not a <= b and not b <= a


def node_of(L, tree, n):
    """The smallest line of the tree (or the root) holding L, and its number of children (lines and homes)."""
    p = min((C for C in tree if set(L) < set(C)), key=len, default=tuple(range(n)))
    inside = [C for C in tree if set(C) < set(p)]
    tops = [C for C in inside if not any(set(C) < set(D) for D in inside)]
    covered = {i for C in tops for i in C}
    return p, len(tops)+len(set(p)-covered)


def price(c):
    return GAMMA*math.log(2**c-c-2) if c > K else 0.


def trees_of(path, r):
    """(label, feeder, data, X's meter groupings, the row's record of X) for every tree of row r."""
    from ptid.runs import households, main_cases as mc, probe_cert as P
    from ptid.runs.node_study import Simulator
    from wrong_cert_check import feeder, name_of
    if "arms" in r:
        f = feeder(r, 8)
        x = r["arms"][mc.proposed_arm(r["arms"])]
        yield "%d+0" % (f.hours//24), f, Simulator(f).history(), x["tree"], dict(x, builder_trees=r.get("builder_trees"))
        return
    S = r["splits"]["1"]
    pool, layout, draw, _, seed = name_of(r).replace("main_edp_", "").split("_")
    f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
    f = replace(f, hours=S.get("hours") or f.hours, pf=mc.pf_of(S))
    start = f.hours-24*len(S["days"])
    D = start//24
    sim = Simulator(f)
    data = sim.hours(0, start)
    yield f"{D} days, start", f, data, S["start"]["tree"], S["start"]
    for d, day in enumerate(S["days"]):
        data = P.rebuild_day(f, sim, data, start+24*d, day["hourly"], households.kind_of(S.get("switches")))
        yield f"{D}+{d+1} end", f, data, day["tree"], day


def audit(path, r):
    from ptid.method.builders import builder_trees
    from ptid.method.identify import place_load
    from ptid.method.sets import canonical, lines_of
    from ptid.runs import main_cases as mc
    from ptid.runs.node_probe2 import decided
    from ptid.runs.node_study import score
    from wrong_cert_check import model_for, name_of
    out = []
    for label, f, data, Xg, rec in trees_of(path, r):
        t0 = time.perf_counter()
        n = f.n
        model = model_for(data, Xg, n, rec.get("load") is not None if "arms" not in r else r.get("load_modelled"))
        leaves = model.leaves

        def H(groupings):
            M_ = canonical(on_meters(groupings, n))
            return score(model, lines_of(place_load(model, M_)[0] if leaves > n else M_, leaves))

        def ends(groupings):        # the end steps that keep or drop lines: prune (the wide-node price), then the
            M_ = canonical(on_meters(groupings, n))         # decided step (m); with the load at its best place
            T = lines_of(place_load(model, M_)[0] if leaves > n else M_, leaves)
            T, pr = mc.prune(model, T)
            T, dc = decided(model, T)
            return on_meters(T, n), score(model, T), on_meters(pr, n), on_meters([C for C, _ in dc], n)

        Tm = on_meters(canonical(f.truth()[0]), n)
        roots = {tuple(sorted(C)) for C in f.root_lines()}
        X = sorted(on_meters(Xg, n), key=len)
        hX = H(X)
        bt = rec.get("builder_trees")
        bt = list(bt.values()) if isinstance(bt, dict) else \
            builder_trees(data["P"], data["Q"], data["Y"], data["V0sq"], None)
        votes = {}
        for T in bt:
            for C in on_meters(T, n):
                votes[C] = votes.get(C, 0)+1
        hist = lambda key: on_meters([C for C in rec.get(key) or []], n)
        added = on_meters([C for p in rec.get("passes") or [] for C in p.get("added", [])], n)
        swapped = on_meters([s["new"] for s in rec.get("swaps") or []], n)
        pruned = hist("pruned")
        undecided = {tuple(sorted(i for i in (u["line"] if isinstance(u, dict) else u) if i < n)):
                     (u.get("rise") if isinstance(u, dict) else None) for u in rec.get("undecided") or []}
        missing = sorted(Tm-set(X), key=len, reverse=True)
        blockers = {L: [B for B in X if crosses(L, B)] for L in missing}
        nodes = {L: node_of(L, X, n) for L in missing}
        # the false lines in L's way: those crossing it and, when it is open, its node when that node is false
        false_near = {L: blockers[L] or ([nodes[L][0]] if len(nodes[L][0]) < n and nodes[L][0] not in Tm else [])
                      for L in missing}
        lines, best_of = [], {}
        for L in missing:
            kind = "cabinet" if L in roots else "terminal" if not any(set(C) < set(L) for C in Tm) else "middle"
            e = dict(size=len(L), kind=kind, votes=votes.get(L, 0), added=L in added, swapped_in=L in swapped,
                     pruned=L in pruned, undecided=undecided.get(L, "no") if L in undecided else "no",
                     blocked=bool(blockers[L]), blockers=[(len(C), C in Tm) for C in blockers[L]])
            p, c = nodes[L]
            e.update(node=len(p), node_true=len(p) == n or p in Tm, children=c)
            if not false_near[L]:
                g = hX-H([*X, L])
                Ym, hY, pr, dc = ends([*X, L])
                g2 = hX-hY
                cls = "no gain" if g <= 0 else ("missed" if g2 >= M else "missed, < m" if g2 > 0 else "no gain") \
                    if L in Ym else "stopped by the price" if L in pr else "below m"
                e.update(gain=round(g, 2), gain_end=round(g2, 2), price=round(price(c), 2), cls=cls)
            else:
                # the joint move: the false lines in the way out, and every missing true line that meets them in
                # (closed: those lines' own false lines out too); then the end steps (prune, the decided step) keep
                # the true lines that pay their price and m, as they would at the end of Algorithm 1
                group, bl = {L}, set(false_near[L])
                while True:
                    more = {Q for Q in missing if set(false_near[Q]) & bl or any(set(Q) & set(B) for B in bl)} - group
                    if not more:
                        break
                    group |= more
                    bl |= {C for Q in more for C in false_near[Q]}
                one = [C for C in X if C not in false_near[L]]+[L]
                keep = [C for C in X if C not in bl]
                key = (frozenset(bl), frozenset(group))
                if key not in best_of:
                    best_of[key] = ends(keep+sorted(group))
                Jm, hJ, pr, dc = best_of[key]
                gs, gj = hX-H(one), hX-hJ
                cls = ("joint pays" if gj >= M else "joint pays, < m" if gj > 0 else "joint does not pay") \
                    if L in Jm else "joint: L stopped by the price" if L in pr else "joint: L below m" if L in dc \
                    else "joint does not pay"
                e.update(gain_swap=round(gs, 2), group=sorted(len(Q) for Q in group),
                         joint_new=sorted(len(Q) for Q in group if Q in Jm), joint_out=sorted(len(C) for C in bl),
                         joint_also_out=sorted(len(C) for C in set(keep)-Jm), gain_joint=round(gj, 2), cls=cls)
            lines.append(e)
        out.append(dict(file=Path(path).name, feeder=name_of(r), tree=label, n=n, wrong=sorted(len(C) for C in set(X)-Tm),
                        missing=lines, seconds=round(time.perf_counter()-t0)))
    return out


def summary(*paths):
    rows = [json.loads(x) for p in paths for x in open(p)]
    depth = lambda t: "8+0" if t.startswith("8") else "6+0" if t.startswith("6") else \
        "5-day start" if "start" in t else "5+1 end" if "end" in t else t
    classes = ["missed", "missed, < m", "stopped by the price", "below m", "no gain", "joint pays", "joint pays, < m",
               "joint: L stopped by the price", "joint: L below m", "joint does not pay"]
    print("Missing true lines of the delivered trees, by class (lines / meters). The first five: no false line in the "
          "way (no line of X crosses it and its node in X is true), so line generation evaluates it at X; the move is "
          "X + L. The joint classes: a false line of X crosses it, or it would sit inside a false line; the move takes "
          "those false lines out and puts the missing true lines that meet them in. Every move is followed by the "
          "end steps that keep or drop lines (prune, the decided step). Missed and joint pays: the true line is kept "
          "and H falls by m or more, a search failure. Stopped by the price, below m: prune or the decided step drop "
          "the true line (the data do not carry it at this depth).\n")
    print("| rows | depth | kind | missing | " + " | ".join(classes) + " |")
    print("| --- | --- | --- | ---: | " + " | ".join("---:" for _ in classes) + " |")
    groups = {}
    for c in rows:
        src = "E7" if c["file"].startswith("e7") else c["file"].split("_")[-1].removesuffix(".jsonl")
        for e in c["missing"]:
            groups.setdefault((src, depth(c["tree"]), e["kind"]), []).append(e)
    for (src, d, k), es in sorted(groups.items()):
        cells = []
        for cl in classes:
            sel = [e for e in es if e["cls"] == cl]
            cells.append("%d / %d" % (len(sel), sum(e["size"] for e in sel)) if sel else "-")
        print("| %s | %s | %s | %d | %s |" % (src, d, k, len(es), " | ".join(cells)))
    print("\nEvery missing line except no gain and below m without a false line in the way:\n")
    print("| rows | case | tree | line | kind | votes | history | crossed by (size) | its node in X | g one swap | "
          "the move: true lines kept of those put in; false lines out; g after the end steps | class |")
    print("| --- | --- | --- | ---: | --- | ---: | --- | --- | --- | ---: | --- | --- |")
    for c in rows:
        for e in c["missing"]:
            if e["cls"] in ("no gain", "below m"):
                continue
            h = ", ".join(k for k in ("added", "swapped_in", "pruned") if e[k]) + \
                (", undecided" if e["undecided"] != "no" else "") or "never a line"
            b = ", ".join("%d%s" % (s, "" if t else " false") for s, t in e["blockers"]) or "-"
            node = "%d meters, %d children%s" % (e["node"], e["children"], "" if e["node_true"] else ", false")
            if "gain_joint" in e:
                g = "%+.1f" % e["gain_swap"]
                j = "%s of %s; %s%s; %+.1f" % (e["joint_new"], e["group"], e["joint_out"],
                                               " (and %s)" % e["joint_also_out"] if e["joint_also_out"] else "",
                                               e["gain_joint"])
            else:
                g, j = "-", "X + L: g %+.1f before, %+.1f after the end steps (node price %.1f)" % (
                    e["gain"], e["gain_end"], e["price"])
            print("| %s | %s | %s | %d | %s | %d | %s | %s | %s | %s | %s | %s |" % (
                c["file"].removesuffix(".jsonl"), c["feeder"].split("_", 3)[-1], c["tree"], e["size"], e["kind"],
                e["votes"], h, b, node, g, j, e["cls"]))


def main():
    if sys.argv[1] == "--summary":
        return summary(*sys.argv[2:])
    out, workers, files = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
    from wrong_cert_check import name_of
    done = set()
    if Path(out).exists():
        done = {(c["file"], c["feeder"]) for c in map(json.loads, open(out))}
    jobs = [(p, json.loads(x)) for p in files for x in open(p) if x.strip()]
    jobs = [(p, r) for p, r in jobs if (Path(p).name, name_of(r)) not in done]
    jobs.sort(key=lambda j: "arms" not in j[1])          # x + 0 rows first (no day to rebuild)
    print(f"{len(jobs)} rows", flush=True)
    with ProcessPoolExecutor(workers) as pool, open(out, "a") as fo:
        futs = {pool.submit(audit, p, r): (p, name_of(r)) for p, r in jobs}
        for fu in as_completed(futs):
            p, name = futs[fu]
            try:
                res = fu.result()
            except Exception as e:
                import traceback
                print(f"{Path(p).name} {name}: FAILED {e!r}\n{traceback.format_exc()}", flush=True)
                continue
            for c in res:
                fo.write(json.dumps(c)+"\n")
            fo.flush()
            print(f"{Path(p).name} {name}: " + "; ".join(
                f"{c['tree']} {len(c['missing'])} missing" for c in res), flush=True)


if __name__ == "__main__":
    main()
