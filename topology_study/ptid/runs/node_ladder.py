"""N9, the identification ladder (experiments/node_miqp/README.md): on N8's 80 feeders, the share of root lines
identified by the basic method, by the proposed method, and by the proposed method with one probing day.

Rungs (same feeders, same 8-day history):
  best builder's tree   the best of the nine tree builders (volt_m), no certificate;
  basic                 Algorithm 1 without the node MIQP (N8 arm B), certified by its pool labels;
  proposed              with the node MIQP, the line swap and gamma = 0.5 (N8 arm D), certified by the node flip test;
  proposed + one day    D's tree, then one more day: passive (no order), greedy3 (N4's caps, 20 CNY per hour and 100
                        per day) or greedy6 (40 and 200), with N6's procedure (node_probe.day, unchanged).
Rungs 1-3 are N8's saved rows; only the last is run here.

The probing question is the root node of D's tree. When the tree's largest line contains other lines of the tree (a
line at a junction, not a lateral), it is taken out (flat = the rest; its parent is the root) and the question is which
union of the root's children it should be; otherwise flat = D's tree and the question is whether the root holds a
line. (Changed after a try on 3 feeders, before the run: the first rule, the largest line over half the meters,
missed a root-level line of exactly half the meters and asked at an inner node. The try's rows are not results.
Fixed after 34 rows: the code asked at the widest node of flat, which in 3 chain feeders was the inner root line
(more children than the root once the outer line is out); it now asks at the root, as written above, and those 3
rows were run again. Their outcomes were not looked at before the fix; the other rows are unchanged, since there the
widest node was the root.) The node MIQP and its flip test on flat with the
history (node_scan): a decided question (present or absent) is not probed and keeps D's outcome in every arm, as in
the method; an open one gets each arm's day, then node_scan again on all the data. The final tree is flat plus the
best union when it beats flat (no price when it replaces D's line; the extended price gamma ln(2^c - c - 2) when D's
tree had no line there). Every true root line in the final tree gets the node flip test on all the data (node_label).

Measures, over root lines with positive true evidence (as in N7 and N8): identified = in the final tree and decided
by its certificate; found = in the final tree. Wrong = a decided line over half the meters that is not a true line.

Registered before the run (2026-11-28, after N8, before any N9 row; N8's rows for rungs 1-3 were known: B's pool labels
certify 0 of 87 root lines, D's flip test 35):
  1. One probing day certifies more root lines than a passive day: greedy3 and greedy6 each against passive, two-sided
     sign test on the lines certified by one arm only, pooled over both layouts, p < 0.05.
  2. The certified share rises along the ladder: basic < proposed < proposed + greedy6.
  3. Probing adds no wrong decision: no arm decides a wrong line over half the meters, controls included, beyond the 2
     decided in N8 (those questions start decided, so they are not probed).
  4. The greedy days lose no root line: the found share after greedy3 and after greedy6 is at least D's.

Run from topology_study:
    python -m ptid.runs.node_ladder run --workers 8      # experiments/node_miqp/ladder.jsonl (resumable)
    python -m ptid.runs.node_ladder summary
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from math import comb, log
from pathlib import Path
import time

import numpy as np

from ptid.method.sets import basis, canonical, children
from ptid.runs import node_confirm
from ptid.runs.node_probe import BASE_KW, day
from ptid.runs.node_probe_roots import CAPS
from ptid.runs.node_study import (Simulator, model_of, node_label, node_scan, read_rows, root_lines, truth,
                                  write_row)

HERE = Path(__file__).resolve().parents[2]/"experiments"/"node_miqp"
OUT = HERE/"ladder.jsonl"
ARMS = ("passive", "greedy3", "greedy6")
GAMMA, SECONDS = .5, 60.


def question(tree):
    """(flat, the line taken out or None): the tree's largest line leaves it when it contains another line of the
    tree. The largest line's parent is the root; the question is asked there (root_of)."""
    tree = canonical(tree)
    L = max(tree, key=lambda C: (len(C), C)) if tree else None
    if L is None or not any(set(C) < set(L) for C in tree):
        return tree, None
    return canonical(C for C in tree if C != L), L


def root_of(model, flat):
    """The root node of flat (all meters) and its children."""
    kids = children(canonical([*basis(model.leaves), *flat]), model.leaves)
    node = max(kids, key=len)
    return node, list(kids[node])


def final_tree(model, flat, scan, replaces, K=9, gamma=GAMMA, info=None):
    """flat plus the scan's best union when it beats flat by the price: 0 when it replaces D's line, else the
    wide-node price gamma ln(2^c - c - 2) of the root's c children when c > K (0 at a narrower root, as everywhere in
    Algorithm 1; until 2026-12-02 it was charged at every root). gamma: Settings.root_gamma in Algorithm 1's end steps
    (2026-12-13; until then always GAMMA). info: a dict that gets the decision's terms (phase N, logging only)."""
    if scan["line"] is None or scan["gain"] is None:
        if info is not None:
            info.update(line=None, gain=scan.get("gain"), need=None, children=None, added=False)
        return flat
    c = len(root_of(model, flat)[1])
    need = 0. if replaces or c <= K else gamma*log(2**c-c-2)
    if info is not None:
        info.update(line=list(scan["line"]), gain=float(scan["gain"]), need=float(need), children=c,
                    added=bool(scan["gain"] > need))
    return canonical([*flat, tuple(scan["line"])]) if scan["gain"] > need else flat


def outcome(model, tree, true, roots, n):
    """found, certified per root line; decided wrong lines over half the meters."""
    tree = [tuple(C) for C in tree]
    found = [rl in set(tree) for rl in roots]
    cert = [bool(ok) and node_label(model, tree, rl, SECONDS)["decision"] == "decided" for rl, ok in zip(roots, found)]
    wrong = [list(C) for C in set(tree)-set(true)
             if len(C) > n/2 and node_label(model, tree, C, SECONDS)["decision"] == "decided"]
    return dict(tree=[list(C) for C in tree], found=found, certified=cert, wrong=wrong)


def one(f, D_tree):
    t0 = time.perf_counter()
    sim = Simulator(f)
    hist = sim.history()
    model, _ = model_of(hist)
    true, _, _ = truth(f)
    roots = root_lines(f)
    flat, L = question([tuple(C) for C in D_tree])
    node, kids = root_of(model, flat)
    start = node_scan(model, flat, SECONDS, node=node)
    row = dict(feeder=f.name, replaced=None if L is None else list(L), at_root=len(node) == f.n, children=len(kids),
               start=start, probed=start["decision"] == "open", arms={})
    if row["probed"]:
        S0 = frozenset(a for a, kid in enumerate(kids) if start["line"] and set(kid) <= set(start["line"]))
        for arm in ARMS:
            data, log_ = day(f, sim, hist, flat, kids, S0, arm, None, SECONDS, CAPS.get(arm), node)
            end_model, _ = model_of(data)
            end = node_scan(end_model, flat, SECONDS, node=node)
            tree = final_tree(end_model, flat, end, L is not None)
            row["arms"][arm] = dict(end=end, **outcome(end_model, tree, true, roots, f.n),
                                    cost=sum(e["cost"] for e in log_), hours=sum(e["order"] is not None for e in log_),
                                    homes=sum(len(e["order"] or {}) for e in log_),
                                    kwh=sum(abs(a) for e in log_ for a in (e["order"] or {}).values())*BASE_KW)
    row["seconds"] = time.perf_counter()-t0
    return row


def run(args):
    out = Path(args.out)
    done = {r["feeder"] for r in read_rows(out)}
    n8 = {r["feeder"]["name"]: r for r in read_rows(args.confirm)}
    todo = [f for f in node_confirm.instances(tuple(node_confirm.LAYOUTS), node_confirm.SEEDS)
            if f.name not in done and f.name in n8][:args.limit or None]
    print(f"{len(todo)} feeders to run ({len(done)} done) -> {out}", flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        jobs = {pool.submit(one, f, n8[f.name]["arms"]["D"]["tree"]): f for f in todo}
        for job in as_completed(jobs):
            row = job.result()
            write_row(out, row)
            print(f"{row['feeder'][:60]}: start {row['start']['decision']}; "
                  + ", ".join(f"{k} found {v['found']} cert {v['certified']} wrong {len(v['wrong'])} "
                              f"({v['cost']:.0f} CNY)" for k, v in row["arms"].items())
                  + f"; {row['seconds']/60:.0f} min", flush=True)


def sign_p(a, b):
    n = a+b
    return min(1., 2*sum(comb(n, i) for i in range(min(a, b)+1))/2**n) if n else 1.


def lines_of(n8, ladder):
    """One record per root line with positive true evidence: the rungs' (found, certified)."""
    out = []
    for name, r in n8.items():
        lad = ladder.get(name)
        for i, x in enumerate(r["roots"]):
            if x["evidence"] <= 0:
                continue
            B, D = r["arms"]["B"], r["arms"]["D"]
            rec = dict(layout=node_confirm.layout_name(r["feeder"]), share=x["share"], ran=lad is not None,
                       rung={"best builder's tree (volt_m)": ("volt_m" in x["builders"], False),
                             "pool of nine builders": (x["in_pool"], False),
                             "basic (no node MIQP)": (B["found"][i], B["labels"][i] == "decided"),
                             "proposed": (D["found"][i], D["node_labels"][i] == "decided")})
            for arm in ARMS:
                if lad is None:
                    continue
                a = lad["arms"].get(arm) if lad["probed"] else None
                rec["rung"][f"proposed + {arm} day"] = ((a["found"][i], a["certified"][i]) if a else
                                                        rec["rung"]["proposed"])
            out.append(rec)
    return out


def summary(args):
    n8 = {r["feeder"]["name"]: r for r in read_rows(args.confirm)}
    rows = read_rows(args.out)
    ladder = {r["feeder"]: r for r in rows}
    print(f"{len(rows)} of {len(n8)} feeders run from {args.out}; {sum(r['probed'] for r in rows)} root questions "
          f"open after the history and probed; {sum(not r['at_root'] for r in rows)} questions not at the root\n")
    lines = [x for x in lines_of(n8, ladder) if x["ran"]]
    rungs = list(lines[0]["rung"]) if lines else []
    groups = {"both layouts": lines, **{f"layout {k}": [x for x in lines if x["layout"] == k] for k in node_confirm.LAYOUTS},
              "over half the meters (EU LV class)": [x for x in lines if x["share"] > .5]}
    print("Root lines identified (in the final tree and certified) / found (in the final tree):\n")
    print("| method | " + " | ".join(f"{k} ({len(g)})" for k, g in groups.items()) + " |")
    print("| --- |" + " ---: |"*len(groups))
    for k in rungs:
        cells = []
        for g in groups.values():
            f = 100*np.mean([x["rung"][k][0] for x in g]) if g else float("nan")
            c = 100*np.mean([x["rung"][k][1] for x in g]) if g else float("nan")
            cells.append(f"{c:.0f}% / {f:.0f}%" if k not in rungs[:2] else f"- / {f:.0f}%")
        print(f"| {k} | " + " | ".join(cells) + " |")
    probed = [r for r in rows if r["probed"]]
    print("\n| day | mean CNY per probed feeder | hours with orders | homes ordered | kWh | decided wrong lines |")
    print("| --- | ---: | ---: | ---: | ---: | ---: |")
    for arm in ARMS:
        a = [r["arms"][arm] for r in probed]
        if a:
            print(f"| {arm} | {np.mean([x['cost'] for x in a]):.0f} | {np.mean([x['hours'] for x in a]):.1f} | "
                  f"{np.mean([x['homes'] for x in a]):.1f} | {np.mean([x['kwh'] for x in a]):.1f} | "
                  f"{sum(len(x['wrong']) for x in a)} |")

    print("\nRegistered predictions:")
    cert = lambda x, k: x["rung"][k][1]
    ok1 = True
    for arm in ("greedy3", "greedy6"):
        k, p0 = f"proposed + {arm} day", "proposed + passive day"
        a = sum(cert(x, k) and not cert(x, p0) for x in lines)
        b = sum(cert(x, p0) and not cert(x, k) for x in lines)
        ok1 &= a > b and sign_p(a, b) < .05
        print(f"  1. {arm} against passive: certified by {arm} only {a}, by passive only {b}, p = {sign_p(a, b):.3g}")
    print(f"     -> {'met' if ok1 else 'NOT met'}")
    share = {k: np.mean([cert(x, k) for x in lines]) for k in rungs} if lines else {}
    seq = ["basic (no node MIQP)", "proposed", "proposed + greedy6 day"]
    ok2 = all(share.get(seq[i], 0) < share.get(seq[i+1], 0) for i in range(2))
    print("  2. certified share: " + ", ".join(f"{k} {100*share.get(k, 0):.0f}%" for k in seq)
          + f" -> {'met' if ok2 else 'NOT met'}")
    new_wrong = sum(len(r["arms"][a]["wrong"]) for r in probed for a in ARMS)
    print(f"  3. wrong lines decided after a probing day (controls included): {new_wrong} "
          f"-> {'met' if new_wrong == 0 else 'NOT met'}")
    found = {k: sum(x["rung"][k][0] for x in lines) for k in rungs}
    ok4 = all(found.get(f"proposed + {a} day", -1) >= found.get("proposed", 0) for a in ("greedy3", "greedy6"))
    print(f"  4. found: proposed {found.get('proposed')}, + greedy3 {found.get('proposed + greedy3 day')}, "
          f"+ greedy6 {found.get('proposed + greedy6 day')} -> {'met' if ok4 else 'NOT met'}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("command", choices=("run", "summary"))
    p.add_argument("--out", default=str(OUT))
    p.add_argument("--confirm", default=str(HERE/"confirm.jsonl"))
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--limit", type=int, default=0, help="run only the first N feeders (a try)")
    args = p.parse_args()
    run(args) if args.command == "run" else summary(args)


if __name__ == "__main__":
    main()
