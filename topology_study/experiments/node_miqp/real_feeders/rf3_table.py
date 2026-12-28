"""RF3 and RF5's numbers: errors by cause, feeder and length, from rf3_events.py's files (PLAN_RF.md, section 3).

  python rf3_table.py EV.json ...            the counts, and MAST points that each step would bring back
  python rf3_table.py --trace ROWS EV.json   where the search lost each missing line (pool, generated, rejected, removed)

`lost`: customers that MAST loses when only this error is put into the true tree. Errors overlap, so their sum is not the run's loss; the
run's own loss is shared among its errors in proportion to it (column `share`)."""

import collections
import json
import sys
from statistics import median

ORDER = ("search", "limited excitation", "structural price", "random noise", "fixed meter errors", "model mismatch")


def load(files):
    out = {}
    for p in files:
        for r in json.load(open(p, encoding="utf-8")):
            out[r["key"]] = r
    return out


def table(R, small="3.0"):
    pick = lambda e: e["causes"][small]
    print(f"\n{len(R)} runs, limit {small}. Points of MAST accuracy, mean over feeders (a feeder's runs averaged first)")
    F = collections.defaultdict(list)
    for r in R.values():
        x, k, d, _ = r["key"].split("|")[:4]
        lost = r["n"]-r["kept"]
        w = [max(e["lost"], 1) for e in r["events"]]
        share = collections.Counter()
        for e, a in zip(r["events"], w):
            share[pick(e)] += 100*lost/r["n"]*a/sum(w)
        F[x].append((int(d), 100*r["kept"]/r["n"], share, r))
    days = sorted({d for v in F.values() for d, *_ in v})
    head = "  ".join(f"{c.replace('limited ', '').replace('structural ', '')[:12]:>12s}" for c in ORDER)
    print(f"{'':14s} accuracy  {head}")
    mean = lambda v: sum(v)/len(v)
    rows = [(f"{x}", F[x]) for x in F]
    for name, v in rows:
        print(f"{name:14s} {mean([a for _, a, *_ in v]):8.1f}  "+"  ".join(f"{mean([s[c] for _, _, s, _ in v]):12.1f}" for c in ORDER))
    for d in days+["all"]:
        S = [[(a, s) for e, a, s, _ in F[x] if d in (e, "all")] for x in F]
        S = [v for v in S if v]
        print(f"{str(d)+' days':14s} {mean([mean([a for a, _ in v]) for v in S]):8.1f}  "+"  ".join(f"{mean([mean([s[c] for _, s in v]) for v in S]):12.1f}" for c in ORDER))
    n, lines, feeders, cust = collections.Counter(), collections.Counter(), collections.defaultdict(set), collections.Counter()
    kinds = collections.Counter()
    for r in R.values():
        for e in r["events"]:
            c = pick(e)
            n[c] += 1
            lines[c] += len(e["missing"])
            cust[c] += e["lost"]
            feeders[c].add(r["key"].split("|")[0])
            kinds[e["shape"], c] += 1
    print(f"{'cause':20s} errors  missing lines  customers  feeders")
    for c in ORDER:
        if n[c]:
            print(f"{c:20s} {n[c]:6d} {lines[c]:14d} {cust[c]:10d}  {', '.join(sorted(feeders[c]))}")
    print("shape by cause:", {f"{a} / {b}": v for (a, b), v in sorted(kinds.items())})
    ok = [r for r in R.values() if not r["events"]]
    better = [r for r in R.values() if r["events"] and r["best_events"]]
    print(f"runs with the true tree {len(ok)}; runs where a more correct tree scores better by > 0.01: {len(better)} "
          f"({', '.join(r['key']+' +'+format(r['best_gain'], '.2f')+' H, '+str(r['kept'])+' -> '+str(r['best_kept'])+' of '+str(r['n']) for r in better)})")
    d = [r["H_found"]-r["H_true"] for r in R.values() if r["events"]]
    print(f"H of the found less the true tree, wrong runs: {sum(x < -.01 for x in d)} of {len(d)} below 0, median {median(d):.1f}, largest {max(d):.2f}")
    # noise: the wrong runs' errors under other noise, and at half the noise
    E = [e for r in R.values() for e in r["events"] if e["missing"]]
    print(f"errors with missing lines {len(E)}: in 20 other noise draws the truth beats this same error in {mean([e['wins'] for e in E]):.1f} of 20 (half the noise: {mean([e['wins_half'] for e in E]):.1f})")


def trace(rows, R):
    """Where each missing true line was lost. A line that crosses nothing could enter; `never` = in no builder tree, scan or start."""
    out, H = collections.Counter(), collections.Counter()
    for x in open(rows, encoding="utf-8"):
        r = json.loads(x)
        if r["key"] not in R:
            continue
        a, t = r["arms"]["WGT"], lambda L: [tuple(c) for c in L]
        votes = collections.Counter(tuple(sorted(c)) for T in r["builder_trees"].values() for c in set(map(tuple, T)))
        end = set(t(a["tree"]))
        for q in R[r["key"]]["lines"]:
            if q["found"]:
                continue
            c = tuple(q["line"])
            gen = any(c in t(p["added"]) for p in a["passes"])
            held = any(c in t(T) for p in a["passes"] for T in p["log"]["trees"].values())
            rej = any(c in t(p["log"].get("priced", {}).get("rejected_new", [])) for p in a["passes"])
            assert c not in end
            s = "in a pass's tree, later removed" if held else "generated, rejected by the Re-selection" if gen or rej else "only in a builder tree" if votes[c] else "never a candidate"
            out[s] += 1
    print("\nmissing true lines by their way through the search:", dict(out))


def lines(rows, R):
    """The true lines: exact, there with some wrong customers (one found line for one true line, rf5_case.pair), or not there."""
    import os
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from rf5_case import pair
    n, wrong, gone = collections.defaultdict(collections.Counter), [], collections.Counter()
    for x in open(rows, encoding="utf-8"):
        r = json.loads(x)
        if r["key"] not in R:
            continue
        x, _, d = r["key"].split("|")[:3]
        truth = [tuple(q["line"]) for q in R[r["key"]]["lines"]]
        for t, g in zip(truth, pair(truth, [c for c in r["arms"]["WGT"]["tree"] if 2 <= len(c) < r["n"]] if "n" in r else r["arms"]["WGT"]["tree"])[0]):
            s = "exact" if g == t else "some customers wrong" if g else "not there"
            for k in (d+" days", "all"):
                n[k][s] += 1
            if g is None:
                gone[x, len(t)] += 1
            elif g != t:
                wrong.append(len(set(t) ^ set(g)))
    print("true lines:", {k: dict(v) for k, v in n.items()}, f"; wrong customers in a line that is there: median {median(wrong)}")
    print("not there (feeder, customers): runs", dict(gone))


def stopped(rows, R):
    """Node MIQPs of the last pass that stopped at their limit, with the gap left in H."""
    n = collections.Counter()
    worst = collections.defaultdict(list)
    for x in open(rows, encoding="utf-8"):
        r = json.loads(x)
        if r["key"] not in R:
            continue
        L = r["arms"]["WGT"]["solve_log"]
        last = max((s["pass"] for s in L if s["pass"] is not None), default=None)
        for s in L:
            if s["kind"] == "node" and s["pass"] == last and s["pass"] is not None and s["step"] == "generation":
                n["proved" if s["status"] == 2 else "stopped"] += 1
                if s["status"] != 2 and s.get("bound") is not None and s.get("incumbent") is not None:
                    worst[r["key"].split("|")[0]].append(s["incumbent"]-s["bound"])                  # logged in H
        n["runs with a stopped last scan"] += any(s["kind"] == "node" and s["pass"] == last and s["step"] == "generation" and s["status"] != 2 for s in L)
    print("last pass, line generation:", dict(n))
    for x, v in sorted(worst.items()):
        v.sort()
        print(f"  {x}: {len(v)} stopped, gap left in H: median {median(v):.1f}, largest {v[-1]:.1f}")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "--trace":
        R = load(a[2:])
        trace(a[1], R)
        lines(a[1], R)
        stopped(a[1], R)
    else:
        R = load(a)
        for s in ("3.0", "1.0", "4.6"):
            table(R, s)
