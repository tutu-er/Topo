"""Enumerate the one-meter agreement set and check terminal deletion conditions.

Run after check_reference_pruning.py from topology_study:
  python -B paper/check_agreement_one.py --data-root ROOT --pruning FILE --output new.json

This enumerates the complete set of reduced, metered trees agreeing with
the supplied reference after removing at most one label. It is a
reference-dependent bound, not an estimator. No other case data are used.
"""

from __future__ import annotations

import argparse
from itertools import combinations
import json
import math
from pathlib import Path
import time

import check_fixed_scores as scores
from check_cabinet_derivations import children, initialise_inputs, kept, ordered, singles, tree, valid
from check_local_gaps import score_moves
import check_reference_pruning as pruning
from check_stopped_pairs import records
from ptid.method.mast import restriction

GUARD = 2.e-7


def lifts(y, v, i):
    """All inverse images of a one-leaf restriction. The auxiliary leaf stays at the root."""
    leaf = frozenset({i})
    u = v-leaf
    b = frozenset(g-leaf for g in y if len(g-leaf) >= 2)
    answer = [b]  # direct attachment at the physical root
    if u not in b:
        for node in ordered(b):
            answer.append(frozenset(s|leaf if node <= s else s for s in b))
        for node in ordered(b | singles(u)):
            old = frozenset(s|leaf if node < s else s for s in b)
            answer.append(old | {node|leaf})
        assert len(answer) == len(v)+2*len(b)
    assert len(set(answer)) == len(answer) and y in answer
    return answer


def small_check():
    """Compare to direct restriction of every possible tree up to five meters."""
    total = 0
    for n in range(3, 6):
        v = frozenset(range(n))
        possible = [frozenset(g) for k in range(2, n) for g in combinations(range(n), k)]
        alltrees = [frozenset(a) for k in range(n-1) for a in combinations(possible, k) if valid(a)]
        for i in range(n):
            index = {}
            for t in alltrees:
                key = restriction(t, n, v-{i})
                index.setdefault(key, set()).add(t)
            for t in alltrees:
                assert set(lifts(t, v, i)) == index[restriction(t, n, v-{i})]
                total += 1
    return total


def check(inp, y, saved):
    base, fr = scores.fit(*inp, y)
    v = frozenset(range(inp[0].n))
    assert abs(base["score"]-saved["raw"]) < 1.e-6
    known = {y:(base["score"], base["gap"])}
    owners = {}
    for i in range(len(v)):
        family = lifts(y, v, i)
        key = frozenset(g-{i} for g in y if len(g-{i})>=2)
        for t in family:
            assert frozenset(g-{i} for g in t if len(g-{i})>=2) == key
            assert v not in t and valid(t)
            owners.setdefault(t, []).append(i)
        batch = [t for t in family if t not in known]
        if batch:
            fits = score_moves(inp, y, fr, batch)
            known.update({t:(o, g) for t, (o, g, _) in fits.items()})
    assert set(owners) == set(known)
    candidates = sorted((t for t in known if t != y), key=lambda t:known[t][0])

    def describe(t):
        assert kept(t, y, v) == len(v)-1
        return dict(removed=pruning.supports(y-t), added=pruning.supports(t-y), meters=owners[t],
                    delta=known[t][0]-base["score"], gap=known[t][1]+base["gap"])

    for label, est in saved["estimates"].items():
        x = est["assessed"]
        t = (y - tree(x["missing"])) | tree(x["added"])
        assert (t in known) == (x["kept"] >= len(v)-1)
        if t in known:
            assert abs(known[t][0]-base["score"]-x["delta"]) < 1.e-5
    best = candidates[0]
    leader = describe(best)
    assert min(known[t][0]-known[t][1] for t in candidates[1:]) > known[best][0]+GUARD
    assert all(abs(known[t][0]-base["score"]) > known[t][1]+base["gap"]+GUARD for t in candidates)
    audit = scores.fit(*inp, best)[0]
    assert abs(audit["score"]-known[best][0]) < 1.e-5
    report = dict(candidates=len(candidates), lower=sum(known[t][0]<base["score"] for t in candidates),
                  best=leader, checked=audit["score"]-base["score"])
    if not saved["pruned"]["steps"]:
        return report
    priority = [frozenset(rec["line"]) for rec in saved["certificate"] if rec["margin"] < 0]
    assert priority
    # Sort the lines of each tree by similarity to an offending reference line.
    # Every rejected tree requires a verified negative margin. A surviving
    # example needs nonnegative margins on ALL its optional lines.
    def order(t):
        return sorted(t, key=lambda g:(min(len(g^r) for r in priority), len(g), sorted(g)))

    best_margin = -math.inf
    rejected = 0
    for start in range(0, len(candidates), 64):
        pack = candidates[start:start+64]
        remaining = {t:order(t) for t in pack}
        margin = {t:math.inf for t in pack}
        while remaining:
            tests = []
            for t, lines in remaining.items():
                g = lines.pop(0)
                q = t-{g}
                node = children(t, v)
                par = min((h for h in t|{v} if h>g), key=len)
                d = len(node[par])+len(node[g])-1
                p = .5*math.log(2**d-d-2) if d>9 else 0.
                tests.append((t, q, p))
            batch = list(dict.fromkeys(q for _, q, _ in tests if q not in known))
            if batch:
                fits = score_moves(inp, y, fr, batch)
                known.update({t:(o,g) for t,(o,g,_) in fits.items()})
            for t, q, p in tests:
                benefit = known[q][0]-known[t][0]-p
                assert abs(benefit) > known[q][1]+known[t][1]+GUARD
                margin[t] = min(margin[t], benefit)
                if benefit < 0.:
                    best_margin = max(best_margin, benefit+known[t][1])
                    del remaining[t]
                elif not remaining[t]:
                    del remaining[t]
        for t in pack:
            if margin[t] > 0.:
                report.update(stable=describe(t), least=margin[t])
                break
            rejected += 1
        if "stable" in report:
            break
    if not report.get("stable"):
        assert rejected == len(candidates)
    report.update(rejected=rejected, exclusion=best_margin if rejected else None,
                  refits=len(known), max_gap=max(g for o,g in known.values()))
    return report

def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("data-root", "output", "pruning"):
        parser.add_argument("--"+name, required=True, type=Path)
    parser.add_argument("--progress", type=Path)
    args = parser.parse_args()
    for path in (args.output, args.progress):
        if path and path.exists():
            raise FileExistsError(path)
    small = small_check()
    print("small checks", small, flush=True)
    initialise_inputs(args.data_root)
    archive = json.loads(args.pruning.read_bytes())
    assert archive["script_sha256"] == pruning.sha(pruning.__file__)
    queue = list(zip(records(), archive["cases"], strict=True))
    queue.sort(key=lambda pair:(not pair[1]["pruned"]["steps"],
                                -len(pair[1]["pruned"]["steps"]),
                                pair[1]["estimates"]["XD"]["assessed"]["kept"] == pair[1]["n"]))
    start = time.perf_counter()
    out = []
    failed = []
    for j, ((f, _, _, ts), prior) in enumerate(queue, 1):
        print(j, prior["case"], end=" ", flush=True)
        try:
            inp, scale, *_ = scores.measured(f, None, "passive", None)
            assert scale["obs_sha256"] == prior["digest"] and ts["Y"] == inp[3]
            row = check(inp, ts["Y"], prior)
            row.update(case=prior["case"], digest=prior["digest"])
            if args.progress:
                with args.progress.open("a", encoding="utf8") as s:
                    print(json.dumps(row, default=lambda v:v.item(), allow_nan=False), file=s)
            print(row["candidates"], row["lower"], row.get("rejected"), round(time.perf_counter()-start, 2),
                  flush=True)
            out.append(row)
        except (AssertionError, ValueError, ArithmeticError):
            import traceback
            failed.append((prior["case"], traceback.format_exc()))
            print("FAILED", failed[-1], flush=True)
    if failed:
        raise RuntimeError(failed)
    assert len(out) == 96
    summary = dict(small=small, cases=out, seconds=time.perf_counter()-start,
                   script_sha256=pruning.sha(__file__), pruning_sha256=pruning.sha(args.pruning))
    with args.output.open("x", encoding="utf8") as s:
        json.dump(summary, s, default=lambda v:v.item(), allow_nan=False)


if __name__ == "__main__":
    main()
