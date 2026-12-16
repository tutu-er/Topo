"""Recheck terminal pruning inequalities and compare two known sets of lines.

From topology_study, after check_stop_contrasts.py and check_pair_inversion.py:
  python -B paper/check_reference_pruning.py --data-root ROOT --contrasts FILE --pairs FILE --output new.json

The reference tree is used only for explanation. The restricted comparisons
fix all common lines and never introduce a line outside the two recorded
families. This script cannot select a topology on an unlabelled feeder.
"""

from __future__ import annotations

import argparse
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import time

from check_cabinet_derivations import cabinets, children, initialise_inputs, kept, ordered, tree, valid
import check_fixed_scores as scores
import check_stop_contrasts as stops
from check_stopped_pairs import records
from check_local_gaps import score_moves
import check_pair_inversion as inversion

GUARD = 1.e-5


def supports(groups):
    return list(map(sorted, ordered(groups)))


def price(t, line, v):
    # The deletion exposes the children of the line at its immediate parent.
    parent = min((a for a in t | {v} if line < a), key=len)
    node = children(t, v)
    d = len(node[parent])+len(node[line])-1
    return d, .5*math.log(2**d-d-2) if d > 9 else 0.


def evaluate(inp, y, variants, references):
    v = frozenset(range(inp[0].n))
    source, frame = scores.fit(*inp, y)
    memo = {y:(source["score"], source["gap"])}

    def load_misses(sets):
        plans = [s for s in sets if s not in memo]
        assert len(set(plans)) == len(plans) and all(valid(t) for t in plans)
        if plans:
            values = score_moves(inp, y, frame, plans)
            memo.update({s:(a, gap) for s, (a, gap, _) in values.items()})

    def cost(t):
        load_misses([t])
        return memo[t][0]

    def margins(t):
        load_misses([t-{c} for c in t])
        results = []
        for c in ordered(t):
            d, p = price(t, c, v)
            gain = cost(t-{c})-cost(t)
            margin = gain-p
            gap = memo[t-{c}][1]+memo[t][1]
            assert abs(margin) > gap+GUARD
            results.append(dict(line=sorted(c), d=d, cost=gain, margin=margin, gap=gap))
        return sorted(results, key=lambda r:r["margin"])

    def compare(t):
        assert t in memo
        return dict(kept=kept(t, y, v), delta=cost(t)-cost(y),
                    added=supports(t-y), missing=supports(y-t))

    def transition(initial):
        steps = []
        current = initial
        while True:
            values = margins(current)
            if not values or values[0]["margin"] >= 0.:
                return dict(steps=steps, final=compare(current)), current
            if len(values)>1:
                assert values[0]["margin"]+values[0]["gap"]+GUARD < values[1]["margin"]-values[1]["gap"]
            c = frozenset(values[0]["line"])
            steps.append(values[0])
            current = current-{c}

    def mixed(x):
        # These are all compatible subsets between the intersection and union.
        same, different = x & y, ordered(x ^ y)
        assert len(different) <= 7
        plans = [same | frozenset(w) for k in range(len(different)+1)
                 for w in combinations(different, k) if valid(same | frozenset(w))]
        load_misses(plans)
        plans.sort(key=cost)
        lead = plans[0]
        if len(plans)>1:
            assert min(cost(t)-memo[t][1] for t in plans[1:]) > cost(lead)+GUARD
        in_band = [t for t in plans if cost(t)-cost(lead) <= 4.6]
        assert all(abs(cost(t)-cost(lead)-4.6) > GUARD+memo[t][1]+memo[lead][1] for t in plans)
        hold = [t for t in plans if cost(t) <= cost(x)+GUARD]
        assert all(abs(cost(t)-cost(x)) > GUARD+memo[t][1]+memo[x][1] for t in plans if t != x)
        row = dict(size=len(plans), best=compare(lead), assessed=compare(x),
                   best_signed=max(kept(t, y, v) for t in hold),
                   best_margin=max(kept(t, y, v) for t in in_band))
        if x != y:
            cur = x - cabinets(x)
            secondary = y - cabinets(y)
            for dest, test in (("fix_cabinets", cur | cabinets(y)),
                               ("fix_laterals", secondary | cabinets(x))):
                if valid(test):
                    assert test in plans
                    row[dest] = compare(test)
            row["best_pruned"] = transition(lead)[0]
        return row

    reference = margins(y)
    pruned, _ = transition(y)
    out = dict(raw=cost(y), certificate=reference, pruned=pruned, estimates={})
    results = {}
    for label, item in variants.items():
        x = tree(item["tree"])
        assert x == tree(item["trace"]["after_prune"]) and not item["undecided"]
        before = tree(item["trace"]["after_end"])
        replay, end = transition(before)
        assert end == x and [r["line"] for r in replay["steps"]] == item["pruned"]
        if x not in results:
            results[x] = mixed(x)
        out["estimates"][label] = dict(results[x], replay=replay, before=compare(before))
    hits = []
    if "laterals" in references:
        inputs, = references["laterals"]["observed"]
        for g, rec in zip(ordered(cabinets(y)), inputs["targets"], strict=True):
            assert len(g) == rec["size"]
            for e in rec["edits"]:
                h = g^frozenset(e["part"])
                owners = [tag for tag, arm in variants.items() if h in tree(arm["tree"])]
                if owners or e["bounded"] < 0.:
                    rival = (y-{g}) | {h}
                    assert abs(cost(rival)-cost(y)-e["bounded"]) <= GUARD
                    details = {}
                    for tag in owners:
                        x = tree(variants[tag]["tree"])
                        corrected = (x-{h}) | {g}
                        data = dict(equal=x==rival, both=g in x)
                        if g not in x and valid(corrected):
                            data.update(saving=cost(x)-cost(corrected), kept=kept(corrected, y, v))
                        details[tag] = data
                    hits.append(dict(g=sorted(g), h=sorted(h), wrong=e["bounded"] < 0.,
                                     gap=e["bounded"], owners=details))
    out.update(matching=hits, refits=len(memo), max_gap=max(g for a, g in memo.values()))
    return out

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("pairs", "contrasts", "output", "data-root"):
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--progress", type=Path)
    args = parser.parse_args()
    for path in (args.progress, args.output):
        if path and path.exists():
            raise FileExistsError(path)
    initialise_inputs(args.data_root)
    prior = json.loads(args.contrasts.read_bytes())
    pair_results = json.loads(args.pairs.read_bytes())
    assert prior["script_sha256"] == sha(stops.__file__)
    assert pair_results["script_sha256"] == sha(inversion.__file__)
    reports = {(r["hours"], r["name"]):r for r in pair_results["cases"]}
    out = []
    start = time.perf_counter()
    for j, ((f, xd, xdg, ts), earlier) in enumerate(zip(records(), prior["cases"], strict=True), 1):
        inp, scale, *_ = scores.measured(f, None, "passive", None)
        assert scale["obs_sha256"] == earlier["digest"]
        assert ts["Y"] == inp[3]
        d = evaluate(inp, inp[3], {"XD":xd, "XDG":xdg}, reports[f.hours, f.name])
        for label, record in d["estimates"].items():
            saved = earlier["arms"][label]
            assert saved["kept"] == record["assessed"]["kept"]
            assert abs(earlier["tests"][saved["after"]]["raw"] -
                       d["raw"]-record["assessed"]["delta"]) < GUARD
        d.update(case=earlier["case"], digest=earlier["digest"], n=f.n, hours=f.hours)
        out.append(d)
        if args.progress:
            with args.progress.open("a", encoding="utf8") as stream:
                print(json.dumps(d, default=lambda a:a.item(), allow_nan=False), file=stream)
        if j%8 == 0:
            print(j, d["case"], round(time.perf_counter()-start, 2), flush=True)
    assert len(out) == 96
    summary = dict(cases=out, script_sha256=sha(__file__), contrasts_sha256=sha(args.contrasts),
                   pairs_sha256=sha(args.pairs), seconds=time.perf_counter()-start)
    with args.output.open("x", encoding="utf8") as stream:
        json.dump(summary, stream, default=lambda a:a.item(), allow_nan=False)


if __name__ == "__main__":
    main()
