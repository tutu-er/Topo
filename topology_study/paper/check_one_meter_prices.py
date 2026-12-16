"""Field of line prices under which a fixed reference passes specified local tests.

Run from topology_study after check_agreement_one.py and check_pruning_ceiling.py:
  python -B paper/check_one_meter_prices.py --data-root ROOT --pruning FILE --one FILE --output new.json

This reuses the fixed measurements of the 96 paired development inputs.
No tree is updated. For each distinct reference or recorded endpoint, tabulate
the exact one-meter competitors by line count and type of placement. A common
price change then requires only scalar arithmetic on these minima.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
import math
from pathlib import Path
import time

import check_agreement_one as one
from check_cabinet_derivations import initialise_inputs, kept, valid
import check_fixed_scores as scores
from check_local_gaps import score_moves
import check_pruning_ceiling as ceiling
import check_reference_pruning as pruning
from check_stopped_pairs import records

TOL = 2.e-7


def deletion_margins(inp, v, t):
    """Per-line admissibility on a lower-scoring, fixed neighbouring support."""
    source, frame = scores.fit(*inp, t)
    fits = score_moves(inp, t, frame, [t-{g} for g in t])
    rows = []
    for g in t:
        cost, gap, _ = fits[t-{g}]
        d, charge = pruning.price(t,g,v)
        margin = cost-source["score"]-charge
        assert abs(margin) > gap+source["gap"]+TOL
        rows.append(dict(line=sorted(g), d=d, cost=cost-source["score"], charge=charge, margin=margin))
    return sorted(rows,key=lambda a:a["margin"])


def compare(inp, v, y, x, expected):
    base, frame = scores.fit(*inp, x)
    assert abs(base["score"]-expected) < 1.e-5
    values = {x:(0., 0.)}
    direct = set()
    owners = {}
    for i in sorted(v):
        family = one.lifts(x, v, i)
        # If there is a cluster of n-1 leaves, attaching i under it
        # would erase the restricted all-other cluster. No such case occurs.
        assert v-{i} not in x
        destinations = set(ceiling.polish(x, v, i))
        assert destinations <= set(family)
        direct.update(destinations)
        todo = [s for s in family if s not in values]
        if todo:
            batch = score_moves(inp, x, frame, todo)
            values.update({s:(o-base["score"], g+base["gap"]) for s, (o,g,_) in batch.items()})
        for s in family:
            if s != x:
                owners.setdefault(s, []).append(i)
    direct.discard(x)
    del values[x]
    assert set(values) == set(owners) and direct <= set(values)
    assert all(abs(len(t)-len(x)) <= 1 for t in values)
    assert all(abs(h)>gap+TOL for h,gap in values.values())
    assert (y in values) == (kept(x, y, v) == len(v)-1)
    order = sorted(values, key=lambda t:values[t][0])
    kept0 = kept(x, y, v)

    def report(t):
        assert valid(t)
        value, gap = values[t]
        return dict(removed=pruning.supports(x-t), added=pruning.supports(t-x),
                    meters=owners[t], direct=t in direct, slope=len(t)-len(x),
                    delta=value, error=gap, kept=kept(t, y, v))

    def minimum(candidates):
        if not candidates:
            return None
        a = candidates[0]
        # Some new lines have zero fitted coefficients. Several competitors
        # can then tie. Bounds on a minimum need no unique minimizer.
        lo = min(values[t][0]-values[t][1] for t in candidates)
        hi = values[a][0]+values[a][1]
        assert hi-lo < TOL
        near = sum(values[t][0]-values[t][1] <= hi+TOL for t in candidates)
        return dict(report(a), lower_bound=lo, upper_bound=hi, near=near)

    def subset(test):
        selected = [t for t in order if test(t)]
        return dict(size=len(selected), lower=sum(values[t][0]<0. for t in selected), best=minimum(selected))

    slopes = {str(k):subset(lambda s:len(s)-len(x)==k) for k in (-1,0,1)}
    destinations = subset(lambda s:s in direct)
    subdivision = subset(lambda s:s not in direct)
    assert destinations["size"]+subdivision["size"] == len(values)
    assert slopes["1"]["size"] == sum(len(t)>len(x) for t in values if t not in direct)
    lower = [t for t in order if values[t][0]<0.]
    changing = Counter()
    if x != y:
        for t in lower:
            improvement = kept(t, y, v)-kept0
            assert abs(improvement) <= 1
            changing[str(improvement)] += 1
    better = []
    if x != y:
        for t in lower:
            test = deletion_margins(inp, v, t)
            better.append(dict(report(t), worst=test[0], failing=sum(z["margin"]<0 for z in test)))
    top = minimum(order)
    t = order[0]
    assert abs(scores.fit(*inp,t)[0]["score"]-base["score"]-top["delta"]) < 1.e-5
    return dict(lines=len(x), kept=kept0, size=len(values), lower=len(lower), best=top,
                direct=destinations, subdivision=subdivision, slopes=slopes, changes=changing, better=better,
                max_error=max(g for h,g in values.values()))


def restrictions(prior, reference):
    # Replacing a cabinet boundary preserves line count. Only negative
    # reversals or ties could obstruct local optimality. The pair archive
    # has already resolved all the signs strictly.
    bad_child = sum(e["wrong"] for e in prior["matching"])
    same = reference["slopes"]["0"]["lower"]
    lower = -reference["slopes"]["1"]["best"]["delta"]
    fewer = reference["slopes"]["-1"]["best"]
    upper = fewer["delta"] if fewer else None
    removal = min(a["cost"] for a in prior["certificate"])
    terminal = min(a["margin"] for a in prior["certificate"])
    rule = min(upper, terminal) if fewer else terminal
    bare = min(upper, removal) if fewer else removal
    return dict(child=bad_child, same=same, left=lower, right=upper,
                drop=removal, terminal=terminal, uncharged=bare, charged=rule)


def interval_summary(cases, limit):
    """All possible maximal sets including endpoint ties. Avoid rounded breakpoints."""
    valid = []
    for row in cases:
        check = row["conditions"]
        if check["child"] or check["same"]:
            continue
        a = check["left"]
        assert a > -row["beta"]
        b = check[limit]
        if b >= a:
            valid.append((row["case"],a,b))
    edges = sorted(set(a for k,a,b in valid) | set(b for k,a,b in valid))
    assert min(b-a for a,b in zip(edges,edges[1:])) > 1.e-6
    def active(z):
        return [k for k,a,b in valid if a<=z<=b]
    bounds = [(a,b,active(.5*(a+b))) for a,b in zip(edges,edges[1:])]
    best = max(len(active(z)) for z in edges)
    ranges = [[a,b,x] for a,b,x in bounds if len(x) == best]
    assert ranges
    return dict(individual=len(valid), at_zero=active(0.), best=best, plateaus=ranges)


def main():
    if not __debug__:
        raise RuntimeError("Please use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("pruning","one","data-root","output"):
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--progress", type=Path)
    args = parser.parse_args()
    for path in (args.output, args.progress):
        if path and path.exists():
            raise FileExistsError(path)
    prev = json.loads(args.pruning.read_bytes())
    near = json.loads(args.one.read_bytes())
    assert near["pruning_sha256"] == pruning.sha(args.pruning)
    assert near["script_sha256"] == pruning.sha(one.__file__)
    assert prev["script_sha256"] == pruning.sha(pruning.__file__)
    local = {r["case"]:r for r in near["cases"]}
    assert len(local) == len(near["cases"]) == len(prev["cases"]) == 96
    initialise_inputs(args.data_root)
    results, failed = [], []
    start = time.perf_counter()
    for (f, _, _, ts), prior in zip(records(), prev["cases"], strict=True):
        case = prior["case"]
        print(case, end=" ", flush=True)
        try:
            n = prior["n"]
            v = frozenset(range(n))
            y = ts["Y"]
            inp, scale, *_ = scores.measured(f, None, "passive", None)
            assert scale["obs_sha256"] == prior["digest"] == local[case]["digest"]
            assert y == inp[3]
            by_tree = {y:0}
            states = [compare(inp, v, y, y, prior["raw"])]
            refs = states[0]
            assert refs["lower"] == local[case]["lower"] and refs["size"] == local[case]["candidates"]
            assert abs(refs["best"]["delta"]-local[case]["best"]["delta"]) < 1.e-5
            arms = {}
            for tag, run in prior["estimates"].items():
                rec = run["assessed"]
                x = ceiling.endpoint(y, rec)
                if x not in by_tree:
                    by_tree[x] = len(states)
                    states.append(compare(inp, v, y, x, prior["raw"]+rec["delta"]))
                arms[tag] = by_tree[x]
                assert states[arms[tag]]["kept"] == rec["kept"]
            item = dict(case=case, digest=prior["digest"], n=n, hours=prior["hours"],
                        beta=math.log(inp[0].N)-1.96, conditions=restrictions(prior, refs),
                        arms=arms, states=states)
            if args.progress:
                with args.progress.open("a", encoding="utf8") as stream:
                    print(json.dumps(item, default=lambda a:a.item(), allow_nan=False), file=stream)
            results.append(item)
            print(len(states), item["conditions"]["same"], round(time.perf_counter()-start,1),flush=True)
        except (AssertionError, ValueError, ArithmeticError, TypeError):
            import traceback
            failed.append((case, traceback.format_exc()))
            print("failed",failed[-1],flush=True)
    if failed:
        raise RuntimeError(failed)
    limits = {key:interval_summary(results, key) for key in ("charged","uncharged")}
    out = dict(cases=results, limits=limits, seconds=time.perf_counter()-start, script_sha256=pruning.sha(__file__),
               pruning_sha256=pruning.sha(args.pruning), one_sha256=pruning.sha(args.one),
               ceiling_sha256=pruning.sha(ceiling.__file__))
    with args.output.open("x", encoding="utf8") as file:
        json.dump(out, file, default=lambda a:a.item(), allow_nan=False)


if __name__ == "__main__":
    main()
