"""Bound every one-line addition, deletion and replacement around the reference.

From topology_study after check_reference_pruning.py:
  python -B paper/check_reference_lines.py --data-root ROOT --pruning FILE --output new.json

All old coefficients may change within the original boxes. The fixed reference
makes the exhaustive comparisons possible. They are not a new estimator.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
import math
from pathlib import Path
import time

import numpy as np

from check_cabinet_derivations import children, initialise_inputs, kept, ordered, valid
import check_fixed_scores as scores
import check_insertion_envelopes as envelopes
from check_local_gaps import score_moves
import check_reference_pruning as pruning
from check_stopped_pairs import records

ROUND = 1.e-5


def supports(model, v, old, frame, omitted):
    """Bound every admissible union once at its unique parent in old."""
    small, small_width = [], []
    counts = Counter()
    lists = {}
    for node, kids in children(old,v).items():
        d = len(kids)
        if d < 3:
            continue
        target = 0
        if omitted and omitted<node:
            bits = [i for i,g in enumerate(kids) if g<=omitted]
            if len(bits)>=2:
                assert frozenset.union(*(kids[i] for i in bits)) == omitted
                target = sum(1<<j for j in bits)
        counts[d] += 2**d-d-2-int(bool(target))
        if d<=9:
            ids = np.arange((1<<d)-1)
            ids = ids[(np.bitwise_count(ids)>=2)&(ids!=target)]
            small.extend(envelopes.sets_of(kids,ids))
            small_width.extend([d]*len(ids))
        else:
            n = 0
            for masks, upper, _, _ in envelopes.upper_blocks(model,frame,kids):
                keep = masks!=target
                n += int(keep.sum())
                lists.setdefault(d,[]).append((upper[keep],masks[keep],kids))
            assert n == 2**d-d-2-int(bool(target))
    assert len(set(small))==len(small) and omitted not in small
    if small:
        lo, high, _ = scores.interval(model,frame,small)
        assert max(lo-high) < ROUND
        widths = np.array(small_width)
        for d in set(small_width):
            idx = np.flatnonzero(widths==d)
            lists.setdefault(d,[]).append((high[idx],idx,None))
    assert set(lists)==set(counts)
    return counts, lists, small


def check_group(inp, y, v, old, value, frame, blocks, small, base, beta, omitted):
    """Tighten the largest upper bounds until the maximum and all negative differences close."""
    sizes = [len(q[0]) for q in blocks]
    upper = np.concatenate([q[0] for q in blocks])
    assert len(upper) and np.isfinite(upper).all()
    idx = np.argsort(-upper)
    ends = np.cumsum(sizes)
    remove = value["score"]-base["score"]
    target = beta+remove
    cache = {}
    close = []
    best = -math.inf
    pos = 0
    while pos<len(idx):
        # After a deletion, retain every potentially cheaper replacement.
        level = min(best,target) if omitted else best
        if upper[idx[pos]] < level-ROUND:
            break
        chosen = idx[pos:pos+16]
        if pos:
            chosen = chosen[upper[chosen]>=level-ROUND]
        assert len(chosen)
        plans = {}
        for i in chosen:
            block = int(np.searchsorted(ends,i,side="right"))
            _, masks, kids = blocks[block]
            bit = int(masks[i-(ends[block-1] if block else 0)])
            g = small[bit] if kids is None else envelopes.sets_of(kids,[bit])[0]
            assert g!=omitted and g not in old and g not in plans and g not in cache
            assert valid(old|{g})
            plans[g] = i
        fits = score_moves(inp, old, frame, [old|{g} for g in plans])
        for g,i in plans.items():
            h, gap, _ = fits[old|{g}]
            gain = value["score"]-h+beta
            diff = h-base["score"]
            assert gain-frame.gap <= upper[i]+ROUND
            if abs(diff)<=ROUND+gap+base["gap"]:
                other = scores.fit(*inp, old|{g})[0]
                alternate = other["score"]-base["score"]
                assert abs(diff-alternate) < 1.e-7 and abs(alternate)>2.e-7+other["gap"]+base["gap"]
                assert abs(diff)>2.e-7+gap+base["gap"]
                close.append(dict(line=sorted(g), delta=diff, direct=alternate,
                                  error=gap+base["gap"]+other["gap"]))
            cache[g] = (gain, gap, diff)
            best = max(best, gain-frame.gap)
        pos += len(chosen)
    g = max(cache,key=lambda a:cache[a][0])
    lower = cache[g][0]-frame.gap
    hi = max(z[0]+z[1] for z in cache.values())
    assert hi-lower<ROUND
    assert pos==len(idx) or upper[idx[pos]]<lower-ROUND
    if omitted:
        assert pos==len(idx) or upper[idx[pos]]<target-ROUND
    newer = old|{g}
    return dict(count=len(upper), refit=pos, chosen=sorted(g), raw=cache[g][0], close=close,
                error=hi-lower, delta=cache[g][2], kept=kept(newer,y,v),
                lower=sum(z[2]<0. for z in cache.values()) if omitted else None)


def check(inp, y, prior):
    model = inp[0]
    beta = math.log(model.N)-1.96
    v = frozenset(range(model.n))
    reference = {frozenset(x["line"]):x for x in prior["certificate"]}
    assert set(reference)==set(y)
    base, zero = scores.fit(*inp,y)
    assert abs(base["score"]-prior["raw"])<ROUND
    additions, swaps = [], []
    for line in [None,*ordered(y)]:
        old = y-{line} if line else y
        value, fr = scores.fit(*inp,old) if line else (base,zero)
        if line:
            assert abs(value["score"]-base["score"]-reference[line]["cost"])<ROUND
        assert max(value["gap"],base["gap"]) < 1.e-6
        counts, lists, small = supports(model,v,old,fr,line)
        assert sum(counts.values()) == sum(2**len(k)-len(k)-2 for k in children(old,v).values()
                                           if len(k)>=3)-int(bool(line))
        if line:
            blocks = [b for w in lists.values() for b in w]
            rec = check_group(inp,y,v,old,value,fr,blocks,small,base,beta,line)
            assert rec["count"]==sum(counts.values())
            rec.update(removed=sorted(line), exposed=reference[line]["d"])
            swaps.append(rec)
        else:
            for d, blocks in lists.items():
                rec = check_group(inp,y,v,old,value,fr,blocks,small,base,beta,None)
                assert rec["count"]==counts[d]
                rec.update(width=d, charge=.5*math.log(2**d-d-2) if d>9 else 0.)
                additions.append(rec)
    for family in (additions,swaps):
        best = min(family,key=lambda z:z["delta"])
        other = (y-{frozenset(best.get("removed",[]))})|{frozenset(best["chosen"])}
        rec = scores.fit(*inp,other)[0]
        assert abs(rec["score"]-prior["raw"]-best["delta"]) < ROUND
    return dict(case=prior["case"], digest=prior["digest"], beta=beta, n=model.n, hours=prior["hours"],
                additions=additions, swaps=swaps, max_error=max(a["error"] for a in additions+swaps))


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("data-root","pruning","output"):
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--progress", type=Path)
    args = parser.parse_args()
    for path in (args.progress, args.output):
        if path and path.exists():
            raise FileExistsError(path)
    initialise_inputs(args.data_root)
    prev = json.loads(args.pruning.read_bytes())
    assert prev["script_sha256"] == pruning.sha(pruning.__file__)
    out = []
    start = time.perf_counter()
    for (f, _, _, ts), prior in zip(records(),prev["cases"],strict=True):
        print(prior["case"],end=" ",flush=True)
        inp, scale, *_ = scores.measured(f,None,"passive",None)
        assert scale["obs_sha256"] == prior["digest"] and inp[3]==ts["Y"]
        row = check(inp, ts["Y"], prior)
        out.append(row)
        if args.progress:
            with args.progress.open("a",encoding="utf8") as stream:
                print(json.dumps(row, default=lambda a:a.item(), allow_nan=False),file=stream)
        print(sum(z["count"] for z in row["swaps"]),sum(z["lower"] for z in row["swaps"]),
              min(round(z["delta"],3) for z in row["additions"]), round(time.perf_counter()-start,1),flush=True)
    assert len(out)==96
    summary = dict(cases=out, script_sha256=pruning.sha(__file__), pruning_sha256=pruning.sha(args.pruning),
                   seconds=time.perf_counter()-start)
    with args.output.open("x",encoding="utf8") as stream:
        json.dump(summary,stream,default=lambda a:a.item(),allow_nan=False)


if __name__ == "__main__":
    main()
