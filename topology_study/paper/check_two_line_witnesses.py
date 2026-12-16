"""Test cheaper fixed witnesses with two insertions, two deletions or a merger.

From topology_study, after check_price_limits.py:
  python -B paper/check_two_line_witnesses.py --data-root ROOT --limits FILE --output new.json

For each known reference consider two compatible additions at the same
junction (including nested pairs), any two deletions, or replacing two
groups by their union. Retain improvements on the best preceding witness
or the reference, whichever is better. No identification algorithm is run.
"""

from __future__ import annotations

import argparse
from itertools import combinations
import json
import math
from pathlib import Path
import time

import numpy as np

import check_all_releases as exhaustive
from check_cabinet_derivations import children, feeder, initialise_inputs, kept, ordered, rows, valid
import check_fixed_scores as scores
import check_insertion_envelopes as ins
from check_local_gaps import score_moves
import check_parent_competitors as comp
import check_passive_replication as passive
import check_price_limits as limits
import check_reference_pruning as pruning

PAD = 1.e-5


def pair_options(inp,y,fr,kids,cut):
    d = len(kids)
    if d<=7:
        plans,stats = comp.candidates(inp,y,fr,kids,cut)
        return plans,stats["counts"],0
    diag,grad,edges,kernel,_ = comp.moments(inp[0],fr,kids)
    g,block = comp.subsets(d,diag,grad,edges,kernel)
    level = cut-fr.gap-2*comp.RIDGE-PAD
    assert level>1.
    linear,axis,bad = exhaustive.axes(g,block,level)
    plans = {}
    for stream in (comp.screen(d,edges,kernel,linear,axis),exhaustive.exception_batches(1<<d,bad)):
        for batch in stream:
            for j in range(0,len(batch),2048):
                part = batch[j:j+2048]
                upper = comp.upper_pairs(g,block,edges,kernel,part)+fr.gap+2*comp.RIDGE
                for k in np.flatnonzero(upper>=cut-PAD):
                    pair = frozenset(ins.sets_of(kids,part[k]))
                    assert len(pair)==2
                    plans[pair] = upper[k]
    return plans,comp.totals(d),len(bad)


def inspect(inp,r):
    y = inp[3]
    v = frozenset(range(inp[0].n))
    base,fr = scores.fit(*inp,y)
    beta = math.log(inp[0].N)-1.96
    start = min(0.,r["value"])
    jobs = {}
    drops = merged = 0
    for a,b in combinations(ordered(y),2):
        left = y-{a,b}
        jobs[left] = np.inf
        drops += 1
        if a|b not in y and a|b!=v and valid(left|{a|b}):
            jobs[left|{a|b}] = np.inf
            merged += 1
    assert len(jobs)==drops+merged
    count = np.zeros(2,dtype=int)
    fallback = 0
    for kids in children(y,v).values():
        if len(kids)<4:
            continue
        plans,counts,bad = pair_options(inp,y,fr,kids,2*beta-start)
        fallback += bad
        count += counts
        for q,bound in plans.items():
            t = y|q
            assert t not in jobs and valid(t)
            jobs[t] = bound
    items = list(jobs)
    best = start
    leader = None
    beating = 0
    for i in range(0,len(items),96):
        for t,(value,err,_) in score_moves(inp,y,fr,items[i:i+96]).items():
            delta = value-base["score"]
            assert err+fr.gap<PAD
            assert -delta+2*beta<=jobs[t]+PAD
            if delta<start-PAD:
                beating += 1
            if delta<best-PAD:
                best,leader = delta,t
    result = dict(case=r["case"],n=len(v),start=start,value=best,drops=drops,merged=merged,
                  counts=count.tolist(),exceptional=fallback,checked=len(items),beating=beating)
    if leader is not None:
        actual = scores.fit(*inp,leader)[0]
        assert abs(actual["score"]-base["score"]-best)<PAD
        assert best<start-PAD
        result.update(lost=len(v)-kept(leader,y,v),removed=pruning.supports(y-leader),
                      added=pruning.supports(leader-y))
    return result


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("data-root","output","limits"):
        parser.add_argument("--"+key,type=Path,required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    initialise_inputs(args.data_root)
    prev = json.loads(args.limits.read_bytes())
    assert prev["script_sha256"]==pruning.sha(limits.__file__)
    earlier = {r["case"]:r for r in prev["limits"]["extended"]["exclusions"]}
    digest = {r["case"]:r["digest"] for r in prev["cases"]}
    out = []
    start = time.perf_counter()
    for days in (6,8):
        for _,entry in sorted(rows(f"phaseM/xd_{days}d").items()):
            f = feeder(entry)
            key = ("eight " if days==8 else "")+f.label.removeprefix("edp_dev_")+f" s{f.seed}"
            if key not in earlier:
                continue
            obs,*detail = passive.history(f)
            assert scores.obs_hash(obs)==digest[key]
            inp,_ = passive.prep(f,obs,*detail)
            item = inspect(inp,earlier.pop(key))
            item["digest"] = digest[key]
            out.append(item)
            if len(out)%8==0 or item["beating"]:
                print(len(out),key,item["beating"],item["value"],round(time.perf_counter()-start,1),flush=True)
    assert len(out)==96 and not earlier
    data = dict(cases=out,limits_sha256=pruning.sha(args.limits),script_sha256=pruning.sha(__file__),
                seconds=time.perf_counter()-start)
    with args.output.open("x",encoding="utf8") as s:
        json.dump(data,s,default=lambda a:a.item(),allow_nan=False)


if __name__ == "__main__":
    main()
