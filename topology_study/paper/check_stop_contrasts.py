"""Check the unmatched single or sibling gain at two recorded stages.

Run after check_stopped_pairs.py from topology_study:
  python -B paper/check_stop_contrasts.py --data-root ROOT --stops STOPS --output new.json

This reads the last unchanged pass and the delivered estimates. It does not
apply any addition. The score test does not look at the reference tree.
THRESHOLD is a numerical exclusion level below zero, not an entry rule.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import time

import numpy as np

from check_cabinet_derivations import children, initialise_inputs, kept, ordered, tree
import check_fixed_scores as scores
import check_insertion_envelopes as ins
from check_local_gaps import score_moves
import check_sibling_bounds as joint
import check_stopped_pairs as stop
from check_root_replacements import score_two

THRESHOLD = -.33


def bounds(base, frame, beta, plans, inp, fixed, width, cut):
    records = []
    for j in range(0, len(plans), 128):
        values = score_moves(inp, fixed, frame, plans[j:j+128])
        for groups, (obj, gap, _) in values.items():
            assert len(groups-fixed) == width
            g = base["score"]-obj+width*beta
            records.append(dict(lower=g-frame.gap, upper=g+gap,
                                groups=list(map(sorted, ordered(groups-fixed)))))
    return summarize(records, cut, width)


def summarize(records, cut, width):
    top = max(records, key=lambda x:x["lower"]) if records else None
    upper = max([cut]+[s["upper"] for s in records])/width
    if top:
        assert top["lower"]/width <= upper+ins.GUARD
    return dict(refits=len(records), upper=upper, top=top)


def singles(inp, fixed, base, frame, kids, price):
    m = inp[0]
    cut = price+THRESHOLD
    if len(kids) <= 9:
        ids = np.arange((1 << len(kids))-1)
        ids = ids[np.bitwise_count(ids)>1]
        choices = ins.sets_of(kids, ids)
        _, high, _ = scores.interval(m,frame,choices)
        use = [s for s,b in zip(choices,high) if b >= cut-ins.GUARD]
    else:
        ids, covered = [], 0
        for masks, high, _, _ in ins.upper_blocks(m,frame,kids):
            ids.extend(masks[high >= cut-ins.GUARD].tolist())
            covered += len(masks)
        assert covered == (1 << len(kids))-len(kids)-2
        use = ins.sets_of(kids, ids)
    candidates = [fixed|{s} for s in use]
    return bounds(base,frame,math.log(m.N)-1.96,candidates,inp,fixed,1,cut)


def pairs(inp, fixed, base, frame, kids, price):
    m = inp[0]
    cut = 2*(price+THRESHOLD)-frame.gap
    if len(kids) <= 9:
        proof, opened = stop.all_small(joint.moments(m,frame,kids), cut)
        plans = [fixed|set(ins.sets_of(kids,[a,b])) for a,b,_ in opened]
        assert len(plans)==len(set(plans))
        rec = bounds(base,frame,math.log(m.N)-1.96,plans,inp,fixed,2,cut+frame.gap)
    else:
        result = score_two(inp,fixed,base,frame,kids,cut)
        proof = result["proof"]
        rec = summarize(result["rivals"],result["discarded"],2)
    n = len(kids)
    expected = (3**n-2*(2**n+n*2**(n-1))+1+n+n*n)//2
    assert proof["pairs"] == expected
    rec.update(pairs=expected)
    return rec


def evaluate(inp, fixed):
    model = inp[0]
    v = frozenset(range(model.n))
    base, frame = scores.fit(*inp,fixed)
    nodes = [(g,kids) for g,kids in children(fixed,v).items() if len(kids)>=3]
    levels = []
    result = []
    for g,kids in nodes:
        p = scores.entry_cost(model,len(kids))-5.e-8*model.N
        s = singles(inp,fixed,base,frame,kids,p)
        result.append(dict(parent=sorted(g),d=len(kids),price=p,single=s))
        levels.append((s["upper"]-p,s["top"]["lower"]-p if s["top"] else None))
    assert levels
    direct = max(z[0] for z in levels)
    paid = direct>0.
    if paid:
        assert any(lo is not None and lo>ins.GUARD for _,lo in levels)
    else:
        assert direct < -ins.GUARD
        for node,(_,kids) in zip(result,nodes):
            if len(kids)<4:
                continue
            p = node["price"]
            t = pairs(inp,fixed,base,frame,kids,p)
            node.update(pair=t)
            levels.append((t["upper"]-p,t["top"]["lower"]/2-p if t["top"] else None))
    top = max(x[0] for x in levels)
    best = max([x[1] for x in levels if x[1] is not None],default=None)
    assert top < -ins.GUARD or best is not None and best>ins.GUARD
    return dict(single_upper=direct, flag=top>0., lower=best, upper=None if paid else top,
                nodes=result, raw=base["score"])


def check_case(f, xd, xdg, ts, earlier):
    inp, scale, *_ = scores.measured(f,None,"passive",None)
    assert scale["obs_sha256"] == earlier["digest"]
    v = frozenset(range(f.n))
    seen = {}
    cases, tested = {}, []
    for tag,arm in (("XD",xd),("XDG",xdg)):
        before = scores.check_last(arm,v)[0]
        actual = tree(arm["tree"])
        record = dict(kept=kept(actual,ts["Y"],v))
        for key, state in (("before",before),("after",actual)):
            if state not in seen:
                seen[state] = len(tested)
                tested.append(evaluate(inp,state))
            record[key] = seen[state]
        cases[tag] = record
        earlier_pair = any("leader" in x for x in earlier["tests"][tag]["nodes"])
        init = tested[record["before"]]
        assert init["flag"] == (init["single_upper"]>0. or earlier_pair)
    return dict(case=earlier["case"], digest=earlier["digest"], arms=cases, tests=tested)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root",type=Path,required=True)
    p.add_argument("--stops",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--progress",type=Path)
    args = p.parse_args()
    for q in (args.output, args.progress):
        if q and q.exists():
            raise FileExistsError(q)
    initialise_inputs(args.data_root)
    old = json.loads(args.stops.read_bytes())
    indexed = {(r["hours"],r["name"]):r for r in old["cases"]}
    results = []
    start = time.perf_counter()
    for j,(f,xd,xdg,ts) in enumerate(stop.records(),1):
        record = check_case(f,xd,xdg,ts,indexed[f.hours,f.name])
        results.append(record)
        if args.progress:
            with args.progress.open("a",encoding="utf8") as s:
                print(json.dumps(record,allow_nan=False,default=lambda x:x.item()),file=s)
        print(j,record["case"],len(record["tests"]),round(time.perf_counter()-start,2),flush=True)
    assert len(results)==len(indexed)==96
    summary = dict(cases=results, threshold=THRESHOLD, seconds=time.perf_counter()-start,
                   script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                   stops_sha256=hashlib.sha256(args.stops.read_bytes()).hexdigest())
    with args.output.open("x",encoding="utf8") as s:
        json.dump(summary,s,allow_nan=False,default=lambda x:x.item())


if __name__ == "__main__":
    main()
