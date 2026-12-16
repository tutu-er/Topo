"""Apply the same three reference checks to the second phase M development block.

Run from topology_study after check_one_meter_prices.py:
  python -B paper/check_passive_replication.py --data-root ROOT --pruning FILE --prices FILE --output new.json

Only the pre-existing six- and eight-day passive XD records are used.
The three reference checks in order are a negative deletion margin, a
cheaper tree at rooted agreement distance one, and a cheaper cabinet edit
by one whole child. The zero boundary and the order do not change between
blocks. Compare with the recorded XD tree only after computing the tests.
No new identification, day-end comparison or probing is performed.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
import math
from pathlib import Path
import time

import numpy as np

from check_cabinet_derivations import (
    cabinets, children, coefficients, feeder, initialise_inputs, kept, ns, ordered, physics,
    power, rows, tree, valid,
)
import check_fixed_scores as scores
from check_local_gaps import score_moves
import check_one_meter_counts as counts
import check_one_meter_prices as prices
import check_pruning_ceiling as ceiling
import check_reference_pruning as pruning


def history(f):
    """Only the passive measurements. Compare the raw arrays to Simulator.history."""
    assert f.pool=="dev" and 81<=f.seed<=86 and not f.hidden and f.hours in (144,192)
    sim = ns.Simulator(f)
    past = sim.history()
    end = 4*f.hours
    p,q,v0 = sim.p[:end],sim.q[:end],sim.v0[:end]
    names, voltage, balance, _ = physics.power_flow(sim.net, sim.labels, p, q, v0)
    p,q,u,v,b = (physics.hourly(a) for a in
                 (p,q,v0,voltage[:, [names.index(i) for i in sim.labels]],balance))
    check = sim.meters.read(0,p,q,v,u,b)
    assert all(np.array_equal(past[k],check[k]) for k in past)
    assert all(np.array_equal(past[key],obs) for key,obs in zip(("P","Q"), power(f,None)))
    return past, (p,q), u, v, sim.meters.base


def prep(f, obs, truth, source, volts, base):
    stats = scores.long_scale(obs)
    model = scores.observed_design(obs, stats["sigma2"])
    assert model.n==model.leaves and model.p_s==2
    assert abs(model.alpha*model.N/2-math.log(model.N)+1.96)<1.e-10
    ac = source[:,None]**2-volts**2
    gain = (source[:,None]*(1+base.v0_gain))**2-(volts*(1+base.v_gain))**2
    coef = coefficients(f)
    signal = scores.residuals(model,obs,truth,ac,gain,coef)
    return (model,signal,(obs["P"],obs["Q"]),tree(f.truth()[0]),coef), stats


def edits(inp, y, v, base, frame):
    roots = cabinets(y)
    kids = children(y-roots, v)[v]
    plans = {}
    for g in ordered(roots):
        for child in kids:
            proposal = g^child
            if proposal in y or not 2<=sum(z<=proposal for z in kids)<len(kids):
                continue
            other = (y-{g})|{proposal}
            if valid(other):
                assert other not in plans
                plans[other] = (g,child)
    if not plans:
        return dict(count=0, lower=0, best=None)
    values = score_moves(inp,y,frame,list(plans))
    assert all(abs(a-base["score"])>gap+base["gap"]+prices.TOL for a,gap,_ in values.values())
    win = min(plans,key=lambda t:values[t][0])
    assert abs(scores.fit(*inp,win)[0]["score"]-values[win][0])<1.e-5
    g, part = plans[win]
    return dict(count=len(plans), lower=sum(a<base["score"] for a,_,_ in values.values()),
                best=values[win][0]-base["score"], group=sorted(g), part=sorted(part))


def after(inp, y, v, xd, base):
    """Verify the recorded endpoint, including the order in which deletions appear."""
    x = tree(xd["tree"])
    assert not xd["undecided"]
    t = x | tree(xd["pruned"])
    for gone in xd["pruned"]:
        cut = prices.deletion_margins(inp,v,t)
        assert cut[0]["margin"]<0 and cut[0]["line"]==list(gone)
        t = t-{frozenset(gone)}
    assert t==x
    margin = prices.deletion_margins(inp,v,x)[0]["margin"]
    assert margin>0.
    score = scores.fit(*inp,x)[0]
    return dict(kept=kept(x,y,v), complete=x==y, difference=score["score"]-base["score"],
                margin=margin, deletions=len(xd["pruned"]), added=pruning.supports(x-y),
                missing=pruning.supports(y-x))


def review(inp, record, key, digest):
    y = inp[3]
    v = frozenset(range(inp[0].n))
    base, frame = scores.fit(*inp,y)
    pr = prices.deletion_margins(inp,v,y)
    near = prices.compare(inp,v,y,y,base["score"])
    assert near["size"]==counts.count(y,v)["count"]
    child = edits(inp,y,v,base,frame)
    first = "prune" if pr[0]["margin"]<0 else "meter" if near["lower"] else "child" if child["lower"] else "pass"
    result = after(inp,y,v,record["arms"]["XD"],base)
    return dict(case=key, digest=digest, n=len(v), hours=record["feeder"]["hours"], first=first,
                score=base["score"], pruning=pr, nearest=near, child=child, output=result)


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("data-root","pruning","prices","output"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--progress",type=Path)
    args = parser.parse_args()
    for path in (args.output,args.progress):
        if path and path.exists():
            raise FileExistsError(path)
    initialise_inputs(args.data_root)
    earlier = json.loads(args.pruning.read_bytes())
    prior = json.loads(args.prices.read_bytes())
    assert prior["script_sha256"]==pruning.sha(prices.__file__)
    assert prior["pruning_sha256"]==pruning.sha(args.pruning)
    assert earlier["script_sha256"]==pruning.sha(pruning.__file__)
    past = {a["case"]:a for a in earlier["cases"]}
    price = {a["case"]:a for a in prior["cases"]}
    output = []
    start = time.perf_counter()
    matched = set()
    extra = []
    for days in (6,8):
        for name,record in sorted(rows(f"phaseM/xd_{days}d").items()):
            f = feeder(record)
            key = ("eight " if days==8 else "")+f.label.removeprefix("edp_dev_")+f" s{f.seed}"
            assert name==f.name and f.hours==24*days
            if f.seed>83:
                extra.append((key, f, record))
                continue
            assert key not in matched
            matched.add(key)
            obs, *_ = history(f)
            old = past[key]
            assert old["digest"]==price[key]["digest"]==scores.obs_hash(obs)
            y = tree(f.truth()[0])
            x = tree(record["arms"]["XD"]["tree"])
            assert x==ceiling.endpoint(y,old["estimates"]["XD"]["assessed"])
    assert len(matched)==len(past)==len(extra)==len(set(k for k,f,record in extra))==96
    print("repeated histories and estimates",len(matched),flush=True)
    for key,f,record in extra:
        assert key not in matched
        obs, *detail = history(f)
        inp, stats = prep(f,obs,*detail)
        item = review(inp,record,key,scores.obs_hash(obs))
        item.update(scale=stats)
        output.append(item)
        print(len(output), key, item["first"], item["output"]["kept"], round(time.perf_counter()-start,1),
              flush=True)
        if args.progress:
            with args.progress.open("a",encoding="utf8") as stream:
                print(json.dumps(item,default=lambda v:v.item(),allow_nan=False),file=stream)
    assert sum(z["child"]["count"] for z in output)==1584
    assert sum(len(z["pruning"]) for z in output)==2160
    assert sum(z["nearest"]["size"] for z in output)==639576
    print(Counter((z["first"],z["output"]["complete"]) for z in output))
    final = dict(cases=output, matched=len(matched), seconds=time.perf_counter()-start,
                 script_sha256=pruning.sha(__file__), pruning_sha256=pruning.sha(args.pruning),
                 prices_sha256=pruning.sha(args.prices))
    with args.output.open("x",encoding="utf8") as s:
        json.dump(final,s,default=lambda v:v.item(),allow_nan=False)


if __name__ == "__main__":
    main()
