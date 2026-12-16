"""All replacements by up to two internal lines at the recorded XD estimates.

From topology_study after check_parent_competitors.py and check_release_directions.py:
  python -B paper/check_all_releases.py --data-root ROOT --competitors FILE --directions FILE --output new.json

For each optional junction, remove only its upstream line. Keep all
other supports. Price all replacements by one or two proper unions of
its original children. This definition excludes the old parent itself,
leaves and the physical root. Check the same family at the known references.
Do not update any estimate. Requires NumPy 2.0+, SciPy and Numba.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
import math
from pathlib import Path
import time

import numpy as np

from check_cabinet_derivations import children, feeder, initialise_inputs, kept, rows, tree, valid
import check_fixed_scores as scores
import check_insertion_envelopes as ins
from check_local_gaps import score_moves
import check_one_meter_prices as prices
import check_parent_competitors as comp
import check_passive_replication as passive
import check_reference_pruning as pruning
import check_release_directions as directions
import check_sibling_bounds as sibling


def axes(g,block,threshold):
    # If either diagonal two by two test fails, explicitly include
    # all compatible pairs involving that support. No exclusion is used.
    linear = np.maximum(g,0.)/math.sqrt(2.*threshold)
    diff = block-linear[:,:,None]*linear[:,None,:]
    diag = diff.diagonal(axis1=1,axis2=2)
    eligible = np.bitwise_count(np.arange(len(g)))>=2
    eligible[-1] = False
    pos = np.all(diag>1.e-10,axis=1)
    scale = np.sqrt(np.maximum(0.,diag.prod(1)))
    ok = eligible & pos & (diff[:,0,1]>-(1.-1.e-6)*scale)
    axis = np.zeros_like(g)
    if ok.any():
        axis[ok] = sibling.axis_bound(diff[ok])
    return linear,axis,np.flatnonzero(eligible & ~ok)


def exception_batches(size,bad):
    idx = np.arange(size-1)
    idx = idx[np.bitwise_count(idx)>=2]
    for b in bad:
        common = idx&b
        use = idx[((common==0)|(common==b)|(common==idx))&(idx!=b)]
        if len(use):
            yield np.column_stack([np.minimum(use,b),np.maximum(use,b)])


def screen(inp,x,parent,kids,base,beta):
    """The frame for the bound is R = F minus the old line."""
    d = len(kids)
    total = [2**d-d-2]+comp.totals(d)
    meta = dict(d=d,parent=sorted(parent),counts=total)
    if d<=6:
        subsets = [i for i in range(1,(1<<d)-1) if i.bit_count()>=2]
        groups = ins.sets_of(kids,subsets)
        plans = {frozenset([g]):np.inf for g in groups}
        for i,a in enumerate(groups):
            for b in groups[:i]:
                if a<b or b<a or not a&b:
                    plans[frozenset([a,b])] = np.inf
        assert len(plans)==sum(total)
        meta.update(cross=total[1]+total[2],exceptional=0,refit=len(plans))
        return plans,meta,None

    old = x-{parent}
    previous,face = scores.fit(*inp,old)
    loss = previous["score"]-base["score"]
    h = loss+2*beta
    assert h>1.e-3
    diag,grad,edges,kernel,slack = comp.moments(inp[0],face,kids)
    g,block = comp.subsets(d,diag,grad,edges,kernel)
    _,single,gap = scores.rectangle(block,g)
    ub = single+gap+face.gap+comp.RIDGE
    assert np.linalg.eigvalsh(block)[:,0].min()>0.
    eligible = np.bitwise_count(np.arange(len(g)))>=2
    eligible[-1] = False
    mask = np.flatnonzero(eligible & (ub>=loss+beta-comp.PAD))
    plans = {frozenset([u]):value for u,value in zip(ins.sets_of(kids,mask),ub[mask])}
    level = h-face.gap-2*comp.RIDGE-comp.PAD
    linear,axis,bad = axes(g,block,level)
    meta.update(cross=0,exceptional=len(bad),slack=slack)
    for stream in (comp.screen(d,edges,kernel,linear,axis),exception_batches(1<<d,bad)):
        for batch in stream:
            meta["cross"] += len(batch)
            for j in range(0,len(batch),2048):
                part = batch[j:j+2048]
                upper = comp.upper_pairs(g,block,edges,kernel,part)+face.gap+2*comp.RIDGE
                for ii in np.flatnonzero(upper>=h-comp.PAD):
                    key = frozenset(ins.sets_of(kids,part[ii]))
                    assert len(key)==2
                    plans[key] = upper[ii]
    meta.update(refit=len(plans))
    return plans,meta,loss


def audit(inp,x):
    model = inp[0]
    base,fr = scores.fit(*inp,x)
    v = frozenset(range(model.n))
    beta = math.log(model.N)-1.96
    report = []
    for parent,kids in children(x,v).items():
        if parent==v or len(kids)<3:
            continue
        plans,stats,loss = screen(inp,x,parent,kids,base,beta)
        supports = list(plans)
        rest = x-{parent}
        hits = []
        for j in range(0,len(supports),128):
            options = supports[j:j+128]
            batch = [rest|u for u in options]
            assert all(valid(t) for t in batch)
            results = score_moves(inp,x,fr,batch)
            for item,t in zip(options,batch,strict=True):
                value,gap,_ = results[t]
                gain = base["score"]-value
                assert abs(gain) > gap+fr.gap+1.e-7
                if loss is not None:
                    assert gain+loss+beta*len(item)<=plans[item]+comp.PAD
                if gain>0.:
                    hits.append(dict(gain=gain, groups=pruning.supports(item),
                                     nested=len(item)==2 and bool(frozenset.intersection(*item))))
        hits.sort(key=lambda z:-z["gain"])
        if hits:
            leader = rest|tree(hits[0]["groups"])
            direct = scores.fit(*inp,leader)[0]
            assert abs(direct["score"]-base["score"]+hits[0]["gain"])<comp.PAD
            if len(hits)>1:
                assert hits[0]["gain"]>hits[1]["gain"]+comp.PAD
        stats.update(hits=hits)
        report.append(stats)
    return dict(raw=base["score"],nodes=report)


def evaluate(inp, fixed, earlier, certified):
    v = frozenset(range(inp[0].n))
    y = inp[3]
    xd = audit(inp,fixed)
    stats = {tuple(z["parent"]):z for z in xd["nodes"]}
    assert len(stats)==len(xd["nodes"])
    for cand in earlier["tests"]:
        node = stats[tuple(cand["parent"])]
        found = [q for q in node["hits"] if tree(q["groups"])==tree(cand["groups"])]
        assert len(found)==int(cand["full"]>0.)
        if found:
            assert abs(found[0]["gain"]-cand["full"])<comp.PAD
            found[0].update(sign=True)
    if certified:
        node = stats[tuple(certified["parent"])]
        assert abs(node["hits"][0]["gain"]-certified["release"]["removed"])<comp.PAD
        assert tree(node["hits"][0]["groups"])==tree(certified["release"]["groups"])
    truth = xd if fixed==y else audit(inp,y)
    for label,source,record in (("XD",fixed,xd),("truth",y,truth)):
        if label=="truth" and fixed==y:
            continue
        for node in record["nodes"]:
            if not node["hits"]:
                continue
            rest = source-{frozenset(node["parent"])}
            for q in node["hits"]:
                t = rest|tree(q["groups"])
                q["kept"] = kept(t,y,v)
            u = node["hits"][0]
            alt = rest|tree(u["groups"])
            u.update(min_margin=prices.deletion_margins(inp,v,alt)[0]["margin"])
    return dict(xd=xd,ref=None if fixed==y else truth)


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("data-root","directions","competitors","output"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--progress",type=Path)
    args = parser.parse_args()
    for path in (args.progress,args.output):
        if path and path.exists():
            raise FileExistsError(path)
    initialise_inputs(args.data_root)
    past = json.loads(args.directions.read_bytes())
    proof = json.loads(args.competitors.read_bytes())
    assert past["script_sha256"]==pruning.sha(directions.__file__)
    assert proof["script_sha256"]==pruning.sha(comp.__file__)
    assert past["repeated_sha256"]==proof["repeated_sha256"]
    prior = {z["case"]:z for z in past["cases"]}
    positive = {z["case"]:z for z in proof["cases"] if not z["case"].startswith("prior ")}
    start = time.perf_counter()
    out = []
    for days in (6,8):
        for _,record in sorted(rows(f"phaseM/xd_{days}d").items()):
            f = feeder(record)
            key = ("eight " if days==8 else "")+f.label.removeprefix("edp_dev_")+f" s{f.seed}"
            check = prior.pop(key)
            obs,*detail = passive.history(f)
            assert check["digest"]==scores.obs_hash(obs)
            inp,_ = passive.prep(f,obs,*detail)
            fixed = tree(record["arms"]["XD"]["tree"])
            item = evaluate(inp,fixed,check,positive.pop(key,None))
            item.update(case=key, n=f.n, seed=f.seed, hours=f.hours, digest=check["digest"], kept=check["kept"])
            out.append(item)
            if args.progress:
                with args.progress.open("a",encoding="utf8") as s:
                    print(json.dumps(item,default=lambda a:a.item(),allow_nan=False),file=s)
            hits = sum(len(z["hits"]) for z in item["xd"]["nodes"])
            if hits or len(out)%8==0:
                print(len(out),key,hits,round(time.perf_counter()-start,1),flush=True)
    assert len(out)==192 and not prior and not positive
    print(Counter(sum(bool(u["hits"]) for u in z["xd"]["nodes"]) for z in out))
    result = dict(cases=out, script_sha256=pruning.sha(__file__),
                  directions_sha256=pruning.sha(args.directions),
                  competitors_sha256=pruning.sha(args.competitors), seconds=time.perf_counter()-start)
    with args.output.open("x",encoding="utf8") as s:
        json.dump(result,s,default=lambda a:a.item(),allow_nan=False)


if __name__ == "__main__":
    main()
