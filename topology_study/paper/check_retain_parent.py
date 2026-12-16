"""At most one extra line at a junction, including the option of keeping the parent.

After check_all_releases.py and check_repeated_split.py, from topology_study:
  python -B paper/check_retain_parent.py --data-root ROOT --repeated FILE --replacements FILE --output new.json

On 192 fixed development estimates price every single insertion (including
the root), every single deletion, and the previously checked substitutions
of an optional line by one or two below it. Do not propagate an edit.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
import math
from pathlib import Path
import time

import numpy as np

import check_all_releases as full
from check_cabinet_derivations import children, feeder, initialise_inputs, kept, ordered, rows, tree, valid
import check_fixed_scores as scores
import check_insertion_envelopes as ins
from check_local_gaps import score_moves
import check_one_meter_prices as prices
import check_passive_replication as passive
import check_reference_pruning as pruning
import check_repeated_split as repeat

PAD = 1.e-5


def trial_sets(inp,fr,kids):
    d = len(kids)
    n = 2**d-d-2
    masks = []
    if d<=7:
        masks = [h for h in range(1,(1<<d)-1) if h.bit_count()>=2]
        assert len(masks)==n
    else:
        beta = math.log(inp[0].N)-1.96
        seen = 0
        for idx,upper,_,_ in ins.upper_blocks(inp[0],fr,kids):
            masks.extend(idx[upper>=beta-PAD].tolist())
            seen += len(idx)
        assert seen==n
    return n,ins.sets_of(kids,masks)


def inspect(inp,x,archive,proposals):
    v = frozenset(range(inp[0].n))
    y = inp[3]
    base,fr = scores.fit(*inp,x)
    assert abs(base["score"]-archive["raw"])<PAD
    beta = math.log(inp[0].N)-1.96
    original = prices.deletion_margins(inp,v,x)
    old = {frozenset(z["parent"]):z for z in archive["nodes"]}
    prop = {frozenset(z["parent"]):z for z in proposals["nodes"]}
    seen = {}
    owners = {}
    checks = []
    ex = {}
    options = {}
    for parent,kids in children(x,v).items():
        d = len(kids)
        if d<3:
            continue
        rec = prop.pop(parent)
        assert rec["d"]==d
        sign = {tree(t["groups"]) for t in rec["trials"]}
        extra = rec["price"]-beta
        assert abs(extra-(.5*math.log(2**d-d-2) if d>9 else 0.))<1.e-8
        count,groups = trial_sets(inp,fr,kids)
        rec0 = old.pop(parent) if parent!=v else dict(hits=[])
        # In the nested cases test the two contractions even when a bound
        # already excludes them, for an independent dominance check.
        extra_sets = set()
        if rec0["hits"]:
            leader = rec0["hits"][0]
            adds = tree(leader["groups"])
            extra_sets.update(adds)
            for q in rec0["hits"]:
                if q["nested"]:
                    extra_sets.update(tree(q["groups"]))
            for q in rec0["hits"]:
                opt = x-{parent}|tree(q["groups"])
                options[opt] = (q["gain"],extra*(len(q["groups"])-1),"replace",
                                parent,q["groups"],tree(q["groups"]) in sign)
        for g in set(groups)|extra_sets:
            assert g not in x and g not in owners and valid(x|{g})
            owners[g] = (parent,d,extra,frozenset([g]) in sign,sum(c<=g for c in kids))
        checks.append(dict(d=d,root=parent==v,count=count,candidates=len(set(groups)|extra_sets)))
        if rec0["hits"]:
            ex[parent] = rec0["hits"]
    assert not old and not prop
    ads = []
    for j in range(0,len(owners),96):
        batch = list(owners)[j:j+96]
        values = score_moves(inp,x,fr,[x|{g} for g in batch])
        for g in batch:
            h,gap,_ = values[x|{g}]
            gain = base["score"]-h
            assert abs(gain)>gap+fr.gap+1.e-7
            seen[g] = gain
            parent,d,extra,signed,arity = owners[g]
            if gain>0.:
                assert abs(gain-extra)>PAD
                opt = x|{g}
                options[opt] = (gain,extra,"add",parent,[sorted(g)],signed)
                ads.append(dict(gain=gain,d=d,extra=extra,root=parent==v,line=sorted(g),
                                arity=arity,sign=signed,kept=kept(opt,y,v)))
    assert min(t["cost"] for t in original)>PAD
    pairs = []
    for parent,hits in ex.items():
        for k,q in enumerate(hits):
            if not q["nested"]:
                continue
            a,b = ordered(tree(q["groups"]))
            assert a<b<parent
            item = dict(leader=k==0,gain=q["gain"],inner=seen[a],outer=seen[b],
                        stronger=max(seen[a],seen[b])-q["gain"])
            if k==0:
                exactfit = scores.fit(*inp,x|{a})[0]
                assert abs(base["score"]-exactfit["score"]-seen[a])<PAD
                item.update(kept=q["kept"],kept_inner=kept(x|{a},y,v),truth=a in y,
                            with_outer=scores.fit(*inp,x-{parent}|{b})[0]["score"]-base["score"])
            pairs.append(item)
    result = {}
    for charged in (False,True):
        gains = sorted([(z[0]-charged*z[1],t) for t,z in options.items()],key=lambda a:-a[0])
        assert all(abs(g)>1.e-7 for g,_ in gains)
        result[str(int(charged))] = None
        if not gains or gains[0][0]<0.:
            continue
        net,g = gains[0]
        if len(gains)>1:
            assert net>gains[1][0]+PAD
        gain,extra,kind,parent,groups,signed = options[g]
        price = scores.fit(*inp,g)[0]
        assert abs(base["score"]-price["score"]-gain)<PAD
        result[str(int(charged))] = dict(gain=gain,net=net,kind=kind,root=parent==v,sign=signed,
            parent=sorted(parent),groups=groups,kept=kept(g,y,v),
            margin=prices.deletion_margins(inp,v,g)[0]["margin"])
    return dict(prune=original[0]["margin"],lines=len(original),tests=checks,
                additions=ads,nested=pairs,leader=result)


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("data-root","output","replacements","repeated"):
        parser.add_argument("--"+key,type=Path,required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    initialise_inputs(args.data_root)
    archived = json.loads(args.replacements.read_bytes())
    rep = json.loads(args.repeated.read_bytes())
    assert archived["script_sha256"]==pruning.sha(full.__file__)
    assert rep["script_sha256"]==pruning.sha(repeat.__file__)
    stored = {r["case"]:r for r in archived["cases"]}
    offers = {r["case"]:r for r in rep["cases"]}
    out = []
    start = time.perf_counter()
    for days in (6,8):
        for _,entry in sorted(rows(f"phaseM/xd_{days}d").items()):
            f = feeder(entry)
            key = ("eight " if days==8 else "")+f.label.removeprefix("edp_dev_")+f" s{f.seed}"
            past,trial = stored.pop(key),offers.pop(key)
            obs,*detail = passive.history(f)
            assert scores.obs_hash(obs)==past["digest"]==trial["digest"]
            inp,_ = passive.prep(f,obs,*detail)
            x = tree(entry["arms"]["XD"]["tree"])
            check = inspect(inp,x,past["xd"],trial)
            check.update(n=f.n,hours=f.hours,kept=past["kept"],digest=past["digest"],case=key)
            out.append(check)
            if len(out)%16==0:
                print("completed",len(out),"elapsed",round(time.perf_counter()-start,1),flush=True)
    assert len(out)==192 and not stored and not offers
    for j in ("0","1"):
        print(j,Counter(r["leader"][j]["kind"] if r["leader"][j] else None for r in out))
    data = dict(cases=out,script_sha256=pruning.sha(__file__),replacements_sha256=pruning.sha(args.replacements),
                repeated_sha256=pruning.sha(args.repeated),seconds=time.perf_counter()-start)
    with args.output.open("x",encoding="utf8") as s:
        json.dump(data,s,default=lambda v:v.item(),allow_nan=False)


if __name__ == "__main__":
    main()
