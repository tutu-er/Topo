"""A false certificate after eight days: can two arbitrary meters undo it?

In topology_study, using the files for VAL-0 passive and day-end decisions:
  python -B paper/check_false_gap.py --data-root ROOT --days FILE --passive FILE --output new.json
Only the fixed M2p_1 seed 86 supports and their agreement neighbourhood
are compared. The omitted group is the reported 21-meter line. Repetitions
across different choices of the two deleted labels are counted.
"""

from __future__ import annotations

import argparse
from itertools import combinations
import json
import math
from pathlib import Path
import time

import numpy as np

from check_cabinet_derivations import feeder, initialise_inputs, kept, ordered, tree, valid
import check_agreement_one as lifts
import check_fixed_scores as scores
import check_local_gaps as gaps
import check_passive_replication as passive
import check_reference_pruning as pruning
import check_two_meter_ball as ball
import check_val0_decisions as day
import check_val0_passive as fixed
import check_val0_prices as prices

PAD = 1.e-5
NAME = "M2p_1 s86"


def sample(args):
    first,second = [json.loads(p.read_bytes())for p in (args.days,args.passive)]
    assert first["script_sha256"]==second["day_sha256"]==pruning.sha(day.__file__)
    assert second["script_sha256"]==pruning.sha(fixed.__file__)
    src = {r["case"]:r for r in second["cases"]}
    daily = next(r for r in first["cases"]if r["case"]==NAME)
    _,six,orders,_ = day.inputs()
    key = daily["key"]
    archive = day.read("phaseP/p_8d_dev_s8486.jsonl")[key]
    fixed8 = tree(archive["arms"]["VAS"]["tree"])
    assert fixed8==tree(archive["arms"]["XD"]["tree"])
    ordered6 = prices.checked_input(feeder(six[key]),daily,orders[key]["splits"]["1"])
    group = {}
    for label,rec in [(NAME,six[key]),("eight "+NAME,archive)]:
        f = feeder(rec)
        obs,*details = passive.history(f)
        assert src[label]["digest"]==scores.obs_hash(obs)
        group[label] = passive.prep(f,obs,*details)[0]
    group["ordered"] = ordered6
    y = ordered6[3]
    assert all(v[3]==y for v in group.values())
    x = fixed8
    s,other = sorted(x-y,key=len)
    assert len(s)==21 and len(other)==32
    i = 28
    assert i in other and i not in s and y-x=={s|{i},other-{i}}
    middle = (x-{other})|{other-{i}}
    assert valid(middle)
    header = day.read("phaseP/rules_s8486.json")[key]
    ref = {"P6":tree(six[key]["arms"]["VAS"]["tree"]),"P8":x,
           "B":tree(header["trees"][header["final"]["B"]])}
    return group,y,x,s,middle,ref


def review(inp,x,y,s):
    v = frozenset(range(inp[0].n))
    n = len(v)
    assert n==74 and kept(y,x,v)==n-1
    a,fr = scores.fit(*inp,x)
    b = scores.fit(*inp,y)[0]
    # Examine the reported local certificate first.
    z = gaps.tree_check(inp,x,y)
    ref = next(q for q in z["checks"]if frozenset(q["line"])==s)
    assert not ref["true"] and ref["passes"]
    moves = set().union(*(set(lifts.lifts(x,v,j))for j in sorted(v)))
    moves.discard(x)
    change = sorted((t for t in moves if s not in t),key=lambda t:(len(t),tuple(tuple(sorted(g))for g in ordered(t))))
    assert y in change
    cache = {}
    def refit(fresh):
        for j in range(0,len(fresh),96):
            batch = fresh[j:j+96]
            assert all(s not in t and valid(t)for t in batch)
            values = gaps.score_moves(inp,x,fr,batch)
            for t,(h,err,_)in values.items():
                cache[t] = (h-a["score"],err+a["gap"])
    refit(change)
    leader = min(change,key=lambda t:cache[t][0])
    best = cache[leader][0]
    assert best<=b["score"]-a["score"]+PAD

    def record(t):
        d = scores.fit(*inp,t)[0]
        assert abs(d["score"]-a["score"]-cache[t][0])<PAD
        return dict(**day.supports(x,t),score=cache[t][0],truth=t==y,
                    distance=n-kept(t,x,v),kept=kept(t,y,v))
    one = record(leader)
    family = ordered(x)
    old = ball.old_system(inp,fr,family+[frozenset([i])for i in range(n)]+[v])
    templates = {}
    total = admissible = checked = failed = 0
    beta = math.log(inp[0].N)-1.96
    omitted = math.inf
    start = time.perf_counter()
    for j,(u,w)in enumerate(combinations(range(n),2),1):
        options,table,width = ball.support_table(x,n,u,w,templates)
        # A 21-member group never becomes a singleton on removing two labels.
        # Every option index is unique and only the first width entries count.
        index = options.index(s)
        admiss = ~np.any((table==index)&(np.arange(table.shape[1])<width[:,None]),axis=1)
        total += len(table)
        admissible += int(np.sum(admiss))
        origin,add,data = ball.system(inp[0],old,family,options)
        args = ball.changed(table,width,origin,add,len(x))
        bounds = ball.lower_bounds(*args,beta,best,*data)
        assert not np.isnan(bounds).any()
        failed += int(np.isneginf(bounds[admiss]).sum())
        candidates = set(np.flatnonzero(admiss&(bounds<=best+PAD)))
        rest = np.flatnonzero(admiss&(bounds>best+PAD))
        if len(rest):
            k = rest[np.argmin(bounds[rest])]
            omitted = min(omitted,bounds[k])
            if j<=3 or j%50==0:
                candidates.add(k)
        sample = {ball.example(options,table,width,k):k for k in sorted(candidates)}
        assert len(sample)==len(candidates)
        refit([t for t in sample if t not in cache])
        for t,k in sample.items():
            assert len(t)==width[k] and s not in t
            h,err = cache[t]
            assert bounds[k]<=h+err+PAD
            if h<best:
                leader,best = t,h
            checked += 1
        if j%450==0:
            print(j,admissible,checked,len(cache),best,round(time.perf_counter()-start,2),flush=True)
    assert j==math.comb(n,2) and omitted>best+PAD
    error = max(z[1]for z in cache.values())
    assert error<PAD and n-kept(leader,x,v)<=2
    return dict(certificate=z,one=one,two=record(leader),pairs=j,total=total,omitted=omitted,
                admissible=admissible,checked=checked,failed=failed,refits=len(cache),
                max_gap=error,moves=len(moves),flips=len(change),seconds=time.perf_counter()-start)


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("data-root","days","passive","output"):
        parser.add_argument("--"+k,type=Path,required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    initialise_inputs(args.data_root)
    group,y,x,s,middle,outputs = sample(args)
    table = {}
    for k,inp in group.items():
        values = {j:scores.fit(*inp,t)[0] for j,t in dict(X=x,Y=y,U=middle,**outputs).items()}
        table[k] = values
        print(k,[(j,round(z["score"]-values["Y"]["score"],6))for j,z in values.items()])
    outcome = review(group["eight "+NAME],x,y,s)
    report = dict(case=NAME,line=sorted(s),table=table,**outcome,revision=day.REC,
                  days_sha256=pruning.sha(args.days),passive_sha256=pruning.sha(args.passive),
                  script_sha256=pruning.sha(__file__),ball_sha256=pruning.sha(ball.__file__))
    print("gap",report["one"],report["two"],flush=True)
    with args.output.open("x",encoding="utf8") as f:
        json.dump(report,f,allow_nan=False,default=lambda a:a.item())


if __name__=="__main__":
    main()
