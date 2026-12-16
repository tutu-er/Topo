"""Repeat the same reference price inequalities on both development blocks.

From topology_study after check_passive_replication.py and check_price_limits.py:
  python -B paper/check_price_replication.py --data-root ROOT --pruning FILE \
    --passive FILE --limits FILE --output new.json

The common family includes every one-meter neighbour, deletion, insertion
and substitution of a line, and the delivered XD result. Compare a fixed
price or allow one shift per optional line. No XDG or new search is needed.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import time


from check_cabinet_derivations import feeder, initialise_inputs, rows, tree
import check_fixed_scores as scores
import check_passive_replication as passive
import check_price_limits as limits
import check_reference_lines as lines
import check_reference_pruning as pruning

PAD = 1.e-5


def construct(entry,src):
    f = feeder(entry)
    obs,*detail = passive.history(f)
    assert scores.obs_hash(obs)==src["digest"]
    inp,_ = passive.prep(f,obs,*detail)
    y = inp[3]
    prior = dict(case=src["case"],hours=src["hours"],raw=src["score"],
                 digest=src["digest"],certificate=src["pruning"])
    result = lines.check(inp,y,prior)
    assert result["max_error"]<PAD
    q = src["output"]
    xd = tree(entry["arms"]["XD"]["tree"])
    assert xd==(y-tree(q["missing"]))|tree(q["added"])
    assert abs(scores.fit(*inp,xd)[0]["score"]-src["score"]-q["difference"])<PAD
    assert q["complete"]==(xd==y)
    near = [(int(j),w["best"]["delta"]) for j,w in src["nearest"]["slopes"].items() if w["best"]]
    drop = min(z["cost"] for z in src["pruning"])
    terminal = min(z["margin"] for z in src["pruning"])
    exchange = min(z["delta"] for z in result["swaps"])
    if src["child"]["count"]:
        assert exchange<=src["child"]["best"]+PAD
    add = min(z["delta"] for z in result["additions"])
    broad = limits.retain(near+[(-1,drop),(0,exchange),(1,add)])
    choices = broad if xd==y else limits.retain(broad+[(len(xd)-len(y),q["difference"])])
    return dict(case=src["case"],n=f.n,hours=f.hours,digest=src["digest"],
                margin=terminal,exact=xd==y,near=near,broad=broad,common=choices,results=result)


def reuse(limits_file,pruning_file):
    prior = {r["case"]:r for r in pruning_file["cases"]}
    initial = []
    for r in limits_file["cases"]:
        p = prior[r["case"]]
        assert r["digest"]==p["digest"]
        xd = p["estimates"]["XD"]["assessed"]
        extra = [(len(xd["added"])-len(xd["missing"]),xd["delta"])] if not r["exact"] else []
        initial.append(dict(r,common=limits.retain(r["broad"]+extra)))
    return initial


def checks(group,family):
    exclusions = limits.exclusions(group,family)
    out = dict(cases=len(group),xd=sum(r["exact"]for r in group),
               exact_lost=sum(r["loss"]>0 and r["exact"]for r in exclusions),
               higher_loss=sum(r["loss"]==2 for r in exclusions),
               necessary=sum(r["loss"]for r in exclusions))
    for tag,prune in (("score",False),("score_and_prune",True)):
        center = limits.curve(group,family,prune,0.)
        levels = []
        for pad in (-PAD,0.,PAD):
            a = limits.curve(group,family,prune,pad)
            levels.append((len(a["already"]),a["best"],a["possible"],len(a["equal_count"])))
        out[tag] = dict(shift=center["intervals"],counts=levels)
    return out


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("data-root","limits","passive","pruning","output"):
        parser.add_argument("--"+k,type=Path,required=True)
    parser.add_argument("--progress",type=Path)
    args = parser.parse_args()
    for p in (args.progress,args.output):
        if p and p.exists():
            raise FileExistsError(p)
    initialise_inputs(args.data_root)
    old = json.loads(args.limits.read_bytes())
    earlier = json.loads(args.pruning.read_bytes())
    other = json.loads(args.passive.read_bytes())
    assert old["script_sha256"]==pruning.sha(limits.__file__)
    assert earlier["script_sha256"]==pruning.sha(pruning.__file__)
    assert other["script_sha256"]==pruning.sha(passive.__file__)
    assert old["pruning_sha256"]==other["pruning_sha256"]==pruning.sha(args.pruning)
    assert old["prices_sha256"]==other["prices_sha256"]
    initial = reuse(old,earlier)
    extended = {r["case"]:r for r in other["cases"]}
    current = []
    start = time.perf_counter()
    for days in (6,8):
        for _,entry in sorted(rows(f"phaseM/xd_{days}d").items()):
            f = feeder(entry)
            key = ("eight " if days==8 else "")+f.label.removeprefix("edp_dev_")+f" s{f.seed}"
            if f.seed<=83:
                continue
            rec = construct(entry,extended.pop(key))
            current.append(rec)
            if args.progress:
                with args.progress.open("a",encoding="utf8") as out:
                    print(json.dumps(rec,default=lambda x:x.item(),allow_nan=False),file=out)
            print(len(current),key,min(q for _,q in rec["common"]),round(time.perf_counter()-start,2),flush=True)
    assert not extended and len(initial)==len(current)==96
    assert len({q["digest"]for q in initial+current})==192
    totals = {}
    for name,group in (("initial",initial),("later",current),("all",initial+current)):
        totals[name] = {f:checks(group,f) for f in ("broad","common")}
        print(name,totals[name]["common"],flush=True)
    assert totals["initial"]["common"]["score"]["counts"][1][0]==60
    report = dict(cases=current,totals=totals,seconds=time.perf_counter()-start,
                  limits_sha256=pruning.sha(args.limits),passive_sha256=pruning.sha(args.passive),
                  lines_sha256=pruning.sha(lines.__file__),script_sha256=pruning.sha(__file__))
    with args.output.open("x",encoding="utf8") as s:
        json.dump(report,s,default=lambda x:x.item(),allow_nan=False)


if __name__=="__main__":
    main()
