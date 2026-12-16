"""Score the same reference neighbours with and without a delivered day.

In topology_study after check_val0_passive and check_val0_decisions:
  python -B paper/check_val0_prices.py --data-root ROOT --days FILE \
    --passive FILE --output new.json

Use identical one-line and one-meter alternative sets on the two
trajectories. Include both reported endpoints only in a separate check.
No new orders, multiple-day search or tuning.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

import numpy as np

from check_cabinet_derivations import coefficients, initialise_inputs, tree
import check_fixed_scores as scores
import check_one_meter_counts as counts
import check_one_meter_prices as prices
import check_price_limits as limits
import check_price_replication as replication
import check_reference_lines as lines
import check_reference_pruning as pruning
import check_val0_decisions as day
import check_val0_passive as passive

PAD = 1.e-5


def checked_input(f,record,split):
    obs,pq,source,volts,base = day.ordered_input(f,split)
    assert scores.obs_hash(obs)==record["digest"]
    stat = record["active_scale"]
    assert stat["error"]<1.e-9
    model = scores.observed_design(obs,stat["sigma2"])
    ac = source[:,None]**2-volts**2
    gain = (source[:,None]*(1+base.v0_gain))**2-(volts*(1+base.v_gain))**2
    coef = coefficients(f)
    signal = scores.residuals(model,obs,pq,ac,gain,coef)
    return model,signal,(obs["P"],obs["Q"]),tree(f.truth()[0]),coef


def pair(example,record,base):
    name,_,f,v,ts,info,_,split = example
    inp = checked_input(f,record,split)
    y = inp[3]
    assert ts["Y"]==y and name==record["case"]==base["case"]
    assert base["digest"]==record["passive_digest"] and base["hours"]==f.hours==144
    assert record["metrics"]==info
    active = record["values"]
    plain = record["fixed"]
    assert abs(base["stages"]["B"]["h"]-plain["P"]["score"])<PAD
    assert abs(base["stages"]["Y"]["h"]-plain["Y"]["score"])<PAD
    raw = active["Y"]["score"]
    deletion = prices.deletion_margins(inp,v,y)
    meter = prices.compare(inp,v,y,y,raw)
    assert meter["size"]==counts.count(y,v)["count"]
    prior = dict(case=name,digest=record["digest"],raw=raw,hours=f.hours,certificate=deletion)
    family = lines.check(inp,y,prior)
    assert family["max_error"]<PAD
    near = [(int(j),w["best"]["delta"])for j,w in meter["slopes"].items() if w["best"]]
    line = min(z["delta"]for z in family["swaps"])
    drop = min(z["cost"]for z in deletion)
    add = min(z["delta"]for z in family["additions"])
    broad = limits.retain(near+[(-1,drop),(0,line),(1,add)])
    p = dict(case=name,digest=base["digest"],hours=f.hours,n=len(v),exact=ts["P"]==y,
             margin=base["margin"],near=base["near"],broad=base["broad"])
    a = dict(case=name,digest=record["digest"],hours=f.hours,n=len(v),exact=ts["B"]==y,
             margin=min(z["margin"]for z in deletion),near=near,broad=broad)
    # Use both endpoints as fixed alternatives on both trajectories.
    for row,values in [(a,active),(p,plain)]:
        edits = [(len(ts[k])-len(y),values[k]["score"]-values["Y"]["score"])
                 for k in "PB" if ts[k]!=y]
        assert len(edits)==sum(ts[k]!=y for k in "PB")
        row["both"] = limits.retain(row["broad"]+edits)
    return dict(case=name,n=len(v),seed=f.seed,a=a,p=p,active=family,
                meter=meter,deletion=deletion,loss=[f.n-info[k]["kept"]for k in "PB"])


def report(items):
    totals = {}
    for key in ("a","p"):
        groups = [r[key]for r in items]
        out = {}
        for rival in ("broad","both"):
            a = replication.checks(groups,rival)
            a["exact"] = a.pop("xd")
            out[rival] = a
        totals[key] = out
    return totals


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("data-root","days","passive","output"):
        parser.add_argument("--"+k,type=Path,required=True)
    parser.add_argument("--progress",type=Path)
    args = parser.parse_args()
    for p in (args.output,args.progress):
        if p and p.exists():
            raise FileExistsError(p)
    initialise_inputs(args.data_root)
    days,controls = [json.loads(p.read_bytes())for p in (args.days,args.passive)]
    assert days["script_sha256"]==controls["day_sha256"]==pruning.sha(day.__file__)
    assert controls["script_sha256"]==pruning.sha(passive.__file__)
    assert controls["revision"]==days["revision"]==day.REC
    src = {q["case"]:q for q in controls["cases"]if q["hours"]==144}
    known = {q["case"]:q for q in days["cases"]}
    assert set(known)==set(src) and len(src)==96
    start = time.perf_counter()
    out = []
    for j,ex in enumerate(day.units(),1):
        name = ex[0]
        try:
            row = pair(ex,known.pop(name),src.pop(name))
        except Exception:
            print("failed",j,name)
            raise
        out.append(row)
        if args.progress:
            with args.progress.open("a",encoding="utf8") as stream:
                print(json.dumps(row,default=lambda x:x.item(),allow_nan=False),file=stream)
        print(j,name,round(min(d for _,d in row["a"]["broad"]),4),round(time.perf_counter()-start,1))
    assert not src and not known and len(out)==96
    result = dict(cases=out,revision=day.REC,days_sha256=pruning.sha(args.days),
                  passive_sha256=pruning.sha(args.passive),script_sha256=pruning.sha(__file__),
                  seconds=time.perf_counter()-start,numpy=np.__version__,
                  all=report(out),first=report([q for q in out if q["seed"]<=83]),
                  later=report([q for q in out if q["seed"]>=84]))
    for key in ("a","p"):
        print(key,result["all"][key]["broad"])
    with args.output.open("x",encoding="utf8") as s:
        json.dump(result,s,default=lambda x:x.item(),allow_nan=False)


if __name__=="__main__":
    main()
