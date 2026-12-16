"""Compare the recorded six- and eight-day estimates with raw-score rivals.

Run from topology_study after the price limits and replication:
  python -B paper/check_val0_passive.py --data-root ROOT --limits FILE \
    --replication FILE --output new.json
The passive configuration of VAL-0 occurs as VA or VAS. Rebuild the
observations and check the trace on the two development blocks only.
The two copies of XD are compared separately, not silently identified.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

import numpy as np

from check_cabinet_derivations import feeder, initialise_inputs, rows, tree, valid
import check_fixed_scores as scores
import check_passive_replication as passive
import check_price_limits as limits
import check_price_replication as replication
import check_reference_pruning as pruning
import check_val0_decisions as day

PAD = 1.e-5


def examples():
    for n in (6,8):
        if n==6:
            earlier = day.read("phaseO/o_6d_XD_s81.jsonl")|day.read("phaseO/o_6d_XD_s8283.jsonl")
        else:
            earlier = day.read("phaseP/p_8d_V_s8183.jsonl")
        later = day.read(f"phaseP/p_{n}d_dev_s8486.jsonl")
        union = earlier|later
        phase_m = rows(f"phaseM/xd_{n}d")
        assert len(earlier)==len(later)==48 and set(union)==set(phase_m)
        for key,w in sorted(union.items()):
            f = feeder(w)
            first = f.seed<=83
            assert first==(key in earlier) and f.hours==24*n
            assert w["feeder"]==phase_m[key]["feeder"]
            assert not w["code"]["dirty"] and w["limits"]=="mid"
            label = ("eight " if n==8 else "")+f.label.removeprefix("edp_dev_")+f" s{f.seed}"
            name = "VA" if n==6 and first else "VAS"
            a = w["arms"][name]
            x = w["arms"]["XD"]
            assert a["search_shared"]=="XD" and a["trace"]["root_swap"]["skipped"]
            assert not a["pruned"] and not a["undecided"] and not a["gate"]["load"]
            assert a["trace"]["before_end"]==x["trace"]["before_end"]
            assert a["trace"]["after_end"]==a["tree"]
            yield label,f,a,x,tree(phase_m[key]["arms"]["XD"]["tree"])


def stages(a):
    first = tree(a["trace"]["first"]["tree"])
    states = {"first":first}
    current = first
    for j,(s,h) in enumerate(zip(a["trace"]["passes"],a["passes"],strict=True),1):
        assert current==tree(s["start"])
        added = tree(h["added"])
        union = current|added
        assert valid(union) and not added&current
        selected,swap = tree(s["price"]),tree(s["swap"])
        assert selected<=union and valid(swap)
        if not s["reselect"]:
            assert selected==union
        else:
            assert s["reselect"]["pool"]==len(union)
        states.update({f"union{j}":union,f"selected{j}":selected,f"swap{j}":swap})
        current = swap
    assert current==tree(a["trace"]["before_end"])
    return states


def one(row,src):
    label,f,a,x,old = row
    y = tree(f.truth()[0])
    v = frozenset(range(f.n))
    obs,*detail = passive.history(f)
    digest = scores.obs_hash(obs)
    assert src["case"]==label and src["digest"]==digest and src["n"]==f.n
    inp,scale = passive.prep(f,obs,*detail)
    choices = dict(Y=y,B=tree(a["tree"]),X=tree(x["tree"]),M=old,
                   U=tree(a["trace"]["before_end"]))
    choices.update(stages(a))
    unique = {}
    for key,t in choices.items():
        if t in unique:
            continue
        assert valid(t)
        z = scores.fit(*inp,t)[0]
        assert z["gap"]<PAD/10
        measurements = day.measures(t,y,v) if t in [choices[k]for k in "YBXMU"] else {}
        unique[t] = dict(added=pruning.supports(t-y),removed=pruning.supports(y-t),
                         h=z["score"],gap=z["gap"],**measurements)
    result = {k:unique[t]for k,t in choices.items()}
    for t,q in unique.items():
        q["delta"] = q["h"]-unique[y]["h"]
        q["slope"] = len(t)-len(y)
    previous = result["first"]
    for j,h in enumerate(a["trace"]["passes"],1):
        for name in ["union","selected","swap"]:
            current = result[name+str(j)]
            assert current["h"]<=previous["h"]+PAD,(label,j,name,current["h"]-previous["h"])
            previous = current
    assert result["B"]["h"]<=result["U"]["h"]+PAD
    broad = src["broad"]
    def combine(names):
        return limits.retain(broad+[(result[k]["slope"],result[k]["delta"]) for k in names if choices[k]!=y])

    base = combine("M")
    outcomes = combine("MBX")
    all_states = combine(result)
    assert result["M"]["exact"]==src["exact"]
    return dict(case=label,digest=digest,n=f.n,hours=f.hours,initial=f.seed<=83,
                exact=result["B"]["exact"],margin=src["margin"],mismatch=old!=choices["X"],
                near=src["near"],broad=broad,common=base,outcomes=outcomes,traces=all_states,
                stages=result,scale=scale,maxgap=max(t["gap"] for t in unique.values()),
                refits=len(unique),npass=len(a["passes"]),closed=a["trace"]["first"]["closed"])


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    ap = argparse.ArgumentParser(description=__doc__)
    for k in ("data-root","limits","replication","output"):
        ap.add_argument("--"+k,type=Path,required=True)
    args = ap.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    initialise_inputs(args.data_root)
    first,later = [json.loads(p.read_bytes())for p in (args.limits,args.replication)]
    assert first["script_sha256"]==pruning.sha(limits.__file__)
    assert later["script_sha256"]==pruning.sha(replication.__file__)
    assert later["limits_sha256"]==pruning.sha(args.limits)
    src = {q["case"]:q for q in first["cases"]+later["cases"]}
    assert len(src)==192
    out = []
    start = time.perf_counter()
    for row in examples():
        try:
            out.append(one(row,src.pop(row[0])))
        except Exception:
            print("failed",row[0])
            raise
        if len(out)%16==0:
            print(len(out),row[0],round(time.perf_counter()-start,1))
    assert not src and len({r["digest"]for r in out})==192
    report = {}
    for key,group in (("first",[q for q in out if q["initial"]]),
                      ("later",[q for q in out if not q["initial"]]),("all",out)):
        tables = {}
        for family in ("common","outcomes","traces"):
            bounds = replication.checks(group,family)
            bounds["val0"] = bounds.pop("xd")
            tables[family] = bounds
        totals = {k:[sum(q["stages"][k]["exact"]for q in group),
                     sum(q["n"]-q["stages"][k]["kept"]for q in group)]for k in "MBXU"}
        report[key] = dict(totals=totals,bounds=tables)
        print(key,totals,tables["traces"]["score"]["counts"][1])
    result = dict(cases=out,report=report,revision=day.REC,seconds=time.perf_counter()-start,
                  limits_sha256=pruning.sha(args.limits),replication_sha256=pruning.sha(args.replication),
                  day_sha256=pruning.sha(day.__file__),script_sha256=pruning.sha(__file__))
    with args.output.open("x",encoding="utf8") as f:
        json.dump(result,f,default=lambda x:x.item(),allow_nan=False)


if __name__=="__main__":
    main()
