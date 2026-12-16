"""Can one reach the full method's agreement by deletion, improving H?

From topology_study after check_directional_agreement and check_val0_passive:
  python -B paper/check_ablation_repairs.py --data-root ROOT --audit FILE \
     --passive FILE --output new.json

Exhaust every deletion subfamily with enough agreement for the 20 and 8
strict losses without re-selection or without the width price. The
reference enters only to define this question. Neither estimator is run.
"""

from __future__ import annotations

import argparse
from itertools import combinations
import json
from pathlib import Path

from check_cabinet_derivations import feeder, initialise_inputs, kept, ordered, tree
import check_directional_agreement as direct
import check_fixed_scores as scores
import check_one_meter_prices as prices
import check_passive_replication as passive
import check_reference_pruning as pruning
import check_val0_decisions as day
import check_val0_passive as aligned

PAD = 1.e-5


def enough(t,y,v,target):
    """Return every qualifying subfamily, including nonminimum removals."""
    best = target
    checks = 0
    valid = []
    # Every deleted meter can erase or duplicate at most one reference
    # support. Additionally, only available lines count as representatives.
    maxcut = len(t)-len(y)+(len(v)-target)
    assert maxcut>=0
    possible = frozenset(g for g in t if len(direct.best(direct.covers(y,t-{g},v),v))>=target)
    # If a retained false line cannot be represented even in isolation,
    # every feasible deletion set includes it.
    must = frozenset(g for g in t-y if len(direct.best(direct.covers({g},y,v),v))<target)
    assert must<=possible and len(must)<=maxcut
    for n in range(len(must),min(len(possible),maxcut)+1):
        for more in combinations(ordered(possible-must),n-len(must)):
            trial = t-(must|frozenset(more))
            checks += 1
            joint = direct.covers(y,trial,v)+direct.covers(trial,y,v)
            a = direct.best(joint,v)
            if len(a)>=target:
                assert kept(trial,y,v)==len(a)
                valid.append(trial)
                best = max(best,len(a))
    assert valid and best==len(direct.best(direct.covers(y,t,v),v))
    return valid,dict(evaluated=checks,maxcut=maxcut,possible=len(possible),must=len(must),best=best)


def evaluate(row,key,v,y,b,t,inp,raw):
    target = kept(b,y,v)
    arm = row["arms"][key]
    assert target==row["target"] and target>kept(t,y,v)
    assert b<t and not ((t-b)&y)
    assert len(t-b)==arm["repair"]["min_remove"]
    assert arm["over_before_additions"]>0 and arm["over_before_deletions"]<=0
    qualified,info = enough(t,y,v,target)
    assert [u for u in qualified if len(u)==len(b)]==[b]
    memo = {}

    def h(q):
        if q not in memo:
            s = scores.fit(*inp,q)[0]
            assert s["gap"]<PAD/10
            memo[q] = s["score"]
        return memo[q]
    assert abs(h(b)-raw["stages"]["B"]["h"])<PAD
    first = h(t)
    variants = []
    for trial in qualified:
        variants.append(dict(removed=pruning.supports(t-trial),cost=h(trial)-first,
                             kept=kept(trial,y,v),full=trial==b))
    # Compare all orders of the minimal deletions, without changing H.
    gone = ordered(t-b)
    table = {0:first}
    barrier = {0:0.}
    edges = []
    for m in range(1,1<<len(gone)):
        u = t-{g for i,g in enumerate(gone)if m>>i&1}
        table[m] = h(u)
        previous = [m^(1<<i)for i in range(len(gone))if m>>i&1]
        for p in previous:
            edges.append([p,m,table[m]-table[p]])
        barrier[m] = min(max(barrier[p],table[m]-table[p])for p in previous)
    deletions = prices.deletion_margins(inp,v,t)
    winning = min(q["cost"]for q in variants)
    assert abs(winning)>PAD and abs(h(b)-first)>PAD
    return dict(case=row["case"],arm=key,n=len(v),target=target,recovered=target-kept(t,y,v),
                absent=arm["over_before_additions"],raw=h(b),other=first,return_cost=h(b)-first,
                best_cost=winning,edges=edges,rise=barrier[max(table)],refits=len(memo),**info,
                lines=pruning.supports(gone),qualifying=variants,
                individual=[r for r in deletions if frozenset(r["line"])in gone])


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("data-root","audit","passive","output"):
        parser.add_argument("--"+k,type=Path,required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    initialise_inputs(args.data_root)
    audit,controls = [json.loads(p.read_bytes())for p in (args.audit,args.passive)]
    assert audit["script_sha256"]==pruning.sha(direct.__file__)
    assert controls["script_sha256"]==pruning.sha(aligned.__file__)
    assert audit["revision"]==controls["revision"]==day.REC
    known = {q["case"]:q for q in controls["cases"]}
    record = {q["case"]:q for q in audit["cases"]}
    files = {k:day.read(f"phaseP/p_8d_{k}_s8183.jsonl")for k in ("N","P","V")}
    out = []
    for name,z in sorted(files["V"].items()):
        f = feeder(z)
        assert f.seed<=83 and f.hours==192
        label = f.label.removeprefix("edp_dev_")+f" s{f.seed}"
        row = record.pop(label)
        active = [k for k in ("N","P")if row["arms"]["VAS"+k]["loss_above_target"]>0]
        if not active:
            continue
        y,v = tree(f.truth()[0]),frozenset(range(f.n))
        obs,*detail = passive.history(f)
        raw = known["eight "+label]
        assert raw["digest"]==scores.obs_hash(obs)
        inp,_ = passive.prep(f,obs,*detail)
        b = tree(z["arms"]["VAS"]["tree"])
        for k in active:
            assert files[k][name]["feeder"]==z["feeder"]
            t = tree(files[k][name]["arms"]["VAS"+k]["tree"])
            out.append(evaluate(row,"VAS"+k,v,y,b,t,inp,raw))
    assert not record and len(out)==28
    for k in ("VASN","VASP"):
        g = [r for r in out if r["arm"]==k]
        print(k,len(g),sum(len(r["lines"])for r in g),sum(r["recovered"]for r in g),
              sum(r["best_cost"]>0 for r in g),sum(r["rise"]>PAD for r in g),
              sum(len(r["qualifying"])for r in g))
    result = dict(cases=out,revision=day.REC,script_sha256=pruning.sha(__file__),
                  passive_sha256=pruning.sha(args.passive),audit_sha256=pruning.sha(args.audit))
    with args.output.open("x",encoding="utf8") as f:
        json.dump(result,f,allow_nan=False,default=lambda x:x.item())


if __name__=="__main__":
    main()
