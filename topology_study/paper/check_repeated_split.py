"""Evaluate the residual sign split at the 192 delivered phase M XD estimates.

From topology_study after check_reference_pruning.py and check_passive_replication.py:
  python -B paper/check_repeated_split.py --data-root ROOT --pruning FILE --replication FILE --output new.json

Both blocks use the delivered estimates. Phase M does not save the earlier
unchanged trees. For every spectral partition with two legal sides at a
non-root node, also price the fixed tree replacing the parent by its sides.
No proposal is fed back into identification. All fits use the original boxes.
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
from check_local_gaps import score_moves
import check_one_meter_prices as prices
import check_passive_replication as replication
import check_reference_pruning as pruning
import check_residual_split as spectral
from check_root_replacements import score_one, score_two


def evaluate(inp, x, expected):
    model = inp[0]
    v = frozenset(range(model.n))
    base, fr = scores.fit(*inp,x)
    assert abs(base["score"]-expected) < spectral.GUARD
    junctions = children(x,v)
    nodes, plans = [], set()
    for parent,kids in junctions.items():
        if len(kids)<3:
            continue
        a = spectral.separate(kids,model,fr,parent)
        for t in a["trials"]:
            group = tree(t["groups"])
            plans.add(x|group)
            if len(group)==2:
                assert parent==frozenset.union(*group)
                slope = a["old_term"]+2*a["cut"]
                cap = min(1.,.5/max(a["theta"]))
                step = np.clip(slope/a["norm2"],0.,cap)
                t.update(step=step, transfer=step*(slope-.5*step*a["norm2"])-2*a["price"]-fr.gap)
                assert t["transfer"] <= t["trunk"][1]+spectral.GUARD
                if parent!=v:
                    plans.add((x-{parent})|group)
        nodes.append(a)
    assert all(valid(g) for g in plans)
    fits = score_moves(inp,x,fr,list(plans)) if plans else {}
    beta = math.log(model.N)-1.96
    for a in nodes:
        parent = frozenset(a["parent"])
        for t in a["trials"]:
            group = tree(t["groups"])
            h = x|group
            obj,gap,_ = fits[h]
            value = base["score"]-obj+len(group)*(beta-a["price"])
            assert t["local"][0] < value+gap+spectral.GUARD
            assert abs(value) > gap+fr.gap+spectral.GUARD
            t.update(full=[value-fr.gap,value+gap])
            if len(group)==2 and parent!=v:
                release = h-{parent}
                other,error,_ = fits[release]
                gain = base["score"]-other
                assert abs(gain)>error+fr.gap+spectral.GUARD
                t.update(release=gain, saving=obj-other)
                if gain>0. or value>0.:
                    direct = scores.fit(*inp,release)[0]
                    assert abs(other-direct["score"])<spectral.GUARD
                    t.update(last=prices.deletion_margins(inp,v,release)[0])
            if value>0.:
                direct = scores.fit(*inp,h)[0]
                assert abs(direct["score"]-obj)<spectral.GUARD
    return base,fr,nodes


def check_positive(inp, x, base, fr, nodes):
    # Check every paid pair against all single unions and all disjoint
    # siblings at its own junction. Keep no order-sensitive search state.
    v = frozenset(range(inp[0].n))
    beta = math.log(inp[0].N)-1.96
    for a in nodes:
        for t in a["trials"]:
            if len(t["groups"])!=2 or t["full"][0]<=0.:
                continue
            kids = children(x,v)[frozenset(a["parent"])]
            d = len(kids)
            assert d>9
            one = score_one(inp,x,fr,kids)
            cut = 2*a["price"] + t["full"][0]-.05
            joint = score_two(inp,x,base,fr,kids,cut)
            total = (3**d-2*(2**d+d*2**(d-1))+1+d+d*d)//2
            assert total==joint["proof"]["pairs"]
            win = joint["rivals"][0]
            ub = max([joint["discarded"]]+[r["upper"] for r in joint["rivals"][1:]])
            assert win["lower"]>ub+spectral.GUARD
            assert joint["upper"]>=t["full"][0]+2*a["price"]-spectral.GUARD
            a.update(single=one, all_pairs=total, best_pair=win, runner_bound=ub,
                     extra_charge=2*(a["price"]-beta))


def compare(inp, x, nodes):
    y = inp[3]
    v = frozenset(range(inp[0].n))
    for a in nodes:
        parent = frozenset(a["parent"])
        for t in a["trials"]:
            if max(t["full"][0],t.get("release",-math.inf))<=0.:
                continue
            h = x|tree(t["groups"])
            t.update(kept=kept(h,y,v), true=len((h-x)&y))
            if "release" in t:
                alt = h-{parent}
                t.update(replaced=kept(alt,y,v), recovered=alt==y,
                         absent=pruning.supports(y-alt), false=pruning.supports(alt-y))
            if "best_pair" in a and t["count"]==2:
                winner = x|tree(a["best_pair"]["groups"])
                a["best_pair"].update(kept=kept(winner,y,v), same=winner==h)
                if parent!=v:
                    a["best_pair"].update(replaced=kept(winner-{parent},y,v))
    return kept(x,y,v)

def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("data-root","pruning","replication","output"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--progress",type=Path)
    args = parser.parse_args()
    for path in (args.output,args.progress):
        if path and path.exists():
            raise FileExistsError(path)
    initialise_inputs(args.data_root)
    early = json.loads(args.pruning.read_bytes())
    late = json.loads(args.replication.read_bytes())
    assert early["script_sha256"]==pruning.sha(pruning.__file__)
    assert late["script_sha256"]==pruning.sha(replication.__file__)
    assert late["pruning_sha256"]==pruning.sha(args.pruning)
    old = {r["case"]:r for r in early["cases"]+late["cases"]}
    assert len(old)==192
    checks = []
    start = time.perf_counter()
    for days in (6,8):
        for _,record in sorted(rows(f"phaseM/xd_{days}d").items()):
            f = feeder(record)
            key = ("eight " if days==8 else "")+f.label.removeprefix("edp_dev_")+f" s{f.seed}"
            previous = old.pop(key)
            obs, *detail = replication.history(f)
            inp,_ = replication.prep(f,obs,*detail)
            digest = scores.obs_hash(obs)
            assert digest==previous["digest"]
            x = tree(record["arms"]["XD"]["tree"])
            if f.seed<=83:
                measured = previous["estimates"]["XD"]["assessed"]
                expected = previous["raw"]+measured["delta"]
            else:
                measured = previous["output"]
                expected = previous["score"]+measured["difference"]
            base, fr, nodes = evaluate(inp,x,expected)
            check_positive(inp,x,base,fr,nodes)
            agreement = compare(inp,x,nodes)
            assert agreement==measured["kept"]
            paid = sum(t["full"][0]>0 for a in nodes for t in a["trials"])
            cash = sum(t.get("release",-math.inf)>0 for a in nodes for t in a["trials"])
            item = dict(case=key, hours=f.hours, seed=f.seed, n=f.n, kept=agreement, digest=digest,
                        nodes=nodes, paid=paid, cheaper=cash)
            checks.append(item)
            if paid or cash or len(checks)%16==0:
                print(len(checks),key,paid,cash,round(time.perf_counter()-start,1),flush=True)
            if args.progress:
                with args.progress.open("a",encoding="utf8") as s:
                    print(json.dumps(item,default=lambda z:z.item(),allow_nan=False),file=s)
    print(Counter((r["seed"]>83,r["paid"],r["cheaper"]) for r in checks))
    assert not old
    result = dict(cases=checks, seconds=time.perf_counter()-start, script_sha256=pruning.sha(__file__),
                  pruning_sha256=pruning.sha(args.pruning), replication_sha256=pruning.sha(args.replication),
                  spectral_sha256=pruning.sha(spectral.__file__))
    with args.output.open("x",encoding="utf8") as s:
        json.dump(result,s,default=lambda z:z.item(),allow_nan=False)


if __name__ == "__main__":
    main()
