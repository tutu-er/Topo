"""Compatibility of binary entry charges with a single tree penalty.

From topology_study after check_reference_pruning.py and check_residual_split.py:
  python -B paper/check_width_potential.py --data-root ROOT --pruning FILE --spectral FILE --output new.json

Audit the widths and the measured fixed-tree inequalities. The eight
historical unpriced XDP additions are evaluated at their actual parents.
No new trajectory is generated. The price intervals are not tuned estimates.
"""

from __future__ import annotations

import argparse
from collections import Counter, deque
import json
import math
from pathlib import Path

from check_cabinet_derivations import additions, children, feeder, initialise_inputs, kept, rows, tree
import check_fixed_scores as scores
from check_one_meter_counts import alltrees
import check_reference_pruning as pruning
import check_residual_split as spectral


def price(d):
    return .5*math.log(2**d-d-2) if d>9 else 0.


def cumulative(d,delta=0.):
    return sum(max(0.,price(t)-delta) for t in range(3,d+1))


def potential(d,k,delta=0.):
    assert 2<=k<d
    return cumulative(d,delta)-cumulative(d-k+1,delta)-cumulative(k,delta)


def small(n):
    """Check the shortest binary refinement path without constraining intermediate trees."""
    v = frozenset(range(n))
    trees = list(map(frozenset,alltrees(v)))
    index = {t:i for i,t in enumerate(trees)}
    assert len(index)==len(trees)
    graph = [[] for _ in trees]
    targets = [[] for _ in trees]
    for j,u in enumerate(trees):
        ch = children(u,v)
        assert min(len(ch[x]) for x in u|{v})>=2
        for g in u:
            if len(ch[g])==2:
                k = index[u-{g}]
                graph[j].append(k)
                graph[k].append(j)
        subsets = [frozenset()]
        for g in u:
            subsets += [s|{g} for s in subsets]
        for t in subsets:
            if t!=u:
                dist = sum(2*len(ch[a])-3 for a in u-t)
                targets[index[t]].append((j,dist))
    checks = 0
    for i,required in enumerate(targets):
        if not required:
            continue
        q = deque([i])
        dist = [-1]*len(trees)
        dist[i] = 0
        while q:
            k = q.popleft()
            for j in graph[k]:
                if dist[j]<0:
                    dist[j] = dist[k]+1
                    q.append(j)
        assert min(dist)>=0
        for j,h in required:
            assert dist[j]==h
            checks += 1
    return dict(n=n,trees=len(trees),edges=sum(map(len,graph))//2,checks=checks)


def harmful(prior):
    protected = rows("phaseN/abl_XDrep")
    ignored = rows("phaseN/abl_XDP")
    result = []
    for name,b in ignored.items():
        record = protected[name]
        assert record["feeder"]==b["feeder"]
        f = feeder(b)
        assert 81<=f.seed<=83 and f.hours==192
        v = frozenset(range(f.n))
        x = tree(record["arms"]["XD"]["tree"])
        z = tree(b["arms"]["XDP"]["tree"])
        y = tree(f.truth()[0])
        if kept(x,y,v)<=kept(z,y,v):
            continue
        for old,g,entry in additions(b["arms"]["XDP"],v):
            if g not in z-x-y:
                continue
            key = "eight "+f.label.removeprefix("edp_dev_")+f" s{f.seed}"
            inp,scale,*_ = scores.measured(f,None,"passive",None)
            assert inp[3]==y and prior[key]["digest"]==scale["obs_sha256"]
            a = scores.fit(*inp,old)[0]
            c = scores.fit(*inp,old|{g})[0]
            gain = a["score"]-c["score"]
            assert a["gap"]+c["gap"]<1.e-6 and abs(gain-entry["gain"])<.000501
            ch = children(old,v)
            p = min((u for u in ch if g<u),key=len)
            d = len(ch[p])
            k = sum(t<=g for t in ch[p])
            assert d==entry["children"] and 0.<gain<price(d)
            result.append(dict(case=key,d=d,k=k,meters=len(g),gain=gain,
                               forced=potential(d,k),payment=price(d)))
    assert len({z["case"] for z in result})==len(result)==8
    return result


def reference(r):
    y = tree([x["line"] for x in r["certificate"]])
    v = frozenset(range(r["n"]))
    ch = children(y,v)
    checked = []
    for item in r["certificate"]:
        g = frozenset(item["line"])
        d,k = item["d"],len(ch[g])
        parent = min((p for p in ch if g<p),key=len)
        assert d==len(ch[parent])+k-1
        assert abs(item["cost"]-price(d)-item["margin"])<1.e-7
        forced = potential(d,k)
        assert abs(potential(d,d-k+1)-forced)<1.e-7 and forced>=price(d)-1.e-7
        assert abs(item["cost"]-forced)>1.e-5
        checked.append(dict(line=item["line"],d=d,k=k,old=item["margin"],
                            cost=item["cost"],forced=forced,margin=item["cost"]-forced))
    xd = r["estimates"]["XD"]["assessed"]
    return dict(case=r["case"], digest=r["digest"], hours=r["hours"],
                exact=xd["kept"]==r["n"], old=min(t["old"] for t in checked),
                forced=min(t["margin"] for t in checked),lines=checked)


def pair_witness(sample,prior):
    key = "eight M2p_1 s81"
    a, = [r for r in sample["cases"] if r["case"]==key]
    assert a["digest"]==prior[key]["digest"]
    node, = [m for m in a["tests"][a["arms"]["XD"]]["nodes"] if len(m["parent"])==51]
    q, = [t for t in node["trials"] if t["count"]==2]
    assert q["full"][1]-q["full"][0]<1.e-6
    f,xd = next((feeder(r),r["arms"]["XD"]) for name,r in rows("phaseN/abl_XDrep").items()
                if "M2p_1_n74_s81" in name)
    v = frozenset(range(f.n))
    old = scores.check_last(xd,v)[0]
    p = frozenset(node["parent"])
    sides = tree(q["groups"])
    assert frozenset.union(*sides)==p and sum(map(len,sides))==len(p)
    kids = children(old,v)[p]
    s,t = sorted(sum(g<=a for g in kids) for a in sides)
    d = len(kids)
    assert (s,t,d)==(7,9,16)
    gain = q["full"][0]+2*price(d)
    cost = cumulative(d)-cumulative(s)-cumulative(t)
    assert abs(cost-potential(d,s)-potential(d-s+1,t))<1.e-8
    assert abs(cost-potential(d,t)-potential(d-t+1,s))<1.e-8
    count = 2*d-6
    return dict(case=key,d=d,sides=[s,t],gain=gain,forced=cost,order_st=price(d)+price(d-s+1),
                order_ts=price(d)+price(d-t+1),simultaneous=2*price(d),count=count,
                arbitrary=(cost-gain)/count,restricted=(cost-gain)/(d-9))


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("data-root","pruning","spectral","output"):
        parser.add_argument("--"+key,type=Path,required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    initialise_inputs(args.data_root)
    earlier = json.loads(args.pruning.read_bytes())
    signals = json.loads(args.spectral.read_bytes())
    assert earlier["script_sha256"]==pruning.sha(pruning.__file__)
    assert signals["script_sha256"]==pruning.sha(spectral.__file__)
    lookup = {r["case"]:r for r in earlier["cases"]}
    assert len(lookup)==96
    examples = [small(n) for n in range(3,7)]
    print(examples,flush=True)
    cases = [reference(r) for r in earlier["cases"]]
    paid = harmful(lookup)
    pair = pair_witness(signals,lookup)
    lines = [(r["case"],l) for r in cases if r["exact"] for l in r["lines"]]
    lower = max(t["gain"]/t["forced"] for t in paid)
    upper = min(l["cost"]/l["forced"] for _,l in lines if l["forced"]>0.)
    both = pair["gain"]/pair["forced"]
    assert 0.<lower<both<upper<1.
    # Resolve each exact line from below by k-1 binary joins, and
    # inside the proposed line by k-2. Count only widths above nine.
    def steps(l):
        d,k = l["d"],l["k"]
        return max(d-9,0)-max(d-k+1-9,0)+max(k-9,0)
    radius,case,trigger = max(((-l["margin"])/steps(l),key,l)
                              for key,l in lines if l["margin"]<0.)
    assert pair["restricted"]<radius<price(10)
    assert trigger["k"]<=9
    assert all(l["cost"]>=potential(l["d"],l["k"],radius)-1.e-7 for _,l in lines)
    assert all(t["gain"]<potential(t["d"],t["k"],radius)-1.e-5 for t in paid)
    assert cumulative(16,radius)<pair["gain"]-1.e-5
    print(Counter((r["old"]<0,r["forced"]<0,r["exact"]) for r in cases))
    print(pair,case,radius,trigger,lower,both,upper,flush=True)
    out = dict(cases=cases,small=examples,harmful=paid,pair=pair,lower=lower,upper=upper,cap=both,
               radius=radius,trigger=trigger,limiting=case,script_sha256=pruning.sha(__file__),
               pruning_sha256=pruning.sha(args.pruning),spectral_sha256=pruning.sha(args.spectral))
    with args.output.open("x",encoding="utf8") as s:
        json.dump(out,s,allow_nan=False)


if __name__ == "__main__":
    main()
