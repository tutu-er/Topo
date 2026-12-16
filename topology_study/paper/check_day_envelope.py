"""Price, decision and representation limits at the fixed recorded day ends.

From topology_study after check_val0_decisions:
  python -B paper/check_day_envelope.py --days FILE --output new.json

The bounds use fixed tree fits only. No selection rule for future days,
no change to the implementation and no experiment outside seeds 81--86.
The reference is used to measure losses and to upper-bound oracle choices.
"""

from __future__ import annotations

import argparse
from collections import Counter, deque
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from check_cabinet_derivations import feeder, pool_limit, tree, valid
import check_reference_pruning as pruning
import check_val0_decisions as day

PAD = 1.e-5
KEYS = ("kept","exact","right","rb","cabs","false")


def metric(r,k,stat="kept"):
    return (r[k] if k in ("minimum","best") else r["metrics"][k])[stat]


def describe(data,choice):
    label = [choice(r) for r in data]
    total = {k:sum(metric(r,w,k) for r,w in zip(data,label,strict=True)) for k in KEYS}
    for z in ("P","X","A","B"):
        delta = [metric(r,w)-metric(r,z) for r,w in zip(data,label,strict=True)]
        total["vs_"+z] = [sum(delta),sum(a>0 for a in delta),sum(a<0 for a in delta)]
    return total


def line_difference(r):
    def k(name):
        edit = r["trees"][name]
        return len(edit["added"])-len(edit["removed"])
    return k("N")-k("L")


def gap(r,stat="kept"):
    x = metric(r,"N",stat)-metric(r,"L",stat)
    return -x if stat=="false" else x


def dual(data,stat="kept",eta=0.):
    # A positive unit receives the most favourable upward displacement of
    # the score gap. A negative unit receives the downward displacement.
    # A tied gain must be placed before a loss to enforce equal probabilities.
    items = sorted((r["delta"]+(eta if gap(r,stat)>0 else -eta),-gap(r,stat),r["case"])
                   for r in data if gap(r,stat))
    positive = deque()
    pairs = Counter()
    for _,loss,label in items:
        if loss<0:
            positive.extend([label]*(-loss))
        else:
            for _ in range(min(loss,len(positive))):
                pairs[positive.popleft(),label] += 1
    lower = sum(pairs.values())
    # Check attainability by all distinct strict thresholds including no/all.
    values = sorted({x for x,_,_ in items})
    thresholds = [None]+values
    regret = [sum(abs(loss) for x,loss,_ in items if (t is None or x>t)==(loss>0))
              for t in thresholds]
    assert min(regret)==lower
    intervals = [[t,values[j] if j<len(values) else None]for j,t in enumerate(thresholds)
                 if regret[j]==lower]
    best = sum((max if stat!="false" else min)(metric(r,"L",stat),metric(r,"N",stat))for r in data)
    at_zero = sum(abs(loss) for x,loss,_ in items if (x>0)==(loss>0))
    return dict(oracle=best,regret=lower,zero=at_zero,thresholds=intervals,
                dual=[[a,b,n]for (a,b),n in pairs.items()])


def curves(data):
    disagreements = [r for r in data if r["trees"]["L"]!=r["trees"]["N"]]
    assert all(abs(r["delta"])>PAD for r in disagreements)
    points = [0.]+sorted({r["delta"]for r in disagreements if r["delta"]>0})
    cut = [dict(xi=t,**describe(data,lambda r:"N" if r["delta"]>t else "L"))for t in points]
    pairs = [dual(data,k) for k in KEYS]
    for k,a in zip(KEYS,pairs,strict=True):
        sign = -1 if k=="false" else 1
        assert sign*cut[0][k]==sign*a["oracle"]-a["zero"]
        assert max(sign*z[k]for z in cut)==sign*a["oracle"]-a["regret"]
    by_count = {}
    for j in sorted({line_difference(r) for r in data}):
        g = [r for r in data if line_difference(r)==j]
        by_count[j] = dict(n=len(g),**dual(g))
    # Breakpoints for the favourable perturbation test. Use open cells
    # in floating point. Equality is handled by the weak order in the proof.
    events = sorted({(s["delta"]-r["delta"])/2 for s in data if gap(s)<0
                     for r in data if gap(r)>0 and s["delta"]>=r["delta"]})
    eps = [0.]+[(a+b)/2 for a,b in zip(events,events[1:]+[events[-1]+1.])] if events else [0.]
    best = [dual(data,eta=x)["regret"]for x in eps]
    jumps = [(p,b) for a,b,p in zip(best,best[1:],events)if a!=b]
    assert all(a>=b for a,b in zip(best,best[1:]))
    return dict(steps=cut,metrics=dict(zip(KEYS,pairs,strict=True)),conditional=by_count,
                sensitivity=jumps)


def recover(y,edits):
    cut,added = tree(edits["removed"]),tree(edits["added"])
    assert cut<=y and not added&y
    return (y-cut)|added


def menu(r,f):
    y,v = tree(f.truth()[0]),frozenset(range(f.n))
    t = {k:recover(y,z) for k,z in r["trees"].items()}
    l,n,b = [t[k]for k in "LNB"]
    common = l&n
    diff = l^n
    scores = {recover(l,a):a for a in r["assignments"]}
    assert len(scores)==len(r["assignments"]) and b in scores
    # Enumerate all conflict-free choices via the bipartite crossing graph.
    a,c = l-n,n-l
    hits = {(i,j) for i in a for j in c if i&j and i-j and j-i}
    options = set()
    for size in range(len(a)+1):
        for left in combinations(a,size):
            right = c-{j for i,j in hits if i in left}
            for k in range(len(right)+1):
                for take in combinations(right,k):
                    options.add(common|frozenset(left)|frozenset(take))
    assert options==set(scores)
    assert all(valid(w) and common<=w<=l|n for w in options)
    h = lambda w:scores[w]["H"]
    w = min(scores,key=h)
    assert scores[w]==r["minimum"]
    neighbours = [u for u in scores if len(b^u)==1]
    assert min([b,*neighbours],key=h)==w
    lower = sum(h(u)<h(b)-PAD for u in neighbours)
    assert lower==int(w!=b)
    # Is the edit beneficial on every background of the other disputed groups?
    moves = []
    for g in sorted(diff,key=lambda p:(len(p),sorted(p))):
        keep = [z for z in scores if g not in z and z|{g}in scores]
        delta = [h(z)-h(z|{g})for z in keep]
        assert len(delta)>0 and min(map(abs,delta))>PAD
        moves.append(dict(line=sorted(g),chosen=g in b,preferred=g in w,
                          count=len(delta),lo=min(delta),hi=max(delta)))
        if (g in b)!=(g in w):
            assert len(delta)*2==len(scores)
            assert min(delta)>PAD if g in w else max(delta)<-PAD
    minima = sum(all(h(z)<=h(u) for u in scores if len(z^u)==1)for z in scores)
    # Intersect the price intervals on which the incumbent beats every rival.
    left,right,runner = [],[],[]
    for z in scores:
        if z==w:
            continue
        cost = h(z)-h(w)
        assert cost>PAD+scores[z]["gap"]+scores[w]["gap"]
        runner.append(cost)
        if len(w)!=len(z):
            (left if len(z)>len(w) else right).append(cost/(len(w)-len(z)))
    limits = [max(left,default=None),min(right,default=None)]
    # Also allow dropping common lines, and adding recorded root or passive supports.
    # Pool witness validity is checked independently by pool_limit.
    ceiling = [pool_limit(pool,y,v)for pool in (l|n,l|n|t["R"],l|n|t["P"])]
    assert min(ceiling)>=metric(r,"best") and max(ceiling)<=f.n
    return dict(case=r["case"],n=f.n,delta=r["delta"],slope=line_difference(r),gain=gap(r),
                differences=len(diff),crossings=len(hits),sets=len(scores),one=len(neighbours),
                profitable=lower,minima=minima,second=min(runner,default=None),limits=limits,
                changes=pruning.supports(w^b),price=h(b)-h(w),moves=moves,
                winner_loss=f.n-metric(r,"minimum"),possible=f.n-metric(r,"best"),
                missed=pruning.supports(y-(l|n)),frozen=pruning.supports(common-y),pools=ceiling)


def panel(data):
    names = ("P","X","L","N","A","B","C","D","VAS","minimum","best")
    counts = {k:describe(data,lambda r:k) for k in names}
    fixed = {}
    for mode in ("fixed","values"):
        for keys in ("LN","PB","PLN"):
            def choose(r):
                chosen = min(keys,key=lambda k:r[mode][k]["score"])
                assert all(r["trees"][chosen]==r["trees"][j] or
                           r[mode][j]["score"]-r[mode][chosen]["score"]>PAD for j in keys)
                return chosen
            fixed[mode+"_"+keys] = describe(data,choose)
    signs = {}
    for r in data:
        if r["trees"]["P"]==r["trees"]["B"]:
            continue
        a,p = [r[k]["P"]["score"]-r[k]["B"]["score"]for k in ("values","fixed")]
        assert min(abs(a),abs(p))>PAD
        state = ("+" if a>0 else "-")+("+" if p>0 else "-")
        signs.setdefault(state,[]).append(r)
    return dict(n=len(data),totals=counts,unchanged=len(data)-sum(len(s)for s in signs.values()),
                signs={s:dict(n=len(g),**describe(g,lambda r:"B"))for s,g in signs.items()},
                fixed=fixed,oracle_root=sum(max(metric(r,k)for k in "LNR")for r in data),
                **curves(data))


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--days",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    src = json.loads(args.days.read_bytes())
    assert src["revision"]==day.REC and src["script_sha256"]==pruning.sha(day.__file__)
    data = src["cases"]
    assert len(data)==96
    _,six,_,_ = day.inputs()
    rows = []
    for r in data:
        try:
            rows.append(menu(r,feeder(six.pop(r["key"]))))
        except Exception:
            print("failed",r["case"])
            raise
    assert not six
    full = panel(data)
    groups = [panel([r for r in data if (r["seed"]<=83)==s])for s in (True,False)]
    for group in [full,*groups]:
        assert group["metrics"]["kept"]["oracle"]==group["oracle_root"]
    # Feasibility of a single separating line through the optimal
    # intervals of all four count differences. This is an attainment
    # witness for the upper bound on these fixed cases.
    witness = describe(data,lambda r:"N" if r["delta"]>.24+3.2*line_difference(r) else "L")
    assert witness["kept"]==sum(u["oracle"]-u["regret"]for u in full["conditional"].values())
    result = dict(cases=rows,full=full,first=groups[0],later=groups[1],witness=witness,
                  days_sha256=pruning.sha(args.days),script_sha256=pruning.sha(__file__),
                  revision=src["revision"])
    print("frontier",full["metrics"]["kept"])
    print("one flip",sum(q["one"]for q in rows),sum(q["profitable"]for q in rows))
    print("pools",np.sum([r["pools"]for r in rows],axis=0))
    with args.output.open("x",encoding="utf8") as s:
        json.dump(result,s,default=lambda x:x.item(),allow_nan=False)


if __name__=="__main__":
    main()
