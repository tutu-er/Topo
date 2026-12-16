"""Exact one-sided agreement costs in six archived passive arms, not new fits.

In topology_study (needs the experiment archive at 956ac22d):
  python -B paper/check_directional_agreement.py --output new.json

Only fixed tree sets from phase P, first block, eight passive days.
Verify both directional minima by witnesses. Check their joint minimum
against the independent rooted agreement routine used in the study.
"""

from __future__ import annotations

import argparse
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
import time

from check_cabinet_derivations import cabinets, children, feeder, kept, ordered, singles, tree, valid
import check_reference_pruning as pruning
import check_val0_decisions as day


def mask(g):
    return sum(1<<i for i in g)


def restrict(groups,a):
    return frozenset(g&a for g in groups if len(g&a)>1)


def covers(t,y,v):
    # A restriction of t must be present in y, or have at most one survivor.
    choices = []
    for g in ordered(t-y):
        options = sorted(set(mask(g^s) for s in y|singles(g)),key=lambda a:(a.bit_count(),a))
        row = []
        for p in options:
            if not any(x&p==x for x in row):
                row.append(p)
        assert row and row[0]>0
        choices.append(tuple(row))
    return tuple(choices)


def best(clauses,v):
    # Union cost in meter units. Branch on an unsatisfied clause. The
    # maximum of its minimum individual charges is an admissible bound.
    total = mask(v)
    incumbent = total
    seen = set()

    def visit(bits):
        nonlocal incumbent
        if bits in seen or bits.bit_count()>=incumbent.bit_count():
            return
        seen.add(bits)
        active = []
        for row in clauses:
            if any((bits&p)==p for p in row):
                continue
            ways = sorted(set(bits|p for p in row),key=lambda w:(w.bit_count(),w))
            if ways[0].bit_count()>=incumbent.bit_count():
                return
            active.append(ways)
        if not active:
            incumbent = bits
            return
        focus = max(active,key=lambda z:(z[0].bit_count(),-len(z)))
        for b in focus:
            if b.bit_count()>=incumbent.bit_count():
                break
            visit(b)
    visit(0)
    return frozenset(i for i in v if not incumbent&(1<<i))


def construct(t,y,v,a):
    """Try a completion that retains every old group on the given meters."""
    kids = children(t,v)
    have,need = restrict(t,a),restrict(y,a)
    assert have<=need
    if a in need and all(g&a for g in kids[v]):
        return None
    extra = set()
    for c in need-have:
        p = min((g for g in kids if c<=g),key=len)
        g = frozenset.union(*(h for h in kids[p] if c&h))
        assert g<p and g&a==c
        extra.add(g)
    assert valid(t|extra) and restrict(t|extra,a)==need
    return frozenset(extra)


def proof(t,y,v):
    plus,minus = covers(t,y,v),covers(y,t,v)
    a,b,c = [best(rows,v) for rows in (plus,minus,plus+minus)]
    assert restrict(t,a)<=restrict(y,a)
    assert restrict(y,b)<=restrict(t,b)
    assert restrict(y,c)==restrict(t,c)
    assert restrict(y,a&b)==restrict(t,a&b)
    assert len(c)==kept(t,y,v)
    extra = construct(t,y,v,a)
    if extra is not None:
        assert kept(t|extra,y,v)==len(a)
    subset = frozenset(g for g in t if g&b in restrict(y,b))
    assert restrict(subset,b)==restrict(y,b) and kept(subset,y,v)==len(b)
    f,m,d = len(v-a),len(v-b),len(v-c)
    assert max(f,m)<=d<=f+m and (f==0)==(t<=y) and (m==0)==(y<=t)
    return dict(loss=d,extra=f,missing=m,overlap=f+m-d,delete=[sorted(v-w) for w in (a,b,c)],
                extend=pruning.supports(extra) if extra is not None else None,
                given=pruning.supports(t-y),absent=pruning.supports(y-t),
                true_cabinets=len(t&cabinets(y)),false=len(t-y),true=len(t&y))


@lru_cache(maxsize=None)
def check(t,y,v):
    assert valid(t) and valid(y) and all(g<v and len(g)>1 for g in t|y)
    return proof(t,y,v)


def trade(t,y,v,h):
    """Fewest groups that must be released before any additions to reach h."""
    assert h<=len(v)
    diff = ordered(t-y)
    # Removing a group already in y never improves the relaxed obstruction.
    frontier = []
    for size in range(len(diff)+1):
        optimum = -1
        witness = None
        for cuts in combinations(diff,size):
            fixed = t-frozenset(cuts)
            a = best(covers(fixed,y,v),v)
            optimum = max(optimum,len(a))
            if len(a)>=h:
                extra = construct(fixed,y,v,a)
                if extra is not None:
                    candidate = fixed|extra
                    assert valid(candidate) and kept(candidate,y,v)>=h
                    witness = dict(release=pruning.supports(cuts),addition=pruning.supports(extra),
                                   discarded=sorted(v-a))
        frontier.append(optimum)
        if optimum>=h:
            assert witness is not None,(h,frontier,diff)
            return dict(min_remove=size,keep=frontier,witness=witness)
    raise AssertionError("the reference itself must be attainable")


def analyse(arm,y,v,target):
    work = arm["trace"]
    assert not arm["pruned"] and not arm["undecided"]
    assert work["root_swap"] is None or work["root_swap"]["skipped"]
    t = first = tree(work["first"]["tree"])
    onset = check(first,y,v)
    passes = []
    for st,info in zip(work["passes"],arm["passes"],strict=True):
        assert tree(st["start"])==t
        new = tree(info["added"])
        before = t|new
        after = tree(st["price"])
        swap = tree(st["swap"])
        assert not t&new and after<=before
        assert bool(st["reselect"]) or before==after
        if st["reselect"]:
            assert st["reselect"]["pool"]==len(before)
        cut = before-after
        a,b,c,d = [check(z,y,v)for z in (t,before,after,swap)]
        assert a["extra"]<=b["extra"]>=c["extra"]
        assert a["missing"]>=b["missing"]<=c["missing"]
        passes.append(dict(start=a,union=b,selected=c,swap=d,
                           added=pruning.supports(new),removed=pruning.supports(cut),
                           removed_true=len(cut&y),removed_false=len(cut-y),
                           selection=st["reselect"]))
        t = swap
    assert t==tree(work["before_end"])
    returned = tree(arm["tree"])
    assert returned==tree(work["after_end"])
    end = check(returned,y,v)
    q = trade(returned,y,v,target)
    return dict(first=onset,passes=passes,end=end,repair=q,polish=work["polish"],
                loss_above_target=target+end["loss"]-len(v),
                over_before_additions=target+end["extra"]-len(v),
                over_before_deletions=target+end["missing"]-len(v))


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    start = time.perf_counter()
    data = {k:day.read(f"phaseP/p_8d_{k}_s8183.jsonl") for k in ("V","N","P","B","1","G")}
    assert all(len(w)==48 and set(w)==set(data["V"])for w in data.values())
    out = []
    for key,base in sorted(data["V"].items()):
        f = feeder(base)
        assert f.seed<=83 and f.hours==192
        name = f.label.removeprefix("edp_dev_")+f" s{f.seed}"
        y,v = tree(f.truth()[0]),frozenset(range(f.n))
        target = kept(tree(base["arms"]["VAS"]["tree"]),y,v)
        results = {}
        for k,a in data.items():
            assert a[key]["feeder"]==base["feeder"]
            label = "VAS"+("" if k=="V" else k)
            try:
                results[label] = analyse(a[key]["arms"][label],y,v,target)
            except Exception:
                print("failed",key,label)
                raise
        out.append(dict(case=name,n=f.n,target=target,arms=results))
        if len(out)%8==0:
            print(len(out),name,check.cache_info().currsize,round(time.perf_counter()-start,1))
    for k in out[0]["arms"]:
        e = [q["arms"][k]["end"]for q in out]
        print(k,[sum(r[tag]for r in e)for tag in ("loss","extra","missing","overlap","false","true_cabinets")],
              sum(r["extend"] is None for r in e))
    report = dict(cases=out,seconds=time.perf_counter()-start,script_sha256=pruning.sha(__file__),
                  revision=day.REC,checked=check.cache_info().currsize)
    with args.output.open("x",encoding="utf8") as f:
        json.dump(report,f,allow_nan=False,default=lambda x:x.item(),sort_keys=True)


if __name__=="__main__":
    main()
