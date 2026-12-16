"""Necessary score inequalities at a fixed reference, for every line charge.

After check_reference_lines.py and check_one_meter_prices.py:
  python -B paper/check_price_limits.py --pruning FILE --prices FILE --lines FILE --pairs FILE --output new.json

No solves or changes to the estimator. The same score shift per optional
line applies to every input. The pruning margin can additionally be required
at the reference. Every lower-scoring witness is a feasible tree even when
that witness itself fails the extra pruning condition.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
import math
from pathlib import Path

import check_one_meter_prices as prices
import check_pair_inversion as pairs
import check_reference_lines as lines
import check_reference_pruning as pruning


GUARD = 1.e-5


def eligible(rows, offset, prune):
    """Intersect affine constraints. offset relaxes each reference inequality."""
    left, right, same = -math.inf, math.inf, math.inf
    for slope, delta in rows:
        if slope>0:
            left = max(left,(-delta-offset)/slope)
        elif slope<0:
            right = min(right,(-delta-offset)/slope)
        else:
            same = min(same,delta+offset)
    if prune is not None:
        right = min(right, prune+offset)
    return left, right, same


def retain(constraints):
    # A finite list of integer slopes. Keep all minimising directions.
    out = {}
    for slope, delta in constraints:
        out[slope] = min(delta, out.get(slope,math.inf))
    return sorted(out.items())


def adjudicate(row, charge, line, pair):
    assert row["case"]==charge["case"]==line["case"]
    assert row["digest"]==charge["digest"]==line["digest"]
    assert row["n"]==charge["n"]==line["n"]
    assert len(line["swaps"])==len(row["certificate"])
    assert abs(charge["beta"]-line["beta"]) < GUARD
    assert line["max_error"]<GUARD
    ref = charge["states"][0]
    info = charge["conditions"]
    assert ref["kept"]==row["n"]
    assert ref["max_error"] < GUARD
    assert row["max_gap"] < GUARD
    near = [(int(j),q["best"]["delta"]) for j,q in ref["slopes"].items() if q["best"]]
    assert min(d for _,d in near)==ref["best"]["delta"]
    drop = min(a["cost"] for a in row["certificate"])
    margin = min(a["margin"] for a in row["certificate"])
    assert drop==info["drop"] and margin==info["terminal"]
    child = [e["bounded"] for u in pair.get("laterals",{}).get("observed",[])
             for t in u["targets"] for e in t["edits"]]
    if child:
        assert pair["digest"]==row["digest"]
    assert sum(x<0 for x in child)==info["child"]
    local = retain(near+[(-1,drop)]+[(0,x) for x in child])
    l,u,a = eligible(local,0.,None)
    assert l==info["left"] and u==info["uncharged"]
    assert (a<0)==bool(info["same"] or info["child"])
    extra = min(z["delta"] for z in line["additions"])
    switch = min(z["delta"] for z in line["swaps"])
    assert not child or switch<=min(child)+GUARD
    broad = retain(local+[(1,extra),(0,switch)])
    known = [row["pruned"]["final"]]+[t["assessed"] for t in row["estimates"].values()]
    more = [(len(r["added"])-len(r["missing"]),r["delta"])
            for r in known if r["added"] or r["missing"]]
    all_rows = retain(broad+more)
    observed = row["estimates"]["XD"]["assessed"]
    return dict(case=row["case"], digest=row["digest"], hours=row["hours"], n=row["n"],
                beta=charge["beta"], exact=observed["kept"]==row["n"],
                optional=len(row["certificate"]), margin=margin, child=len(child),
                near=near, local=local, broad=broad, extended=all_rows)


def curve(items, family, use_margin, offset):
    valid, same_negative = [], []
    for r in items:
        limit = r["margin"] if use_margin else None
        l,u,a = eligible(r[family],offset,limit)
        if a<0:
            same_negative.append(r["case"])
        elif l<=u:
            valid.append((r["case"],l,u))
    endpoints = sorted({q for _,l,u in valid for q in (l,u)})

    def passing(p):
        return [name for name,l,u in valid if l<=p<=u]

    # Counting endpoints as well as open intervals includes zero-width optima.
    best = max(len(passing(p)) for p in endpoints)
    points = [(q,q) for q in endpoints if len(passing(q))==best]
    pieces = [(l,u) for l,u in zip(endpoints,endpoints[1:]) if len(passing((l+u)*.5))==best]
    merged = []
    for l,u in sorted(points+pieces):
        if merged and l==merged[-1][1]:
            merged[-1][1] = u
        else:
            merged.append([l,u])
    return dict(already=passing(0.), possible=len(valid), best=best,
                equal_count=same_negative, intervals=merged)


def exclusions(items,family):
    """For any global minimiser, 1 loss if Y loses and 2 if the radius-one ball loses."""
    out = []
    for r in items:
        nearby = min([0.]+[d for _,d in r["near"]])
        d = min(q for _,q in r[family])
        assert abs(d)>GUARD
        if d < nearby-GUARD:
            loss = 2
        else:
            assert d>=nearby-1.e-7
            loss = int(d<0.)
        out.append(dict(case=r["case"], n=r["n"], exact=r["exact"], hours=r["hours"],
                        value=d, radius_one=nearby, loss=loss))
    return out

def uniform_loss(items, family, offset):
    # Lower envelopes of known score differences and of the radius-one
    # competitors including Y. Loss 2 needs a strict gap to every member.
    breaks = {0.}
    families = []
    for r in items:
        current, close = r[family], r["near"]+[(0,0.)]
        families.append((current,close))
        for s,x in current:
            for t,y in close:
                if t!=s:
                    breaks.add((x+offset-y)/(t-s))
    points = sorted(breaks)
    tests = [points[0]-1.,points[-1]+1.]
    tests += points+[(x+y)*.5 for x,y in zip(points,points[1:])]

    def total(t):
        lost = 0
        for full,near in families:
            x = min(d+j*t for j,d in full)+offset
            y = min(d+j*t for j,d in near)
            lost += int(x < -1.e-9)+int(x < y-1.e-9)
        return lost

    return min(total(p) for p in tests)


def conflict(items):
    # Minimum possible maximum advantage of a tested rival, on the
    # already correct records. All their nontrivial slopes have |s|<=1.
    exact = [r for r in items if r["exact"]]
    assert all(abs(j)<=1 for r in exact for j,_ in r["extended"])
    constraints = [eligible(r["extended"],0.,None) for r in exact]
    left = max(l for l,u,a in constraints)
    right = min(u for l,u,a in constraints)
    zero = min(a for l,u,a in constraints)
    t = (left+right)*.5
    err = max(-zero,.5*(left-right),0.)
    assert abs(min(d+j*t for r in exact for j,d in r["extended"])+err)<1.e-8
    return dict(left=left,right=right,worst=err,shift=t,
                increase=[r["case"] for r,(l,u,a) in zip(exact,constraints) if l==left],
                decrease=[r["case"] for r,(l,u,a) in zip(exact,constraints) if u==right])


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    modules = dict(pruning=pruning,prices=prices,lines=lines,pairs=pairs)
    for key in list(modules)+["output"]:
        parser.add_argument("--"+key,type=Path,required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    inputs, hashes = {}, {}
    for name,mod in modules.items():
        path = getattr(args,name)
        data = json.loads(path.read_bytes())
        assert data["script_sha256"]==pruning.sha(mod.__file__)
        hashes[name+"_sha256"] = pruning.sha(path)
        inputs[name] = data
    assert inputs["pruning"]["pairs_sha256"]==hashes["pairs_sha256"]
    for k in ("prices","lines"):
        assert inputs[k]["pruning_sha256"]==hashes["pruning_sha256"]
    indexed = {r["digest"]:r for r in inputs["pairs"]["cases"] if "digest" in r}
    items = [adjudicate(a,b,c,indexed.get(a["digest"],{}))
             for a,b,c in zip(*(inputs[k]["cases"] for k in ("pruning","prices","lines")),strict=True)]
    assert len({r["digest"] for r in items})==len(items)==96
    assert sum(r["child"] for r in items)==1584
    report = {}
    for family in ("local","broad","extended"):
        loss = exclusions(items,family)
        out = dict(exclusions=loss, minimum_loss=uniform_loss(items,family,GUARD))
        print(family,Counter((r["exact"],r["loss"]) for r in loss),out["minimum_loss"])
        for name,require in (("bare",False),("prune",True)):
            summary = curve(items,family,require,0.)
            for margin in (-GUARD,GUARD):
                other = curve(items,family,require,margin)
                for field in ("already","possible","best","equal_count"):
                    assert summary[field]==other[field]
            print(name,len(summary["already"]),summary["possible"],summary["best"],summary["intervals"])
            out[name] = summary
        report[family] = out
    final = dict(cases=items, limits=report, conflict=conflict(items),
                 script_sha256=pruning.sha(__file__), **hashes)
    print(final["conflict"])
    with args.output.open("x",encoding="utf8") as s:
        json.dump(final,s,allow_nan=False)


if __name__ == "__main__":
    main()
