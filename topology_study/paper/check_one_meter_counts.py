"""Count distance-one rooted trees and direct meter destinations without fitting.

From topology_study after check_agreement_one.py:
  python -B paper/check_one_meter_counts.py --data-root ROOT --pruning FILE --one FILE --output new.json

Independently construct all rooted hierarchies through six labels. Compare
pairs of restricted trees, direct destinations and the local counting formula.
The archived counts need only the reference and recorded meter groups.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from itertools import product
import json
from pathlib import Path

import check_agreement_one as one
from check_cabinet_derivations import children, initialise_inputs
import check_pruning_ceiling as ceiling
import check_reference_pruning as pruning
from check_stopped_pairs import records


def alltrees(v):
    if len(v) < 2:
        yield frozenset()
        return

    def blocks(seq):
        if not seq:
            yield []
            return
        first = seq[0]
        for part in blocks(seq[1:]):
            yield [frozenset([first])]+part
            for j in range(len(part)):
                yield part[:j]+[part[j]|{first}]+part[j+1:]
    for part in blocks(sorted(v)):
        if len(part)==1:
            continue
        for trees in product(*(alltrees(a) for a in part)):
            yield frozenset(a for a in part if len(a)>1).union(*trees)


def count(t, v):
    """Local counts of shared vertices, shared edges and repeated contractions."""
    ch = children(t,v)
    leaves = {p:sum(len(q)==1 for q in ch[p]) for p in t|{v}}
    deg = {p:len(ch[p]) for p in ch}
    vertex = edge = excess = 0
    for p in t|{v}:
        kids = ch[p]
        pair = leaves[p]*(leaves[p]-1)//2
        cherries = sum(len(q)==2 for q in kids)
        if p==v or deg[p]>=4:
            vertex += pair
        elif deg[p]==3:
            edge += pair
        if p==v or deg[p]>=3:
            vertex += cherries
        else:
            edge += cherries
            edge += leaves[p]*sum(leaves[q] for q in kids if deg[q]==2)
        for c in kids:
            if len(c)==1:
                continue
            a = (leaves[c] if deg[c]==2 else 0)+int(p!=v and len(p)-len(c)==1)
            excess += max(0,a-1)
    collapsed = sum(leaves[p] for p in t if deg[p]==2)
    triple = 3*sum(len(p)==3 for p in t)
    n = len(v)
    m = len(t)
    r = int(any(len(p)==n-1 for p in t))
    total = (n-r)*(n-1+2*m)-2*collapsed
    distinct = total-vertex-3*edge+triple
    direct = (n-r)*m-excess
    return dict(lines=m, raw=total, vertex=vertex, edge=edge, triple=triple,
                count=distinct, direct=direct, excess=excess)


def direct_moves(t,v):
    # Only direct placements in the one-meter agreement family are counted.
    # A root with one solitary leaf and one all-other group is special.
    return {s for i in v if v-{i} not in t for s in ceiling.polish(t,v,i) if s!=t}


def verify_small(n):
    v = frozenset(range(n))
    trees = list(alltrees(v))
    assert len(trees)==len(set(trees))
    by_label = [defaultdict(list) for i in v]
    for j,t in enumerate(trees):
        for i in v:
            key = frozenset(s-{i} for s in t if len(s-{i})>=2)
            by_label[i][key].append(j)
    moves = [direct_moves(t,v) for t in trees]
    total = 0
    for j,t in enumerate(trees):
        freq = Counter()
        for i in v:
            key = frozenset(s-{i} for s in t if len(s-{i})>=2)
            freq.update(by_label[i][key])
        del freq[j]
        c = count(t,v)
        assert c["raw"]==sum(freq.values()) and max(freq.values())<=3
        assert c["vertex"]+3*c["edge"]==sum(m*(m-1)//2 for m in freq.values())
        assert c["triple"]==sum(m==3 for m in freq.values())
        assert c["count"]==len(freq) and c["direct"]==len(moves[j])
        assert moves[j]<={trees[k] for k in freq}
        for k in freq:
            dk = len(trees[k])-len(t)
            assert abs(dk)<=1
            forward = trees[k] in moves[j]
            back = t in moves[k]
            assert (int(back)-int(forward))==dk
        total += len(freq)
    return dict(n=n, trees=len(trees), oriented=total)


def check(t, v):
    result = count(t, v)
    assert not any(len(g)==len(v)-1 for g in t)
    all_t = {s for i in v for s in one.lifts(t,v,i) if s!=t}
    moves = direct_moves(t,v)
    assert len(all_t)==result["count"] and len(moves)==result["direct"]
    assert moves<=all_t
    result["less"] = sum(len(s)<len(t) for s in all_t)
    result["same_direct"] = sum(len(s)==len(t) for s in moves)
    result["same_split"] = sum(len(s)==len(t) for s in all_t-moves)
    result["more"] = sum(len(s)>len(t) for s in all_t)
    assert result["less"]+result["same_direct"]==result["direct"]
    assert result["same_split"]+result["more"]==len(all_t-moves)
    return result


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("data-root", "pruning", "one", "output"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    small = [verify_small(n) for n in range(3,7)]
    print(small,flush=True)
    initialise_inputs(args.data_root)
    prev = json.loads(args.pruning.read_bytes())
    near = json.loads(args.one.read_bytes())
    assert near["pruning_sha256"] == pruning.sha(args.pruning)
    assert near["script_sha256"] == pruning.sha(one.__file__)
    assert prev["script_sha256"] == pruning.sha(pruning.__file__)
    local = {r["case"]:r for r in near["cases"]}
    assert len(local) == len(near["cases"]) == len(prev["cases"]) == 96
    results = []
    cache = {}
    for (f, _, _, ts), prior in zip(records(), prev["cases"], strict=True):
        v = frozenset(range(f.n))
        y = ts["Y"]
        fixed = {tag:ceiling.endpoint(y,z["assessed"]) for tag,z in prior["estimates"].items()}
        fixed["reference"] = y
        details = {}
        for tag,t in fixed.items():
            key = (t,v)
            if key not in cache:
                cache[key] = check(t,v)
            details[tag] = cache[key]
        assert details["reference"]["count"]==local[prior["case"]]["candidates"]
        results.append(dict(case=prior["case"], n=f.n, counts=details))
    print(len(cache), "different trees",flush=True)
    output = dict(cases=results, small=small, different=len(cache), script_sha256=pruning.sha(__file__),
                  pruning_sha256=pruning.sha(args.pruning), one_sha256=pruning.sha(args.one),
                  ceiling_sha256=pruning.sha(ceiling.__file__))
    with args.output.open("x", encoding="utf8") as stream:
        json.dump(output, stream, allow_nan=False)


if __name__ == "__main__":
    main()
