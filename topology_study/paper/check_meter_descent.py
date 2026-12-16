"""Fixed-data reachability bound for strict decreases at distance one.

From topology_study after the checks of one-meter counts and prices:
  python -B paper/check_meter_descent.py --data-root ROOT --pruning FILE --prices FILE --counts FILE --output new.json

Start only at the two already delivered supports of each archived input.
A directed edge represents any cheaper tree at rooted agreement distance
one. The bound allows arbitrary sequences of such edges, including
intermediate states that would fail terminal pruning.
"""

from __future__ import annotations

import argparse
from functools import lru_cache
import json
from pathlib import Path

from check_cabinet_derivations import initialise_inputs, kept, tree
import check_fixed_scores as scores
import check_one_meter_counts as counts
import check_one_meter_prices as price
import check_pruning_ceiling as ceiling
import check_reference_pruning as pruning
from check_stopped_pairs import records


def changed(x, data):
    old = tree(data["removed"])
    new = tree(data["added"])
    assert old <= x and not new & x
    return (x-old) | new


def verify(f, y, prior, row, sizes):
    key = row["case"]
    assert key == prior["case"] == sizes["case"] and row["digest"] == prior["digest"]
    v = frozenset(range(f.n))
    queue, node_ids, graph, cached = [], {}, [], {}
    inp = None

    def add(x, delta, stable):
        if x in node_ids:
            node = graph[node_ids[x]]
            assert abs(node["delta"]-delta)<1.e-5 and node["stable"] == stable
        else:
            node_ids[x] = len(queue)
            queue.append(x)
            graph.append(dict(delta=delta, stable=stable, kept=kept(x,y,v), out=[]))
        return node_ids[x]

    roots = {}
    for side, i in row["arms"].items():
        rec = prior["estimates"][side]["assessed"]
        t = ceiling.endpoint(y,rec)
        already = row["states"][i]
        counts0 = sizes["counts"][side]
        assert already["size"] == counts0["count"] and already["direct"]["size"]==counts0["direct"]
        cached[t] = already
        roots[side] = add(t,rec["delta"],True)
    if row["states"][0]["lower"] == 0:
        cached[y] = row["states"][0]

    for j,x in enumerate(queue):
        node = graph[j]
        if x in cached:
            info = cached[x]
            node["new"] = False
        else:
            if inp is None:
                inp, detail, *_ = scores.measured(f,None,"passive",None)
                assert detail["obs_sha256"]==prior["digest"] and inp[3]==y
            assert x != y
            info = price.compare(inp,v,y,x,prior["raw"]+node["delta"])
            node["new"] = True
        totals = counts.count(x,v)
        assert info["lower"] == len(info["better"])
        assert node["kept"]==info["kept"] and totals["count"]==info["size"]
        assert totals["direct"]==info["direct"]["size"]
        node.update(alternatives=info["size"], margin=info["best"]["delta"], error=info["max_error"])
        for e in info["better"]:
            t = changed(x,e)
            assert e["delta"] < -e["error"]-price.TOL
            assert kept(x,t,v)==f.n-1 and e["kept"]==kept(t,y,v)
            k = add(t,node["delta"]+e["delta"],e["failing"]==0)
            assert k != j and graph[k]["delta"]<node["delta"]
            node["out"].append(dict(to=k, direct=e["direct"], change=e["delta"],
                                     slope=e["slope"], meters=e["meters"]))
    assert len(queue)==len(graph)

    @lru_cache(None)
    def reach(j, mode):
        out = [e["to"] for e in graph[j]["out"] if
               (mode!="every" or graph[e["to"]]["stable"]) and (mode!="direct" or e["direct"])]
        return frozenset({j}).union(*(reach(k,mode) for k in out))

    @lru_cache(None)
    def depth(j):
        return max([0]+[1+depth(e["to"]) for e in graph[j]["out"]])

    per_arm = {}
    for tag,j in roots.items():
        item = dict(origin=j, kept=graph[j]["kept"], depth=depth(j))
        for mode in ("all", "last", "every", "direct"):
            eligible = [k for k in reach(j,mode) if mode!="last" or graph[k]["stable"]]
            item[mode] = max(graph[k]["kept"] for k in eligible)
        per_arm[tag] = item
    return dict(case=key, n=f.n, digest=row["digest"], graph=graph, arms=per_arm)


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("data-root","pruning","prices","counts","output"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    initialise_inputs(args.data_root)
    points = json.loads(args.prices.read_bytes())
    sizes = json.loads(args.counts.read_bytes())
    prev = json.loads(args.pruning.read_bytes())
    for ref, module in [(points,price),(sizes,counts),(prev,pruning)]:
        assert ref["script_sha256"] == pruning.sha(module.__file__)
    assert sizes["pruning_sha256"]==points["pruning_sha256"]==pruning.sha(args.pruning)
    out = []
    for (f, _, _, ts), a,b,c in zip(records(),prev["cases"],points["cases"],sizes["cases"],strict=True):
        result = verify(f,ts["Y"],a,b,c)
        out.append(result)
        if any(v["out"] for v in result["graph"]):
            print(a["case"],len(result["graph"]),result["arms"],flush=True)
    assert len(out)==96
    summary = dict(cases=out, script_sha256=pruning.sha(__file__), prices_sha256=pruning.sha(args.prices),
                   counts_sha256=pruning.sha(args.counts),pruning_sha256=pruning.sha(args.pruning))
    with args.output.open("x", encoding="utf8") as stream:
        json.dump(summary,stream,default=lambda x:x.item(),allow_nan=False)


if __name__ == "__main__":
    main()
