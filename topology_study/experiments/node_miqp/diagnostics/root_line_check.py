"""Is a missed cabinet line a lack of evidence or a failed search? (the user, 2026-12-01, M2p_1: "check if 7 days
passive can help guess the true root line"). For one case, on D passive days, and for each tree of the logged ladder
(the 6-day and 7-day starts, the 8 + 0 tree; and the true tree without that cabinet line):
  - evidence: H(T) - H(T + L*) for each true cabinet line L* the tree misses, when L* is a union of children of the
    node that should hold it (otherwise "not a union": the tree's other lines cross it);
  - search: the node MIQP's best new line at that node (as probe_cert.new_lines asks it, 60 s, warm start), its gain,
    and its overlap with L* (shared meters / union); with --long also a 300 s solve without the warm start.
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/root_line_check.py FEEDER [--days 6,7,8] [--long]
"""
import argparse
import json
import time

from ptid.method.search import node_miqp
from ptid.method.sets import basis, canonical, children
from ptid.runs import main_cases as mc
from ptid.runs.node_study import Simulator, model_of, root_lines, score, truth, union_search

E = "experiments/node_miqp/"


def logged_trees(name):
    out = {}
    for line in open(E+"mg_bal81_probe.jsonl"):
        r = json.loads(line)
        if name in r["feeder"]:
            out["8+0"] = r["proposed_finished"]["tree"]
            out["7 passive"] = r["splits"]["1"]["start"]["tree"]
            feeder = r["feeder"]
    for line in open(E+"mg_bal81_6p1.jsonl"):
        r = json.loads(line)
        if name in r["feeder"]:
            out["6 passive"] = r["splits"]["2"]["start"]["tree"]
    return feeder, out


def holder(tree, L, leaves):
    """The node of `tree` that would hold line L: the smallest line (or the root) containing it."""
    fam = canonical([*basis(leaves), *tree])
    return min((C for C in fam if set(L) < set(C)), key=len)


def check(model, tree, L, seconds, warm=True):
    tree = canonical(tree)
    node = holder(tree, L, model.leaves)
    kids = list(children(canonical([*basis(model.leaves), *tree]), model.leaves)[node])
    union = all(set(k) <= set(L) or not set(k) & set(L) for k in kids)
    h0 = score(model, tree)
    gain = h0-score(model, canonical([*tree, L])) if union else None
    t0 = time.perf_counter()
    start = union_search(model, tree, kids) if warm else None
    S, _, status = node_miqp(model, tree, kids, seconds, start=start)[:3]
    found = None if S is None else tuple(sorted(S))
    g = None if found is None else h0-score(model, canonical([*tree, found]))
    overlap = None if found is None else len(set(found) & set(L))/len(set(found) | set(L))
    return dict(children=len(kids), union=union, gain_true=None if gain is None else round(gain, 2),
                miqp_size=None if found is None else len(found), miqp_gain=None if g is None else round(g, 2),
                overlap=None if overlap is None else round(overlap, 2), exact=found == tuple(sorted(L)),
                status=int(status), seconds=round(time.perf_counter()-t0))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("feeder")
    p.add_argument("--days", default="6,7,8")
    p.add_argument("--long", action="store_true")
    a = p.parse_args()
    name, trees = logged_trees(a.feeder)
    pool, layout, draw, _, seed = name.replace("main_edp_", "").split("_")
    f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
    true = canonical(truth(f)[0])
    cabs = [tuple(sorted(L)) for L in root_lines(f)]
    sim = Simulator(f)
    for days in map(int, a.days.split(",")):
        model, _ = model_of(sim.hours(0, 24*days))
        for L in cabs:
            ev = score(model, canonical(C for C in true if C != L))-score(model, true)
            print(json.dumps(dict(feeder=name, days=days, line=len(L), tree="true", evidence=round(ev, 2))), flush=True)
        for tname, T in [*trees.items(), *((f"true without the {len(L)}-line", [C for C in true if C != L])
                                             for L in cabs)]:
            T = canonical(T)
            for L in cabs:
                if L in T:
                    continue
                out = dict(feeder=name, days=days, tree=tname, line=len(L), **check(model, T, L, 60.))
                if a.long and not out["exact"]:
                    out["long"] = check(model, T, L, 300., warm=False)
                print(json.dumps(out), flush=True)


if __name__ == "__main__":
    main()
