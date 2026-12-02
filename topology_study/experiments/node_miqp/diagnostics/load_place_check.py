"""Does Algorithm 1 (revised, S) place an unmetered load right? On the 12-meter check feeder (node_study.LoadFeeder:
laterals of 2 meters; laterals 0, 2 and 3 behind a shared segment), with one load at the LV board (outside every
line), at lateral 1's bus (inside lateral 1 only) or at lateral 2's bus (inside lateral 2 and the shared segment), of
2%, 5% or 10% of the metered power: the gate's share, the tree's right paths and lines, the load's path against the
truth, its place gap (decided at m) and its evidence (no load against the load, eq. 12). Run from topology_study:
    python -B experiments/node_miqp/diagnostics/load_place_check.py OUT.jsonl WORKERS
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

PLACES = {-1: "board", 1: "lateral 1", 2: "lateral 2 (behind the shared segment)"}
SHARES = (.02, .05, .10)


def job(args):
    block, share = args
    import os
    sys.path.insert(0, os.path.join(os.getcwd(), "standalone"))
    import alg1
    from ptid.runs.node_study import LoadFeeder, Simulator, truth
    f = LoadFeeder(blocks=6, per=2, shared=(0, 2, 3), r_shared=.012, excitation=.32, hours=192, seed=3,
                   hidden=(block, share))
    data = Simulator(f).history()
    a = alg1.algorithm1(data, "S")
    true = set(map(tuple, truth(f)[0]))
    tree = [tuple(C) for C in a["tree"]]
    place = a["load"]
    path = lambda T, i: frozenset(C for C in T if i in C)
    cert = {tuple(i for i in json.loads(L) if i < f.n): c["decided"] for L, c in a["certified"].items()}
    return dict(place=PLACES[block], share=share, gate=None if place is None else round(place["share"], 4),
                right=sum(path(tree, i) == path(true, i) for i in range(f.n)), n=f.n, extra=len(set(tree)-true),
                missing=len(true-set(tree)), certified={str(list(k)): v for k, v in cert.items()},
                true_path=[list(C) for C in f.source_lines()],
                path=None if place is None else place["path"],
                path_right=None if place is None else sorted(map(tuple, place["path"])) == sorted(f.source_lines()),
                place_gap=None if place is None else round(place["gap"], 2),
                decided=None if place is None else place["decided"],
                evidence=None if place is None else {k: (None if v is None else round(v, 1)) for k, v in
                                                     place["evidence"].items() if k in ("estimate", "lower", "upper")},
                seconds=round(a["seconds"]))


if __name__ == "__main__":
    jobs = [(b, s) for b in PLACES for s in SHARES]
    with ProcessPoolExecutor(int(sys.argv[2])) as pool, open(sys.argv[1], "w") as out:
        for r in pool.map(job, jobs):
            out.write(json.dumps(r)+"\n")
            print(f"{r['place']:40s} {100*r['share']:3.0f}%: gate {r['gate']}, right {r['right']}/{r['n']}, extra "
                  f"{r['extra']}, path {r['path']} (true {r['true_path']}) right {r['path_right']}, place gap "
                  f"{r['place_gap']} decided {r['decided']}, evidence {r['evidence']}, {r['seconds']} s", flush=True)
