"""Does the score prefer a wrong tree on passive data? (2026-12-01: in two combined 7 + 1 replays a wrong tree beat a
near-true one by m: N0_1 in the day, M2p_1 at the end of the day.) For one case of a replay file, H on D passive days
(no probing) of the true tree, the split's start tree, the day's end leader and the day's final tree, with each tree's
meters on the right path. If the wrong tree scores below the truth on passive data, the score itself prefers it; if
not, the probing day's data moved it. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/score_check.py ROWS FEEDER [K [DAYS]]
"""
import json
import sys

from ptid.method.sets import canonical
from ptid.runs import main_cases as mc
from ptid.runs.node_study import Simulator, model_of, score, truth


def path(tree, i):
    return frozenset(tuple(sorted(C)) for C in tree if i in C)


rows, name = sys.argv[1], sys.argv[2]
k = sys.argv[3] if len(sys.argv) > 3 else "1"
days = [int(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else [6, 7, 8]
r = next(json.loads(x) for x in open(rows) if name in json.loads(x)["feeder"])
pool, layout, draw, _, seed = r["feeder"].replace("main_edp_", "").split("_")
f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
T = canonical(truth(f)[0])
S = r["splits"][k]
d = S["days"][0]
trees = {"true": T, "start": S["start"]["tree"], "end leader": d["targets"].get("lead_tree"), "final": d["tree"]}
sim = Simulator(f)
for D in days:
    model, _ = model_of(sim.hours(0, 24*D))
    h0 = score(model, T)
    out = {}
    for t, tree in trees.items():
        if tree is None:
            continue
        tree = canonical(tree)
        right = sum(path(tree, i) == path(T, i) for i in range(f.n))
        out[t] = f"{right}/{f.n} H-H(true) {score(model, tree)-h0:+.2f}"
    print(json.dumps(dict(feeder=r["feeder"], days=D, **out)), flush=True)
