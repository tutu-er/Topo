"""Did the probing day's own data move the score to a wrong tree? (2026-12-01: in the combined 7 + 1 replay of M2p_1
the end of the day's Algorithm 1 tree, 21/74 right, replaced the day's leader, 70/74, although on passive data it
scores about 9 worse.) Rebuilds the day's data from the logged hourly orders (kW, rounded to 0.01) exactly as
probe_cert.probe_day joins it, then H - H(true) on: the passive days alone, the passive days plus the probing day,
and the passive days plus the same day without orders (its passive readings), for the true tree, the start tree,
the day's leader and the day's final tree. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/day_data_check.py ROWS FEEDER [K]
"""
import json
import sys

import numpy as np

from ptid.method.sets import canonical
from ptid.runs import main_cases as mc, probe_cert as P
from ptid.runs.node_study import BASE_KW, Simulator, join, model_of, score, truth


def path(tree, i):
    return frozenset(tuple(sorted(C)) for C in tree if i in C)


rows, name = sys.argv[1], sys.argv[2]
k = sys.argv[3] if len(sys.argv) > 3 else "1"
r = next(json.loads(x) for x in open(rows) if name in json.loads(x)["feeder"])
pool, layout, draw, _, seed = r["feeder"].replace("main_edp_", "").split("_")
f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
T = canonical(truth(f)[0])
S = r["splits"][k]
d = S["days"][0]
trees = {"true": T, "start": canonical(S["start"]["tree"]), "end leader": canonical(d["targets"]["lead_tree"]),
         "final": canonical(d["tree"])}
sim = Simulator(f)
start = f.hours-24*int(k)
passive = sim.hours(0, start)
probed, quiet, total = passive, passive, 0.
for h, e in enumerate(d["hourly"]):
    u = None
    if e.get("order"):
        u = np.zeros(f.n)
        for i, a in e["order"].items():
            u[int(i)] = a/BASE_KW
        total += np.abs(u).sum()*BASE_KW
    probed = join(probed, sim.hours(start+h, 1, u, None if u is None else P.ORDER_TAN*u))
    quiet = join(quiet, sim.hours(start+h, 1))
print(f"{r['feeder']}: {sum(1 for e in d['hourly'] if e.get('order'))} order hours, {total:.0f} kWh of orders")
for label, data in (("passive days", passive), ("+ the probing day", probed), ("+ the same day, no orders", quiet)):
    model, _ = model_of(data)
    h0 = score(model, T)
    out = {t: f"{sum(path(tr, i) == path(T, i) for i in range(f.n))}/{f.n}: {score(model, tr)-h0:+.2f}"
           for t, tr in trees.items()}
    print(f"{label:28s} sigma2 {model.sigma2:.3g}  " + "  ".join(f"{t} {v}" for t, v in out.items()), flush=True)
