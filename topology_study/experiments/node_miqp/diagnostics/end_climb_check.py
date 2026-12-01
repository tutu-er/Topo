"""Would one more climb at the end of the day have found the truth? (2026-12-01: in the combined 7 + 1 replay of
M2p_1 the day's orders refuted the leader, 70/74 right, by 62 against the truth, but no question held the missing
4-meter line, and the end of the day's Algorithm 1 rerun fell into a 21/74 tree.) Rebuilds the day's data from the
logged orders (as day_data_check.py), then runs probe_cert.ask's climb (polish by m, one-edit rivals, additions, new
lines; a rival replaces the tree when it beats it by m) from the day's leader on all the data, and prints the
climbed tree's meters on the right path and H - H(true), next to the day's final tree. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/end_climb_check.py ROWS FEEDER [K [NAME=VALUE,...]]
"""
import json
import sys
import time

import numpy as np

from ptid.method.sets import canonical
from ptid.runs import main_cases as mc, node_probe, probe_cert as P
from ptid.runs.node_study import BASE_KW, Simulator, join, model_of, score, truth


def path(tree, i):
    return frozenset(tuple(sorted(C)) for C in tree if i in C)


rows, name = sys.argv[1], sys.argv[2]
k = sys.argv[3] if len(sys.argv) > 3 else "1"
for x in (sys.argv[4].split(",") if len(sys.argv) > 4 else []):
    n_, v = x.split("=")
    setattr(P, n_, type(getattr(P, n_))(float(v)))
r = next(json.loads(x) for x in open(rows) if name in json.loads(x)["feeder"])
b = r["budget"]
mc.probe_settings((b["homes"], b["cap_hour"], b["cap_day"], b["value"]), r.get("switches") or ())
pool, layout, draw, _, seed = r["feeder"].replace("main_edp_", "").split("_")
f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
T = canonical(truth(f)[0])
S = r["splits"][k]
d = S["days"][0]
sim = Simulator(f)
start = f.hours-24*int(k)
data = sim.hours(0, start)
for h, e in enumerate(d["hourly"]):
    u = None
    if e.get("order"):
        u = np.zeros(f.n)
        for i, a in e["order"].items():
            u[int(i)] = a/BASE_KW
    data = join(data, sim.hours(start+h, 1, u, None if u is None else P.ORDER_TAN*u))
model, _ = model_of(data)
h0 = score(model, T)
right = lambda tree: sum(path(canonical(tree), i) == path(T, i) for i in range(f.n))
t0 = time.perf_counter()
up, _ = node_probe.participants(f)
trees, _, _ = P.ask(model, d["targets"]["lead_tree"], data, start+24, 1, up=up)
climbed = trees["T"]
print(json.dumps(dict(feeder=r["feeder"], steady=P.STEADY, new_lines=P.NEW_LINES,
                      leader=f"{right(d['targets']['lead_tree'])}/{f.n} {score(model, canonical(d['targets']['lead_tree']))-h0:+.2f}",
                      climbed=f"{right(climbed)}/{f.n} {score(model, climbed)-h0:+.2f}",
                      final=f"{right(d['tree'])}/{f.n} {score(model, canonical(d['tree']))-h0:+.2f}",
                      minutes=round((time.perf_counter()-t0)/60, 1))), flush=True)
