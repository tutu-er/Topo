"""E15 (2026-12-07): score five trees (truth, X240 6 + 0, the 5 + 0 start, the climbed leader, the day's tree) by H on the 5 + 0, 6 + 0 and rebuilt 5 + 1 data (the logged orders replayed in the row's world). Run from topology_study: python -B experiments/node_miqp/diagnostics/e15_probe_scores.py OUT.json"""
import json, sys
sys.path.insert(0, "experiments/node_miqp/diagnostics")
from day_replay import settings_of
from ptid.method import mast
from ptid.runs import households, main_cases as mc, node_probe2, probe_cert as P
from ptid.runs.node_study import Simulator, model_of, read_rows, score
D = "experiments/node_miqp/"
r6 = {r["feeder"]["name"]: r for p in ("e15_d6_81.jsonl", "e15_d6_81b.jsonl") for r in read_rows(D+p)}
px = [json.loads(l) for p in ("e15_x5_81.jsonl", "e15_x5_81b.jsonl") for l in open(D+p)]
def H(data, tree):
    m, load = model_of(data)
    if not load and any(max(C) >= m.n for C in tree):
        m, _ = model_of(data, load=True)
    return score(m, [tuple(C) for C in node_probe2.on_leaves([tuple(C) for C in tree], m)])
out = []
for p in px:
    settings_of(p)
    r = r6[p["feeder"]]; f = mc.case_of(r["feeder"]); S = p["splits"]["1"]; d = S["days"][-1]
    sim = Simulator(f); start = f.hours-24
    d5 = sim.hours(0, start)
    d51 = P.rebuild_day(f, sim, d5, start, d["hourly"], households.kind_of(S.get("switches")))
    d6 = sim.hours(0, f.hours)
    truth = [list(C) for C in f.truth()[0]]
    trees = dict(truth=truth, x6=r["arms"]["X240"]["tree"], start=S["start"]["tree"], end=d["tree"], climbed=d["targets"]["climbed"])
    kept = {k: f.n-mast.metrics([list(C) for C in t], truth, f.n)["mast_distance"] for k, t in trees.items()}
    h6 = {k: H(d6, t) for k, t in trees.items()}; h51 = {k: H(d51, t) for k, t in trees.items()}; h5 = {k: H(d5, t) for k, t in trees.items()}
    row = dict(case=f.label.split("_", 2)[2], n=f.n, kept=kept, h5=h5, h6=h6, h51=h51)
    out.append(row); print(json.dumps(row), flush=True)
json.dump(out, open(sys.argv[1], "w"))
