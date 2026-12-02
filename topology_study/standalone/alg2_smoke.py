"""Smoke run of Algorithm 2 on a 12-meter check feeder: 2 passive days, Algorithm 1, one probing day, Algorithm 1 at
its end (probe_cert.split_rung). Prints a fingerprint (trees, cost, orders) that the full and the trimmed copy of topo/
must share. With --load, the feeder has an unmetered load at lateral 1's bus (10% of the metered power): the day
then asks about the load's place too (questions named "load ...") and reports where the load ends up.
Run from standalone/:  python -B alg2_smoke.py OUT.json [--load]"""
import json
import sys
import time

sys.path.insert(0, ".")
import alg2  # noqa: E402
from topo.runs import probe_cert  # noqa: E402
from topo.runs.node_study import Feeder, LoadFeeder  # noqa: E402

t0 = time.perf_counter()
kw = dict(blocks=6, per=2, shared=(0, 2, 3), r_shared=.012, excitation=.32, hours=72, seed=3)
f = LoadFeeder(**kw, hidden=(1, .10)) if "--load" in sys.argv else Feeder(**kw)
info = alg2.configure("S")
rung = probe_cert.split_rung(f, 1)
day = rung["days"][-1]
out = dict(start=sorted(map(list, rung["start"]["tree"])), end=sorted(map(list, day["tree"])), cost=round(day["cost"], 6),
           hours=day["hours"], orders=[e["order"] for e in day["hourly"]], kept=day["kept"],
           switches=rung["switches"], seconds=round(time.perf_counter()-t0))
if "--load" in sys.argv:                  # where the load is, and the day's questions about it
    asked = sorted({k for e in day["hourly"] for k in e["open"] if k.startswith("load")})
    out.update(load_start=rung["start"].get("load"), load_end=day.get("load"), load_questions=asked,
               true_path=[list(C) for C in f.source_lines()])
json.dump(out, open(sys.argv[1], "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "orders"}))
print("order hours:", sum(1 for o in out["orders"] if o))
