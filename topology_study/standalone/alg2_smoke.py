"""Smoke run of Algorithm 2 from the standalone directory on the 12-meter check feeder: 2 passive days, Algorithm 1,
one probing day, Algorithm 1 at its end (probe_cert.split_rung). Prints a fingerprint (trees, cost, orders) to compare
the full copy of topo/ with a trimmed one. Run from standalone/: python -B alg2_smoke.py OUT.json"""
import json
import sys
import time

sys.path.insert(0, ".")
import alg2  # noqa: E402
from topo.runs import probe_cert  # noqa: E402
from topo.runs.node_study import Feeder  # noqa: E402

t0 = time.perf_counter()
f = Feeder(blocks=6, per=2, shared=(0, 2, 3), r_shared=.012, excitation=.32, hours=72, seed=3)
info = alg2.configure("S")
rung = probe_cert.split_rung(f, 1)
day = rung["days"][-1]
out = dict(start=sorted(map(list, rung["start"]["tree"])), end=sorted(map(list, day["tree"])), cost=round(day["cost"], 6),
           hours=day["hours"], orders=[e["order"] for e in day["hourly"]], kept=day["kept"],
           switches=rung["switches"], seconds=round(time.perf_counter()-t0))
json.dump(out, open(sys.argv[1], "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "orders"}))
print("order hours:", sum(1 for o in out["orders"] if o))
