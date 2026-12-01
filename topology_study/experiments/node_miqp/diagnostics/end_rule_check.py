"""Offline check of an end-of-day rule (2026-12-01, A2s2_0 at 7 + 1: right paths 68 -> 20 because the end of the day's
single-meter polish moved meter 47 across the inner cabinet for a gain of 0.07, far below m). For each logged 7 + 1
day: rebuild the day's data from the logged orders, score the day's start tree (7 passive days) and its end tree on
all 8 days, and report gap = H(start) - H(end) with both trees' right paths. The rule "a probing day changes the tree
only on decided evidence" keeps the start tree when gap < m. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/end_rule_check.py ROWS [ROWS ...]
"""
import json
import sys

import numpy as np

from ptid.runs import probe_cert as P
from ptid.runs.node_study import BASE_KW, M, Simulator, join, model_of, score

sys.path.insert(0, "experiments/node_miqp/diagnostics")
from ladder_accuracy import feeder_of, score as acc  # noqa: E402

total = {"end": 0, "rule": 0, "n": 0}
for path in sys.argv[1:]:
    for line in open(path):
        r = json.loads(line)
        f = feeder_of(r["feeder"])
        S = r["splits"]["1"]
        d = S["days"][-1]
        sim = Simulator(f)
        start = f.hours-24
        data = sim.hours(0, start)
        for e in d["hourly"]:
            u = None
            if e.get("order"):
                u = np.zeros(f.n)
                for i, kw in e["order"].items():
                    u[int(i)] = kw/BASE_KW
            data = join(data, sim.hours(start+e["hour"], 1, u, None if u is None else P.ORDER_TAN*u))
        model, _ = model_of(data)
        t0, t1 = S["start"]["tree"], d["tree"]
        gap = score(model, t0)-score(model, t1)
        a0, a1 = acc(f, S["start"]), acc(f, d)
        rule = a1 if gap >= M else a0
        total["end"] += a1["right"]
        total["rule"] += rule["right"]
        total["n"] += f.n
        print(f"{r['feeder'][13:]:16s} gap H(start)-H(end) {gap:7.2f}  right: start {a0['right']:3d}  end {a1['right']:3d}  "
              f"rule {rule['right']:3d} of {f.n}", flush=True)
print(f"right paths: end {total['end']} ({100*total['end']/total['n']:.1f}%), with the rule {total['rule']} "
      f"({100*total['rule']/total['n']:.1f}%) of {total['n']}")
