"""Reruns a logged probing day with the current probe_cert (the answered rule, step 0; the feedback, step 3b).
Reruns one logged 7 + 1 probing day (main_cab_probe_cert_*.jsonl) from its start tree with the current probe_cert, and
prints the day's cost and orders and the end-of-day certificate of the leader, next to the logged day's.
Run from topology_study (one process per day):
    python -B experiments/node_miqp/diagnostics/answered_rule_check.py ROWS FEEDER >> OUT.jsonl
"""
import json
import sys
import time

from ptid.runs import households, main_cases as mc, probe_cert as P
from ptid.runs.node_probe2 import outcome
from ptid.runs.node_study import Simulator, model_of


def check(rows_file, feeder, split="1"):
    row = next(json.loads(line) for line in open(rows_file) if feeder in line.split('"rule"')[0])
    mc.probe_settings((12, 2000, 30000, 20000), row.get("switches") or ())
    pool, layout, draw, _, seed = row["feeder"].replace("main_edp_", "").split("_")
    f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
    sim = Simulator(f)
    start = f.hours-24*int(split)
    S = row["splits"][split]
    t0 = time.perf_counter()
    data, log, targets, lead = P.probe_day(f, sim, sim.hours(0, start), S["start"]["tree"], start)
    model, _ = model_of(data)
    out = outcome(model, lead, f, P.SECONDS)
    orders = [e for e in log if e["order"] is not None]
    old = S["days"][0]
    print(json.dumps(dict(feeder=row["feeder"], switches=row.get("switches"), split=int(split),
                          world=dict(logged=households.kind_of(S.get("switches")), rerun=households.WORLD),
                          new=dict(certified=out["certified"], found=out["found"], wrong=out["wrong"],
                                   meter_gap=[g if g is None else round(g, 2) for g in out["meter_gap"]], cost=round(sum(e["cost"] for e in log)),
                                   hours=len(orders), questions=targets["questions"], end=targets["end"],
                                   open_by_hour=[len(e["open"]) for e in log], asks=targets.get("asks", targets.get("refreshes")),
                                   refresh_hours=[(e["hour"], e.get("refresh_kept")) for e in log if e.get("refresh")],
                                   kappa_by_hour=[min(e.get("kappa", {}).values(), default=None) for e in log]),
                          logged=dict(certified=old["certified"], found=old["found"], wrong=old["wrong"],
                                      meter_gap=[g if g is None else round(g, 2) for g in old["meter_gap"]], cost=round(old["cost"]),
                                      hours=old["hours"], questions=old["targets"]["questions"], end=old["targets"]["end"]),
                          seconds=round(time.perf_counter()-t0))), flush=True)


if __name__ == "__main__":
    check(*sys.argv[1:4])
