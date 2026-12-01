"""Paired check of a day's end rule (2026-12-01: END_CLIMB, the leader climbs on all data before Algorithm 1's rerun
is weighed against it). For each replay row of ROWS (day_replay.py or ladder rows), rebuild the probing day's data
from the logged hourly orders (kW rounded to 0.01, joined as probe_cert.probe_day joins them), then redo only the
end of the day (probe_cert.day_end) from the day's logged leader, and write the row with the day's tree, outcome,
moves and "kept" replaced ("end_replay" set), so ladder_accuracy.py reads it as before. The day's orders, cost and
hourly log stay those of the logged day. Longest first. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/end_replay.py ROWS OUT WORKERS [K [FEEDER,...|all [NAME=VALUE,...]]]
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import sys
import time

import numpy as np

from ptid.runs import main_cases as mc, probe_cert as P
from ptid.runs.node_probe2 import outcome
from ptid.runs.node_study import BASE_KW, Simulator, join, read_rows, write_row


def day_data(f, sim, d, start):
    data = sim.hours(0, start)
    for h, e in enumerate(d["hourly"]):
        u = None
        if e.get("order"):
            u = np.zeros(f.n)
            for i, a in e["order"].items():
                u[int(i)] = a/BASE_KW
        data = join(data, sim.hours(start+h, 1, u, None if u is None else P.ORDER_TAN*u))
    return data


def job(row, k, settings=()):
    for name, value in settings:
        setattr(P, name, type(getattr(P, name))(float(value)))
    b = row["budget"]
    mc.probe_settings((b["homes"], b["cap_hour"], b["cap_day"], b["value"]), row.get("switches") or ())
    pool, layout, draw, _, seed = row["feeder"].replace("main_edp_", "").split("_")
    f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
    t0 = time.perf_counter()
    S = row["splits"][str(k)]
    d = S["days"][0]
    data = day_data(f, Simulator(f), d, f.hours-24*k)
    tree, model, moves, kept, climbed = P.day_end(f, data, d["targets"]["lead_tree"])
    day = dict(d, **outcome(model, tree, f, P.SECONDS), moves=moves, kept=kept,
               targets=dict(d["targets"], climbed=climbed))
    return dict(row, splits={str(k): dict(S, days=[day])}, end_seconds=time.perf_counter()-t0,
                end_replay=f"end of day {k}.1 redone (END_CLIMB {P.END_CLIMB}) from the logged leader and orders")


if __name__ == "__main__":
    rows_file, out, workers = sys.argv[1], sys.argv[2], int(sys.argv[3])
    k = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    only = sys.argv[5].split(",") if len(sys.argv) > 5 and sys.argv[5] != "all" else None
    settings = [x.split("=") for x in sys.argv[6].split(",")] if len(sys.argv) > 6 else []
    done = {r["feeder"] for r in read_rows(out)}
    rows = {r["feeder"]: r for r in read_rows(rows_file) if r["feeder"] not in done and str(k) in r["splits"]
            and (only is None or any(x in r["feeder"] for x in only))}        # a feeder once (the last row)
    rows = sorted(rows.values(), key=lambda r: -int(r["feeder"].split("_n")[1].split("_")[0]))
    print(f"{len(rows)} day ends to redo (split {k}) -> {out}", flush=True)
    with ProcessPoolExecutor(workers) as pool:
        for job_ in as_completed([pool.submit(job, r, k, settings) for r in rows]):
            r = job_.result()
            write_row(Path(out), r)
            d = r["splits"][str(k)]["days"][0]
            print(f"{r['feeder']}: found {d['found']} certified {d['certified']} kept {d['kept']}, "
                  f"{r['end_seconds']/60:.0f} min", flush=True)
