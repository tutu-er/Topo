"""Paired check of a probing-day version (2026-12-01: does the simplified Algorithm 2 hold up?). For each ladder row of
ROWS, rerun its 7 + 1 day with the current probe_cert from the row's own 7-day start tree (the same data, the same
start: only the day differs), then the end of the day as the ladder does it, and write the row with splits["1"]["days"]
replaced (and "replay" set), so ladder_accuracy.py reads old and new files alike. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/day_replay.py ROWS OUT WORKERS
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
import sys
import time

from ptid.runs import main_cases as mc, probe_cert as P
from ptid.runs.node_study import Simulator, read_rows, write_row


def job(row):
    b = row["budget"]
    mc.probe_settings((b["homes"], b["cap_hour"], b["cap_day"], b["value"]), row.get("switches") or ())
    pool, layout, draw, _, seed = row["feeder"].replace("main_edp_", "").split("_")
    f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
    assert f.name == row["feeder"], (f.name, row["feeder"])
    t0 = time.perf_counter()
    sim = Simulator(f)
    start = f.hours-24
    _, _, day = P.probing_day(f, sim, sim.hours(0, start), row["splits"]["1"]["start"]["tree"], start, 1)
    split = dict(row["splits"]["1"], days=[day], seconds=time.perf_counter()-t0)
    return dict(row, splits={"1": split}, replay="simplified day (one-edit rivals, always the MIQP) from the logged "
                                                 "7-day start")


if __name__ == "__main__":
    rows_file, out, workers = sys.argv[1], sys.argv[2], int(sys.argv[3])
    done = {r["feeder"] for r in read_rows(out)}
    rows = [r for r in read_rows(rows_file) if r["feeder"] not in done and "1" in r["splits"]]
    print(f"{len(rows)} days to replay -> {out}", flush=True)
    with ProcessPoolExecutor(workers) as pool:
        for job_ in as_completed([pool.submit(job, r) for r in rows]):
            r = job_.result()
            write_row(Path(out), r)
            d = r["splits"]["1"]["days"][0]
            print(f"{r['feeder']}: found {d['found']} certified {d['certified']} wrong {d['wrong']} "
                  f"{d['cost']:.0f} CNY, asks {d['targets'].get('asks')}, {r['splits']['1']['seconds']/60:.0f} min",
                  flush=True)
