"""Paired check of a probing-day version (2026-12-01: does the simplified Algorithm 2 hold up? does a new question
type help?). For each ladder row of ROWS, rerun the first probing day of split K (1: 7 + 1; 2 in an extra_split row:
6 + 1) with the current probe_cert from the row's own start tree (the same data, the same start: only the day
differs), then the end of the day as the ladder does it, and write the row with splits[K]["days"] replaced (and
"replay" set), so ladder_accuracy.py reads old and new files alike. Longest first. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/day_replay.py ROWS OUT WORKERS [K [FEEDER,...|all [NAME=VALUE,...]]]
(NAME=VALUE: probe_cert switches for the replay, e.g. STAKES=1; probe.NAME=VALUE for ptid.method.probe, e.g.
probe.RB_MAX=0.1)
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import sys
import time

from ptid.method import probe
from ptid.method.sets import laminar
from ptid.runs import main_cases as mc, probe_cert as P
from ptid.runs.node_study import Simulator, read_rows, write_row


def job(row, k, settings=()):
    for name, value in settings:                # probe_cert switches for this replay, e.g. STAKES=1
        mod, name = (probe, name[6:]) if name.startswith("probe.") else (P, name)     # or probe.RB_MAX=0.1
        setattr(mod, name, type(getattr(mod, name))(float(value)))
    b = row["budget"]
    mc.probe_settings((b["homes"], b["cap_hour"], b["cap_day"], b["value"]), row.get("switches") or (),
                      row.get("refit_arm", "D"))     # Algorithm 1 inside the day as the row ran it (E4: X240; until
                                                     # 2026-12-04 the replays always ran arm D, as the stage-0 rows did)
    pool, layout, draw, _, seed = row["feeder"].replace("main_edp_", "").split("_")
    f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
    assert f.name == row["feeder"], (f.name, row["feeder"])
    t0 = time.perf_counter()
    sim = Simulator(f)
    start = f.hours-24*k
    S = row["splits"][str(k)]["start"]       # its undecided lines (rows since 2026-12-06) are attached (P.ATTACH)
    _, _, day = P.probing_day(f, sim, sim.hours(0, start), S["tree"], start, 1,
                              attached=[u["line"] for u in S.get("undecided", [])])
    split = dict(row["splits"][str(k)], days=[day], seconds=time.perf_counter()-t0, switches=P.run_switches(),
                 start_switches=row["splits"][str(k)].get("switches"))  # the replay's own switches (until 2026-12-04
                                                                         # the row kept the start's: procedure_check)
    return dict(row, splits={str(k): split}, replay=f"probing day of split {k} with probe_cert as of this run (one-edit "
                                                    f"rivals, new lines {P.NEW_LINES}, steady {P.STEADY}, stakes "
                                                    f"{P.STAKES}) from the logged start")


if __name__ == "__main__":
    rows_file, out, workers = sys.argv[1], sys.argv[2], int(sys.argv[3])
    k = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    only = sys.argv[5].split(",") if len(sys.argv) > 5 and sys.argv[5] != "all" else None
    settings = [x.split("=") for x in sys.argv[6].split(",")] if len(sys.argv) > 6 else []
    done = {r["feeder"] for r in read_rows(out)}
    rows = [r for r in read_rows(rows_file) if r["feeder"] not in done and str(k) in r["splits"]
            and (only is None or any(x in r["feeder"] for x in only))]
    crossing = [r["feeder"] for r in rows if not laminar(r["splits"][str(k)]["start"]["tree"])]
    if crossing:                                # a start tree made before 79ba0b8 can cross: no network, so its day and
        print("abandoned (crossing start tree):", ", ".join(crossing), flush=True)     # questions are not replayed
        rows = [r for r in rows if r["feeder"] not in crossing]
    rows.sort(key=lambda r: -int(r["feeder"].split("_n")[1].split("_")[0]))
    print(f"{len(rows)} days to replay (split {k}) -> {out}", flush=True)
    with ProcessPoolExecutor(workers) as pool:
        for job_ in as_completed([pool.submit(job, r, k, settings) for r in rows]):
            r = job_.result()
            write_row(Path(out), r)
            S = r["splits"][str(k)]
            d = S["days"][0]
            print(f"{r['feeder']}: found {d['found']} certified {d['certified']} wrong {d['wrong']} "
                  f"{d['cost']:.0f} CNY, asks {d['targets'].get('asks')}, {S['seconds']/60:.0f} min", flush=True)
