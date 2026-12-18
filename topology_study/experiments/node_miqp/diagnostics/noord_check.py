"""NOORD's equivalence check (P0, 2026-12-18; E3 / C3b, registered in EXPERIMENTS.md before any NOORD row; the
corrected world's check V2): a NOORD day (diagnostics/noord_starts.py's starts replayed by day_replay with cap_day 0)
orders nothing and its data are the passive day's.

For each row of X5_NOORD (split K, default 1):
  rows     the start's budget has cap_day 0 and noord true; no hour has an order or a cost, every delivery log settled
           and committed 0 (where the world logs them), the day's cost, settled CNY, order hours, homes, kWh and
           delivered kWh 0; no baseline or random plan;
  rebuilt  the day's data rebuilt from the row (probed_baselines.probed_data: probe_cert.rebuild_day in the world the
           row ran in, every hourly order None) equal the passive hours simulated hour by hour, as every probing day
           is simulated, exactly (0 in every field), and the 6 + 0 case's sixth day (one batch simulation of all the
           case's hours, Simulator.history) within BATCH_TOL = 1e-11 pu (physics.power_flow stops when the largest
           voltage step over its rows falls below 1e-11; measured up to 2e-12 on the seed-81 cases,
           households.Microgrids' docstring and test_battery_world.test_v2);
  --live   (the smoke; it runs the day's hourly loop again, scoring every hour) probe_cert.probe_day from the row's
           start with the row's settings and overrides (day_replay.settings_of): no order in any hour and the same
           two comparisons for the data it returns. The hours whose leader equals the row's are printed (information:
           the leader does not enter the data of a day without orders).
The case is day_replay.case (looked up at call time, so a wrapper that registers other feeders can patch it). A row
whose case seed is above 92 is refused. It prints each row's largest differences and "NOORD CHECK PASSED", or
"NOORD CHECK FAILED" and exits 1. --expect N: the file holds N rows; --feeders A,B: only rows whose name holds one.

Run from topology_study (with the day's PTID_PENALTY and PTID_ETA_HOURS for --live):
    python -B experiments/node_miqp/diagnostics/noord_check.py X5_NOORD.jsonl [--live] [--expect N] [--feeders ...]
"""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import day_replay as dr                                  # noqa: E402
import probed_baselines as pb                            # noqa: E402
from noord_starts import MAX_SEED, seed_of               # noqa: E402
from ptid.runs import main_cases as mc, probe_cert as P  # noqa: E402
from ptid.runs.node_study import Simulator, join, read_rows   # noqa: E402

BATCH_TOL = 1e-11                                       # pu: hour-by-hour against one batch (the power flow's floor)


def most(a, b):
    """The largest absolute difference over b's fields (inf if a field's shape differs or is missing)."""
    out = 0.
    for k in b:
        x, y = np.asarray(a.get(k)), np.asarray(b[k])
        if x.shape != y.shape:
            return float("inf")
        out = max(out, float(np.abs(x-y).max(initial=0.)))
    return out


def passive(f, start):
    """(the passive day simulated hour by hour after `start` passive hours, as probe_day joins its hours; the same
    hours in one batch: the (x + 1) + 0 case's last day)."""
    sim = Simulator(f)
    data = sim.hours(0, start)
    for h in range(f.hours-start):
        data = join(data, sim.hours(start+h, 1))
    return data, sim.history()


def row_errors(row, k=1):
    """What in the row is not a NOORD day (a list of messages; empty when it is one)."""
    bad, S = [], row["splits"][str(k)]
    if row["budget"].get("cap_day") != 0 or row.get("noord") is not True:
        bad.append(f"budget {row['budget']} noord {row.get('noord')}: not a NOORD start")
    if "baseline" in S or "random" in S:
        bad.append("a baseline's or a random plan's day")
    if len(S.get("days", [])) != 1:
        bad.append(f"{len(S.get('days', []))} days")
    for d in S.get("days", []):
        for key in ("cost", "settled", "hours", "homes", "kwh", "kwh_delivered"):
            if d.get(key, 0) != 0:
                bad.append(f"day {key} {d.get(key)}")
        for e in d["hourly"]:
            dl = e.get("delivery") or {}
            if e.get("order") or e.get("cost", 0) != 0 or dl.get("settled", 0) != 0 or dl.get("committed", 0) != 0:
                bad.append(f"hour {e['hour']}: order {e.get('order')} cost {e.get('cost')} settled "
                           f"{dl.get('settled')}")
    return bad


def case_of(row, k=1):
    """The row's case with the split's hours and power factors (day_replay.case, looked up now)."""
    seed = seed_of(row["feeder"])
    if seed is not None and seed > MAX_SEED:
        raise SystemExit(f"{row['feeder']}: seed {seed} is above {MAX_SEED} (not a development case)")
    S = row["splits"][str(k)]
    return dr.case(row, S["hours"], mc.pf_of(S))


def settings_list(S):
    """The replay's settings (day_replay's NAME=VALUE and +SWITCH) from the split's recorded overrides."""
    over = dict(S.get("overrides") or {})
    added = over.pop("added", [])
    return [[name, repr(float(v))] for name, v in over.items()]+[["+"+s] for s in added]


def live(row, k=1):
    """probe_cert.probe_day from the row's start with its settings: (data, hourly log, targets)."""
    S = row["splits"][str(k)]
    dr.settings_of(row, settings_list(S))
    f = case_of(row, k)
    sim = Simulator(f)
    start = f.hours-24
    data, log, targets, _ = P.probe_day(f, sim, sim.hours(0, start), S["start"]["tree"], start,
                                         attached=[u["line"] for u in S["start"].get("undecided", [])])
    return data, log, targets


def check(row, k=1, with_live=False):
    """(ok, report) for one NOORD row."""
    S = row["splits"][str(k)]
    errors = row_errors(row, k)
    f = case_of(row, k)
    start = f.hours-24*len(S["days"])
    hourly, batch = passive(f, start)
    rebuilt = pb.probed_data(f, S)
    rep = dict(feeder=row["feeder"], errors=errors, rebuilt_hourly=most(rebuilt, hourly),
               rebuilt_batch=most(rebuilt, batch))
    ok = not errors and rep["rebuilt_hourly"] == 0. and rep["rebuilt_batch"] <= BATCH_TOL
    if with_live:
        data, log, _ = live(row, k)
        orders = sum(1 for e in log if e["order"] is not None or e["cost"] != 0)
        same = sum(e["lead"] == g["lead"] for e, g in zip(log, S["days"][0]["hourly"]))
        rep.update(live_orders=orders, live_hourly=most(data, hourly), live_batch=most(data, batch),
                   live_rebuilt=most(data, rebuilt), leaders_as_logged=f"{same}/{len(log)}")
        ok = ok and orders == 0 and rep["live_hourly"] == 0. and rep["live_batch"] <= BATCH_TOL
    return ok, rep


def main(argv):
    k, expect, only, with_live = 1, None, None, "--live" in argv
    argv = [a for a in argv if a != "--live"]
    for flag in ("--k", "--expect", "--feeders"):
        if flag in argv:
            i = argv.index(flag)
            value, argv = argv[i+1], argv[:i]+argv[i+2:]
            if flag == "--k":
                k = int(value)
            elif flag == "--expect":
                expect = int(value)
            else:
                only = value.split(",")
    rows = [r for r in read_rows(argv[0]) if only is None or any(x in r["feeder"] for x in only)]
    ok = bool(rows) and (expect is None or len(rows) == expect)
    if expect is not None and len(rows) != expect:
        print(f"{len(rows)} rows, {expect} expected")
    for r in rows:
        good, rep = check(r, k, with_live)
        ok = ok and good
        print(("ok  " if good else "BAD ")+" ".join(f"{a}={b}" for a, b in rep.items()), flush=True)
    print("NOORD CHECK PASSED" if ok else "NOORD CHECK FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
