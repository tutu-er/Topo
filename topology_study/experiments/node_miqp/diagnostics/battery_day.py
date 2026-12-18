"""P0 (D20, the user's checks V1 and V7 on real Algorithm 2 days; the review of 4538c48, F2): closed-loop 5 + 1
probing days in the corrected battery world, and the checks on them.

  day   START_ROWS CASE OUT_ROWS OUT_NPZ   one day, run in this process exactly as
        `day_replay.py START_ROWS OUT 1 1 CASE START_CLIMB=0,SWITCH_CLIMB=0 --arm VAL0` runs it (day_replay.job),
        with the live day's data (probing_day's first return value) saved for the rebuild check. Run with
        PTID_PENALTY=p2 PTID_ETA_HOURS=120. CASE is a unique part of the feeder name (e.g. M2p_1_n74_s81).
  check ROWS NPZ_DIR OUT_JSON START_ARM   for every row of ROWS (NPZ_DIR/<feeder>.npz from `day`):
        - the switch check: p2 with eta 120, the intraday Climb off, VAL0's day from START_ARM's start, the world
          kind "battery" with this code's battery_world() (the A set's rows run Households inside it);
        - participants_check on ROWS;
        - the rebuild: probed_baselines.probed_data (as leader_fixed, wrong_cert_check and cert_margin rebuild a
          day) equal to the live data to 1e-12;
        - M rows: every ordered microgrid within its hour's offered range (1e-3 kW), the violation counters 0;
          the day's economics (committed, settled, kWh accepted / delivered / short / over / reverse, fuse cut,
          kWh off the passive world) and meter 50 on M2p_1 (V1);
        - accuracy of the start and the day's tree (MAST first).
        Exit 1 when any check fails; every check's result is in OUT_JSON.
Seeds above 92 are refused before any case is built."""
import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import day_replay as dr                                     # noqa: E402
from ptid.method import model as model_module               # noqa: E402
from ptid.runs import households as hh, main_cases as mc, node_probe2, probe_cert as P   # noqa: E402
from ptid.runs.node_study import read_rows, write_row       # noqa: E402

K, ARM, SETTINGS = 1, "VAL0", [["START_CLIMB", "0"], ["SWITCH_CLIMB", "0"]]


def seed_ok(name):
    s = int(name.rsplit("_s", 1)[1])
    assert s <= 92, f"{name}: seed {s} is a confirmation seed or above; refused"


def day(src, case, out, npz):
    assert model_module.PENALTY == "p2" and model_module.ETA_HOURS == 120, (model_module.PENALTY,
                                                                             model_module.ETA_HOURS)
    rows = [r for r in read_rows(src) if case in r["feeder"]]
    assert len(rows) == 1, f"{case}: {len(rows)} rows in {src}"
    row = rows[0]
    seed_ok(row["feeder"])
    hours = dr.hours_of(row, K, 6)
    assert hours == 144, hours
    node_probe2.ST = mc.arm_settings(mc.limits(mc.PROBE_LIMITS))[ARM]       # as day_replay.main's --arm
    print("world changes:", dr.world_changes([row], K, SETTINGS), flush=True)
    live, real = {}, P.probing_day

    def capture(*a, **kw):
        res = real(*a, **kw)
        live["data"] = res[0]
        return res

    P.probing_day = capture
    t0 = time.time()
    print("start", row["feeder"], time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), flush=True)
    try:
        r = dr.job(row, K, hours, SETTINGS, ARM, None)
    finally:
        P.probing_day = real
    assert hh.WORLD == "battery" and r["splits"][str(K)]["switches"]["world"]["kind"] == "battery"
    write_row(Path(out), r)
    np.savez(npz, **{k: np.asarray(v) for k, v in live["data"].items() if isinstance(v, np.ndarray)})
    dr.report(r, K, False)
    print("done", row["feeder"], time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
          f"{(time.time()-t0)/60:.1f} min", flush=True)


def check(rows_file, npz_dir, out, start_arm):
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import leader_fixed as lf                               # noqa: E402
    import participants_check as pc                         # noqa: E402
    from probed_baselines import case, probed_data          # noqa: E402
    res, failed = {}, []
    rows = read_rows(rows_file)
    try:
        c = pc.check(rows_file)
        bad = sum(v for k, v in c.items() if k.endswith(("no room", "over room", "room_cut", "over range",
                                                         "violations")))
        res["participants"] = dict(c, ok=bool(c["orders"]) and bad == 0)
        if not res["participants"]["ok"]:
            failed.append("participants")
    except Exception as e:                                  # noqa: BLE001  (reported, never hidden)
        res["participants"], _ = dict(error=repr(e)), failed.append("participants (error)")
    for r in rows:
        name = r["feeder"]
        seed_ok(name)
        S = r["splits"][str(K)]
        d = S["days"][0]
        x = res[name] = {}
        try:                                                # 1. the switch check
            o = S.get("overrides") or {}
            p = S.get("penalty") or {}
            w = S["switches"]["world"]
            assert float(o.get("START_CLIMB", 1)) == 0 and float(o.get("SWITCH_CLIMB", 1)) == 0, o
            assert p.get("kind") == "p2" and p.get("eta_hours") == 120, p
            assert r["refit_arm"] == ARM and r.get("start_arm") == start_arm, (r.get("refit_arm"), r.get("start_arm"))
            assert w["kind"] == "battery" and w["battery_world"] == hh.battery_world(), w
            x["switch_check"] = "passed"
        except AssertionError as e:
            x["switch_check"] = f"FAILED {e!r}"
            failed.append(f"{name}: switch check")
        try:                                                # 2. the rebuild against the live day
            f = case(name, S["hours"]//24, mc.pf_of(S))
            reb = probed_data(f, S)
            live = np.load(Path(npz_dir)/f"{name}.npz")
            diff = {k: float(np.abs(np.asarray(reb[k])-live[k]).max()) for k in live.files}
            x["rebuild_max_abs_diff"] = diff
            x["rebuild_bitwise"] = {k: bool(np.array_equal(np.asarray(reb[k]), live[k])) for k in live.files}
            if not diff or max(diff.values()) > 1e-12:
                failed.append(f"{name}: rebuild")
        except Exception as e:                              # noqa: BLE001
            x["rebuild"] = f"ERROR {e!r}"
            failed.append(f"{name}: rebuild (error)")
            f = None
        hourly = d["hourly"]
        orders = [e for e in hourly if e.get("order")]
        x["day"] = dict(cost=round(d["cost"], 1), settled=round(d.get("settled", float("nan")), 1), hours=d["hours"],
                        orders=d["homes"], kwh=round(d["kwh"], 3), kwh_delivered=round(d.get("kwh_delivered", 0.), 3),
                        fuse_cut=round(d.get("fuse_cut", 0.), 4), asks=d["targets"].get("asks"),
                        leaders=[e.get("lead") for e in hourly],
                        order_status=dict(Counter(str((e.get("solver") or {}).get("status")) for e in orders)),
                        minutes=round(S["seconds"]/60, 1))
        battery = all("offered_up" in (e.get("delivery") or {}) for e in hourly)
        x["battery_log"] = battery
        if battery:                                         # 3. M rows: ranges, limits, the economics
            dl = [e["delivery"] for e in hourly]
            sumk = lambda key: round(sum(z[key] for z in dl), 4)
            x["day"].update(kwh_short=sumk("kwh_short"), kwh_over=sumk("kwh_over"), kwh_reverse=sumk("kwh_reverse"),
                            violations=[sum(z["violations"][i] for z in dl) for i in range(3)],
                            kwh_off_passive=[round(sum(z["kwh_off_passive"][i] for z in dl), 3) for i in range(2)],
                            committed=sumk("committed"), settled_log=sumk("settled"))
            over = []
            for e in orders:
                z = e["delivery"]
                for i, kw in e["order"].items():
                    rng = z["offered_up" if kw > 0 else "offered_down"].get(str(i), z["offered_up" if kw > 0 else
                                                                                       "offered_down"].get(i, 0.))
                    if abs(kw) > rng+1e-3:
                        over.append((e["hour"], i, kw, rng))
            x["orders_over_range"] = over
            if over or any(x["day"]["violations"][:2]):
                failed.append(f"{name}: orders over range or limits")
            if "M2p_1_n74_s81" in name:                    # V1: meter 50
                m50 = [dict(hour=e["hour"], order_kw=(e.get("order") or {}).get("50"),
                            up=e["delivery"]["offered_up"].get("50"), down=e["delivery"]["offered_down"].get("50"),
                            soc=e["delivery"]["soc"].get("50")) for e in hourly]
                ordered = [z for z in m50 if z["order_kw"]]
                x["meter50"] = dict(hours_ordered=len(ordered),
                                    within=sum(abs(z["order_kw"]) <= (z["up"] if z["order_kw"] > 0 else z["down"])+1e-3
                                               for z in ordered),
                                    up_range=[min(z["up"] for z in m50), max(z["up"] for z in m50)],
                                    down_range=[min(z["down"] for z in m50), max(z["down"] for z in m50)], hours=m50)
        if f is not None:                                   # 4. accuracy, MAST first
            acc = lambda tree: lf.meas(name, lf.meters([tuple(C) for C in tree], f.n))
            x["accuracy"] = dict(start=acc(S["start"]["tree"]),
                                 day=dict(acc(d["tree"]), certified=int(sum(d["certified"])),
                                          found=int(sum(d["found"])), wrong=d["wrong"]))
    res["failed"] = failed
    json.dump(res, open(out, "w"), indent=1, default=str)
    for k, v in res.items():
        if isinstance(v, dict):
            v = {a: b for a, b in v.items() if a not in ("meter50", "rebuild_bitwise")}
        print(k, v, flush=True)
    print("BATTERY DAY CHECKS", "PASSED" if not failed else f"FAILED: {failed}", flush=True)
    return 1 if failed else 0


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "day" and len(a) == 5:
        day(*a[1:])
    elif a and a[0] == "check" and len(a) == 5:
        sys.exit(check(*a[1:]))
    else:
        raise SystemExit(__doc__)
