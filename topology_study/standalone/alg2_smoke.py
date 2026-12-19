"""Smoke run of PROP's probing day on a 12-meter check feeder: 2 passive days, Algorithm 1 (the start), one probing
day, DUAL at its end (alg2.ladder). Prints a fingerprint (the start tree, every hour's order, the cost, the day's
leader, DUAL's two starts, its choice and H, the end tree, its certificates, the recorded switches) that the study's
own pipeline shares (check_equivalence.py, check 7: the study's start, its day as day_replay runs it, and
leader_fixed.job_dual). With --load, the feeder has an unmetered load at lateral 1's bus (10% of the metered power):
the day then asks about the load's place too (questions named "load ...") and reports where the load ends up.
Run from standalone/:  python -B alg2_smoke.py OUT.json [--load]"""
import json
import sys
import time

FEEDER = dict(blocks=6, per=2, shared=(0, 2, 3), r_shared=.012, excitation=.32, hours=72, seed=3)
LOAD = (1, .10)                          # the unmetered load: at lateral 1's bus, 10% of the metered power
NOT_COMPARED = ("refit",)                # run_switches' record of Algorithm 1's settings in the day: the study's day
                                         # runs with VAL0's there, which no hour reads (alg2.py's docstring)


def summary(f, start_tree, day, dual, switches):
    """What two runs of the day must share: the start, the hours, DUAL (dict(path, H, H_N, H_L, N0, L0)) and the end."""
    srt = lambda T: sorted(sorted(int(i) for i in C) for C in T)
    out = dict(start=srt(start_tree), orders=[e["order"] for e in day["hourly"]], cost=round(day["cost"], 6),
               hours=day["hours"], lead=srt(day["targets"]["lead_tree"]), attached=day["targets"].get("attached"),
               N0=srt(dual["N0"]), L0=srt(dual["L0"]), path=dual["path"],
               H={k: round(float(dual[k]), 3) for k in ("H", "H_N", "H_L")}, end=srt(dual["tree"]),
               found=list(day["found"]), certified=list(day["certified"]), wrong=day["wrong"],
               switches={k: v for k, v in switches.items() if k not in NOT_COMPARED})
    if hasattr(f, "source_lines"):        # where the load is, and the day's questions about it
        asked = sorted({k for e in day["hourly"] for k in e["open"] if k.startswith("load")})
        out.update(load_end=day.get("load"), load_questions=asked, true_path=[list(C) for C in f.source_lines()])
    return json.loads(json.dumps(out, default=str))   # as a file holds it (tuples as lists)


def fingerprint(f):
    """PROP's rung 2 + 1 on feeder f with the standalone (alg2.ladder)."""
    import alg2
    rung = alg2.ladder(f, 1)
    day = rung["days"][-1]
    return summary(f, rung["start"]["tree"], day, dict(day["dual"], tree=day["tree"]), rung["switches"])


if __name__ == "__main__":
    sys.path.insert(0, ".")
    from topo.runs.node_study import Feeder, LoadFeeder
    t0 = time.perf_counter()
    f = LoadFeeder(**FEEDER, hidden=LOAD) if "--load" in sys.argv else Feeder(**FEEDER)
    out = dict(fingerprint(f), seconds=round(time.perf_counter()-t0))
    json.dump(out, open(sys.argv[1], "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "orders"}))
    print("order hours:", sum(1 for o in out["orders"] if o))
