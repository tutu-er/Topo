"""Smoke run of Algorithm 2 on a 12-meter check feeder: 2 passive days, Algorithm 1, one probing day, Algorithm 1 at
its end (probe_cert.split_rung). Prints a fingerprint (trees, cost, orders, kept, the recorded switches) that the
study's own day shares (check_equivalence.py, check 7). With --load, the feeder has an unmetered load at lateral 1's bus
(10% of the metered power): the day then asks about the load's place too (questions named "load ...") and reports
where the load ends up.
Run from standalone/:  python -B alg2_smoke.py OUT.json [--load]"""
import json
import sys
import time

FEEDER = dict(blocks=6, per=2, shared=(0, 2, 3), r_shared=.012, excitation=.32, hours=72, seed=3)
LOAD = (1, .10)                          # the unmetered load: at lateral 1's bus, 10% of the metered power


def fingerprint(probe_cert, f):
    """The rung on feeder f with the day as probe_cert (topo's or the study's) is set: what two runs must share."""
    rung = probe_cert.split_rung(f, 1)
    day = rung["days"][-1]
    out = dict(start=sorted(map(list, rung["start"]["tree"])), end=sorted(map(list, day["tree"])),
               cost=round(day["cost"], 6), hours=day["hours"], orders=[e["order"] for e in day["hourly"]],
               kept=day["kept"], switches=rung["switches"],
               undecided=rung["start"].get("undecided"), attached=day["targets"].get("attached"),
               undecided_end=day.get("undecided"))   # Algorithm 1's undecided lines and the day's attached ones
    if hasattr(f, "source_lines"):        # where the load is, and the day's questions about it
        asked = sorted({k for e in day["hourly"] for k in e["open"] if k.startswith("load")})
        out.update(load_start=rung["start"].get("load"), load_end=day.get("load"), load_questions=asked,
                   true_path=[list(C) for C in f.source_lines()])
    return json.loads(json.dumps(out))   # as the file holds it (tuples as lists)


if __name__ == "__main__":
    sys.path.insert(0, ".")
    import alg2
    from topo.runs import probe_cert
    from topo.runs.node_study import Feeder, LoadFeeder
    t0 = time.perf_counter()
    alg2.configure()
    f = LoadFeeder(**FEEDER, hidden=LOAD) if "--load" in sys.argv else Feeder(**FEEDER)
    out = dict(fingerprint(probe_cert, f), seconds=round(time.perf_counter()-t0))
    json.dump(out, open(sys.argv[1], "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "orders"}))
    print("order hours:", sum(1 for o in out["orders"] if o))
