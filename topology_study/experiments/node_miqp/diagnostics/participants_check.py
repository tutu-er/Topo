"""P0 review (2026-12-17): did each probing day order from its participants? For every row of ROWS with probing days,
each hourly order (kW, as the rows log them) is checked against the case's participants in the world the row ran in
(households.world's rating; the day's end climb takes the same, node_probe.participants): the meter takes part and
the order is within its room (the M set: the microgrid's battery power), and no delivery cut an order at the room
(households.Rooms.deliver's room_cut). Until the fix the M set's days ordered from the flat share (40% of the meters
at 3 kW): run on such rows, the check fails. In the "battery" world (D20, 2026-12-18: households.Microgrids) each M
order must also be within its hour's offered range (the delivery log's offered_up / offered_down, to their 0.001 kW
rounding: "over range") and no quarter-hour may break a battery's power, its charge or the import rule (the log's
violations counters: "violations"). It prints a line per file and "PARTICIPANTS CHECK PASSED", or
"PARTICIPANTS CHECK FAILED" and exits 1 (phaseP0.sh's gate after P1). --expect N: the files hold N rows in all.
--no-orders (NOORD, P0 2026-12-18): the days must order nothing; it passes with no order in any hour (and at least one
day checked), where the default fails a file without orders.

Run from topology_study:
    python -B experiments/node_miqp/diagnostics/participants_check.py ROWS.jsonl [...] [--expect N] [--no-orders]
"""
import json
import sys
from collections import Counter

import numpy as np

sys.path.insert(0, "experiments/node_miqp/diagnostics")
from probed_baselines import case                     # noqa: E402
from ptid.runs import households as hh                # noqa: E402
from ptid.runs.node_study import BASE_KW              # noqa: E402

TOL = 1e-6                                            # kW
RANGE_TOL = 1e-3                                      # kW: the offered ranges are logged to 0.001 kW


def check(path):
    c = Counter()
    for line in open(path):
        r = json.loads(line)
        name = r["feeder"] if isinstance(r["feeder"], str) else r["feeder"]["name"]
        c["rows"] += 1
        f = None
        for S in (r.get("splits") or {}).values():
            kind = hh.kind_of(S.get("switches"))
            for d in S.get("days", []):
                if f is None:
                    f = case(name)
                rated = hh.flat_rating(f) if kind == "flat" or hh.flat_only(f) else hh.rating(f)   # = world().rating()
                room = rated[0]*BASE_KW
                x = "M" if getattr(f, "der", "") else "A"
                c["days"] += 1
                c[f"{x} days"] += 1
                c["world " + kind] += 1
                for e in d.get("hourly", []):
                    dl = e.get("delivery") or {}
                    c[f"{x} room_cut"] += "room_cut" in dl
                    ranged = kind == "battery" and x == "M"         # the hour's ranges (households.Microgrids)
                    if ranged:
                        c[f"{x} violations"] += sum(dl["violations"])
                    for i, u in (e.get("order") or {}).items():
                        i, kw = int(i), abs(float(u))
                        c["orders"] += 1
                        c[f"{x} orders"] += 1
                        c[f"{x} no room"] += int(room[i] <= 0.)
                        c[f"{x} over room"] += int(kw > room[i]+TOL)
                        if ranged:
                            offered = dl["offered_up" if float(u) > 0 else "offered_down"].get(str(i), 0.)
                            c[f"{x} over range"] += int(kw > offered+RANGE_TOL)
    return c


def main(argv):
    expect, no_orders = None, "--no-orders" in argv     # NOORD (P0): days that must order nothing
    argv = [a for a in argv if a != "--no-orders"]
    if "--expect" in argv:
        i = argv.index("--expect")
        expect, argv = int(argv[i+1]), argv[:i]+argv[i+2:]
    total, ok = Counter(), True
    for path in argv:
        c = check(path)
        total.update(c)
        print(path, dict(c))
    bad = sum(v for k, v in total.items() if k.endswith(("no room", "over room", "room_cut", "over range",
                                                          "violations")))
    if no_orders:                                     # NOORD: every day checked, no order in any hour
        print("(NOORD: no order expected)")
        if bad or total["orders"] or not total["days"] or (expect is not None and total["rows"] != expect):
            ok = False
    elif bad or not total["orders"] or (expect is not None and total["rows"] != expect):
        ok = False
    print("TOTAL", dict(total))
    print("PARTICIPANTS CHECK PASSED" if ok else "PARTICIPANTS CHECK FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
