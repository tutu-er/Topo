"""Do a probing day's orders at microgrids fit inside their batteries? (2026-12-05; the user: "consider the variance of
prices and amount of sources in the whole day".) An M case's microgrid offers its battery's power (main_cases
Case.mg_room) at every hour, both ways, whatever its state of charge (node_probe.participants). For each microgrid
ordered on the probing day: the running sum of its ordered kWh (order kW x 1 h, + charges), and its swing (largest
minus smallest). A swing above the battery's kWh (by more than 1%, the rows' rounding) cannot be delivered from any start, even before the battery's own
schedule (self-consumption or time of use) is counted; above half the kWh it cannot from the half-full start the
cases assume. Offline, from the rows. Run from topology_study (PYTHONPATH set):
    python -B experiments/node_miqp/diagnostics/battery_energy_check.py ROWS [ROWS ...]   (e.g. phaseB/e4_x5_s81.jsonl)
"""
import json
import sys

import numpy as np

from ptid.runs import main_cases as mc

total, half, full, hours = 0, 0, 0, []
for path in sys.argv[1:]:
    for line in open(path):
        r = json.loads(line)
        name, S = r["feeder"], (r.get("splits") or {}).get("1")
        if "_M" not in name or not S or not S.get("days"):
            continue
        pool, layout, draw, _, seed = name.replace("main_edp_", "").split("_")
        f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
        if not f.der:
            continue
        kwh = f.mg()[4]
        cum = {}
        for e in S["days"][-1]["hourly"]:
            for i, a in (e.get("order") or {}).items():
                c = cum.setdefault(int(i), [0., 0., 0., 0])
                c[0] += a
                c[1], c[2], c[3] = max(c[1], c[0]), min(c[2], c[0]), c[3]+1
        bad = []
        for i, (_, top, bottom, n_h) in cum.items():
            total += 1
            hours.append(n_h)
            half += top-bottom > kwh[i]/2
            if top-bottom > 1.01*kwh[i]:                 # beyond rounding (orders are logged to 0.01 kW)
                full += 1
                bad.append(f"meter {i}: {top-bottom:.1f} kWh against {kwh[i]:.1f} kWh in {n_h} order hours")
        if bad:
            print(name.replace("main_edp_dev_", ""), "; ".join(bad))
print(f"microgrids ordered: {total} (order hours each: median {np.median(hours):.0f}, max {max(hours)}); swing above "
      f"half the battery: {half}; above the whole battery: {full}")
