"""How much does the hour's order MIQP add over its warm start? (the user, 2026-12-02: "why is the probing MIQP
strict on the shortlist; can the solver find a good order with all flexible customers; does six have a reason?")
probe_cert.order solves the order MIQP over the whole menu (every participant's offers, at most 12 buys) for 20 s or
to a 1% gap, started from shortlist_exact (exact enumeration over the 6 customers whose best single offer is worth
most), and keeps the better. From the logged hours of ladder rows: per order hour, the shortlist's value J6, the MIQP's
J and bound UB, and the status. Reports: hours where the MIQP beat its start, J/J6, J/UB (how close to the proven
bound), status counts. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/order_start_check.py ROWS [ROWS ...]
"""
import json
import sys
from collections import Counter

import numpy as np

for path in sys.argv[1:]:
    better, same, hours, ratio, closeness, status, buys = 0, 0, 0, [], [], Counter(), []
    for line in open(path):
        r = json.loads(line)
        for S in r["splits"].values():
            for d in S["days"]:
                for e in d["hourly"]:
                    s = e.get("solver") or {}
                    if s.get("rule") != "miqp" or "short6" not in s:
                        continue
                    hours += 1
                    J6, J, UB = s["short6"], s["J"], s.get("bound")
                    status[str(s.get("status"))] += 1
                    if J > J6+1e-6*max(1., abs(J6)):
                        better += 1
                        if J6 > 0:
                            ratio.append(J/J6)
                    else:
                        same += 1
                    if UB is not None and UB > 0 and J > 0:
                        closeness.append(J/UB)
                    if e.get("order"):
                        buys.append(sum(1 for x in (e["order"].values() if isinstance(e["order"], dict) else e["order"]) if x))
    name = path.split("/")[-1]
    if not hours:
        print(f"{name}: no MIQP order hours logged")
        continue
    q = lambda xs, p: np.percentile(xs, p) if xs else float("nan")
    print(f"{name}: {hours} order hours; MIQP beat its shortlist start in {better} ({100*better/hours:.0f}%), "
          f"equal in {same}; when better, J/J6 median {q(ratio, 50):.2f} (90th pct {q(ratio, 90):.2f}); "
          f"J/UB median {q(closeness, 50):.2f}, 10th pct {q(closeness, 10):.2f}; status {dict(status)}; "
          f"customers ordered per hour median {q(buys, 50):.0f}, max {max(buys) if buys else 0}")
