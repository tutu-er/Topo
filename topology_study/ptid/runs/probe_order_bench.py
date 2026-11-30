"""Benchmark of the hourly order rules: exact enumeration (up to 8 customers), shortlist-exact and the order MIQP.

Run from topology_study:  python -B -m ptid.runs.probe_order_bench experiments/probe_order/<name>.json
The AC hours are probe_order_exact.ac_cases (seeds 21-22, hours 0/6/12/18), each with 3-20 customers and both budgets.
"""
import json
import sys
import time

import numpy as np

from ptid.runs import probe_order_exact as P

PARTICIPANTS = (3, 5, 6, 8, 12, 20)
EXACT_UP_TO = 8
PROVEN = 1e-4      # relative certified gap counted as a proof of optimality (Gurobi's default MIPGap)


def run(out):
    P.PARTICIPANTS = PARTICIPANTS
    rows = []
    for info, case in P.ac_cases():
        for budget in P.CAPS:
            n = info["nominated_meters"]
            r = dict(n=n, seed=info["seed"], hour=info["hour"], budget=budget)
            if n <= EXACT_UP_TO:
                t0 = time.perf_counter()
                r["exact"] = P.exact(case, budget)[0]
                r["exact_s"] = time.perf_counter()-t0
            t0 = time.perf_counter()
            js, us, _ = P.shortlist_exact(case, budget)
            r.update(short=js, short_s=time.perf_counter()-t0)
            t0 = time.perf_counter()
            jm, _, _, ub, st = P.order_miqp(case, budget, start=us)
            r.update(miqp=jm, ub=ub, status=st, miqp_s=time.perf_counter()-t0)
            rows.append(r)
            print(n, info["seed"], info["hour"], budget,
                  {k: (round(v, 2) if isinstance(v, float) else v) for k, v in r.items()
                   if k not in ("n", "seed", "hour", "budget")}, flush=True)
    json.dump(rows, open(out, "w"), indent=1)
    table(rows)


def table(rows):
    print("\n| customers | problems | shortlist reaches optimum | MIQP reaches optimum | proven optimal (gap < 0.01%) "
          "| mean certified gap | median MIQP s |")
    print("| ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for n in PARTICIPANTS:
        g = [r for r in rows if r["n"] == n]
        if not g:
            continue
        best = [max(r.get("exact", -1), r["short"], r["miqp"]) for r in g]
        so = sum(r["short"] >= b-1e-6 for r, b in zip(g, best))
        mo = sum(r["miqp"] >= b-1e-6 for r, b in zip(g, best))
        gaps = [(r["ub"]-max(r["short"], r["miqp"]))/max(r["ub"], 1.) for r in g]
        ex = "(exact)" if n <= EXACT_UP_TO else "(best found)"
        print(f"| {n} | {len(g)} | {so} {ex} | {mo} {ex} | {sum(x < PROVEN for x in gaps)} | {100*np.mean(gaps):.2f}% "
              f"| {np.median([r['miqp_s'] for r in g]):.2f} |")


if __name__ == "__main__":
    if sys.argv[1:2] == ["--table"]:
        table(json.load(open(sys.argv[2])))
    else:
        run(sys.argv[1])
