"""Where Algorithm 1's time goes: one run (node_probe2.refit with the ladder's settings: arm D at PROBE_LIMITS) on a
feeder's 8 passive days under cProfile. Prints Gurobi's optimize time by the function that called it, and the top
functions by own time. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/algorithm1_profile.py LAYOUT DRAW SEED > OUT.txt
"""
import cProfile
import pstats
import sys
import time

from ptid.runs import main_cases as mc, node_probe2, probe_cert as P
from ptid.runs.node_study import Simulator


def main(layout, draw, seed):
    mc.probe_settings((12, 2000, 30000, 20000))
    f = mc.make_main(layout, int(seed), int(draw), "dev")
    data = Simulator(f).history()
    prof = cProfile.Profile()
    t0 = time.perf_counter()
    prof.enable()
    node_probe2.refit(data, P.SECONDS)
    prof.disable()
    wall = time.perf_counter()-t0
    st = pstats.Stats(prof)
    total = {}                                          # {caller: [solves, seconds]}
    for (file, line, name), (cc, nc, tt, ct, callers) in st.stats.items():
        if "optimize" in name and "gurobipy" in name:
            for (cfile, cline, cname), (_, cnc, _, cct) in callers.items():
                key = f"{cfile.split('ptid')[-1]}:{cline} {cname}"
                total.setdefault(key, [0, 0.])
                total[key][0] += cnc
                total[key][1] += cct
    print(f"{f.name}: Algorithm 1 wall {wall/60:.1f} min")
    gurobi = sum(v[1] for v in total.values())
    print(f"Gurobi optimize: {gurobi/60:.1f} min ({100*gurobi/wall:.0f}% of the run), "
          f"{sum(v[0] for v in total.values())} solves")
    for k, v in sorted(total.items(), key=lambda kv: -kv[1][1]):
        print(f"  {v[1]/60:7.1f} min  {100*v[1]/wall:4.0f}%  {v[0]:5d} solves  {k}")
    print("\ntop functions by own time:")
    st.sort_stats("tottime").print_stats(15)
    print("\ncumulative (ptid only):")
    st.sort_stats("cumulative").print_stats("ptid", 30)


if __name__ == "__main__":
    main(*sys.argv[1:4])
