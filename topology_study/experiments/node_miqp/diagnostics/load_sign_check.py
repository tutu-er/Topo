"""Unmetered generation (u < 0, e.g. PV that nobody meters): does Algorithm 1 (S) place it as it places a load? The
12-meter check feeder of load_place_check.py with the same evening-shaped profile at -5% and -10% of the metered power,
at the LV board, at lateral 1's bus and at lateral 2's bus (behind the shared segment). Until 2026-12-02 the gate was
one-sided (share >= 1%) and never modelled generation; this check, with the gate forced open, is why it is two-sided
now (|share| >= 1%, which models these shares as they are). Run from topology_study:
    python -B experiments/node_miqp/diagnostics/load_sign_check.py OUT.jsonl WORKERS
"""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

SHARES = (-.05, -.10)


def job(args):
    sys.path.insert(0, os.path.join(os.getcwd(), "experiments", "node_miqp", "diagnostics"))
    import load_place_check
    return load_place_check.job(args)


if __name__ == "__main__":
    sys.path.insert(0, os.path.join(os.getcwd(), "experiments", "node_miqp", "diagnostics"))
    from load_place_check import PLACES
    jobs = [(b, s) for b in PLACES for s in SHARES]
    with ProcessPoolExecutor(int(sys.argv[2])) as pool, open(sys.argv[1], "w") as out:
        for r in pool.map(job, jobs):
            out.write(json.dumps(r)+"\n")
            print(f"{r['place']:40s} {100*r['share']:4.0f}%: share {r['gate']}, right {r['right']}/{r['n']}, extra "
                  f"{r['extra']}, path {r['path']} (true {r['true_path']}) right {r['path_right']}, place gap "
                  f"{r['place_gap']} decided {r['decided']}, evidence {r['evidence']}, {r['seconds']} s", flush=True)
