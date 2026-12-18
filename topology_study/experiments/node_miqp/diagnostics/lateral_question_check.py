"""Does asking about missed laterals (probe_cert.ADDITIONS, the "add a lateral" edit) raise the right paths? Reruns one logged probing day
from its start tree with the current probe_cert, ADDITIONS on or off, then the end of the day as the ladder
does it (Algorithm 1 on all data, kept only by m, the decided tree), and prints the meters with the right path for the
day's leader and the end-of-day tree, the questions asked and the certificate. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/lateral_question_check.py ROWS FEEDER SPLIT ON(0|1) [DER] >> OUT.jsonl
"""
import dataclasses
import json
import sys
import time

from ptid.runs import households, main_cases as mc, node_probe2, probe_cert as P
from ptid.runs.node_probe2 import outcome
from ptid.runs.node_study import Simulator, root_lines, truth


def path(tree, i):
    return frozenset(tuple(sorted(C)) for C in tree if i in C)


def right(f, tree):
    T = [tuple(sorted(C)) for C in truth(f)[0]]
    tree = [tuple(sorted(C)) for C in tree]
    behind = sorted({i for L in root_lines(f) for i in L})
    return dict(right=sum(path(tree, i) == path(T, i) for i in range(f.n)), n=f.n,
                right_behind=sum(path(tree, i) == path(T, i) for i in behind), behind=len(behind))


def check(rows_file, feeder, split, on, der=None):
    row = next(json.loads(line) for line in open(rows_file) if feeder in line.split('"rule"')[0])
    mc.probe_settings((12, 2000, 30000, 20000), row.get("switches") or ())
    P.ADDITIONS = bool(int(on))
    pool, layout, draw, _, seed = row["feeder"].replace("main_edp_", "").split("_")
    f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
    if der is not None:                                # the DER setting the logged rows were made with
        f = dataclasses.replace(f, der=der)
    sim = Simulator(f)
    start = f.hours-24*int(split)
    t0 = time.perf_counter()
    data, log, targets, lead = P.probe_day(f, sim, sim.hours(0, start), row["splits"][split]["start"]["tree"], start)
    end, model, _, kept = node_probe2.refit(data, P.SECONDS, prev=lead)
    out = outcome(model, end, f, P.SECONDS)
    asked = sorted({k for e in log for k in e["open"] if k.startswith("add")})
    print(json.dumps(dict(feeder=row["feeder"], split=int(split), lateral_questions=bool(int(on)),
                          world=dict(logged=households.kind_of(row["splits"][split].get("switches")),
                                     rerun=households.WORLD),
                          leader=right(f, lead), end=right(f, end), kept_leader=kept, certified=out["certified"],
                          questions=targets["questions"], asked_additions=asked, cost=round(sum(e["cost"] for e in log)),
                          end_gaps=targets["end"], seconds=round(time.perf_counter()-t0))), flush=True)


if __name__ == "__main__":
    check(*sys.argv[1:6])
