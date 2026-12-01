"""The fair 8 + 0 rung for accuracy: Algorithm 1 as the ladder runs it at the end of each day (node_probe2.refit:
arm D's settings, the root swap and polish, pruning), on the 8 passive days. The ladder's 8 + 0 row is the identification
arm's tree, which skips the pruning, so its accuracy is not comparable with 7 + 1 and 6 + 2. Prints the outcome and the
meters whose whole path to the transformer is right. Run from topology_study (feeders in turn):
    python -B experiments/node_miqp/diagnostics/passive_refit_check.py LAYOUT_DRAW [LAYOUT_DRAW ...] >> OUT.jsonl
e.g. A1_0 M2s_1 (seed 81, dev pool).
"""
import json
import sys
import time

from ptid.runs import main_cases as mc, node_probe2
from ptid.runs.node_probe2 import outcome
from ptid.runs.node_study import Simulator, root_lines, truth


def path(tree, i):
    return frozenset(tuple(sorted(C)) for C in tree if i in C)


def check(name, seed=81):
    layout, draw = name.split("_")
    mc.probe_settings((12, 2000, 30000, 20000))
    f = mc.make_main(layout, seed, int(draw), "dev")
    t0 = time.perf_counter()
    tree, model, moves, _ = node_probe2.refit(Simulator(f).history(), node_probe2.SECONDS)
    out = outcome(model, tree, f, node_probe2.SECONDS)
    T = [tuple(sorted(C)) for C in truth(f)[0]]
    behind = sorted({i for L in root_lines(f) for i in L})
    tr = [tuple(sorted(C)) for C in tree]
    print(json.dumps(dict(feeder=f.name, rung="8+0 refit", **out, moves=moves,
                          right=sum(path(tr, i) == path(T, i) for i in range(f.n)), n=f.n,
                          right_behind=sum(path(tr, i) == path(T, i) for i in behind), behind=len(behind),
                          extra=len(set(tr)-set(T)), missing=len(set(T)-set(tr)),
                          seconds=round(time.perf_counter()-t0))), flush=True)


if __name__ == "__main__":
    for name in sys.argv[1:]:
        check(name)
