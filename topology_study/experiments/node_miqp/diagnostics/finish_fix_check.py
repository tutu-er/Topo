"""The 8 + 0 finish on the cases whose stored finished tree crosses (2026-12-02 review: node_probe2.move made crossing
families). For each case: the stored row's tree (8 passive days, as identified, then the decided step), finished again
with the fixed code (root swap kept only when it lowers H, meter moves that keep a tree), then the decided step, as
probe_cert.head does. Prints, for the stored and the new finished tree: crossing pairs, right paths, behind cabinets,
cabinet lines found, extra lines, and H - H(true). Run from topology_study:
    python -B experiments/node_miqp/diagnostics/finish_fix_check.py ROWS FEEDER [FEEDER ...]
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations


def crossing(tree):
    return sum(1 for A, B in combinations(map(set, tree), 2) if A & B and not A <= B and not B <= A)


def job(args):
    rows, name = args
    sys.path.insert(0, "experiments/node_miqp/diagnostics")
    from ladder_accuracy import feeder_of
    from ptid.runs import main_cases as mc, node_probe2
    from ptid.runs.node_study import Simulator, model_of, score, truth
    r = next(json.loads(l) for l in open(rows, encoding="utf-8") if json.loads(l)["feeder"] == name)
    f = feeder_of(name)
    model, _ = model_of(Simulator(f).history())
    h_true = score(model, truth(f)[0])
    behind = sorted({i for L in f.root_lines() for i in L})
    true = set(map(tuple, truth(f)[0]))

    def measure(tree):
        tree = [tuple(sorted(C)) for C in tree]
        return dict(crossing=crossing(tree), right=mc.right_paths(tree, f)[0], n=f.n,
                    behind=mc.right_paths(tree, f, behind)[0], nb=len(behind),
                    cabinets=sum(L in set(tree) for L in f.root_lines()), of=len(f.root_lines()),
                    extra=len(set(tree)-true), dH=round(score(model, tree)-h_true, 2))
    start = node_probe2.decided(model, [tuple(C) for C in r["proposed"]["tree"]])[0]
    new, moves = node_probe2.finish(model, start, 60.)
    new = node_probe2.decided(model, new)[0]
    return name, measure(r["proposed_finished"]["tree"]), measure(new), len(moves)


if __name__ == "__main__":
    rows, names = sys.argv[1], sys.argv[2:]
    with ProcessPoolExecutor(len(names)) as pool:
        for name, old, new, moves in pool.map(job, [(rows, x) for x in names]):
            show = lambda m: (f"crossing {m['crossing']}, right {m['right']}/{m['n']}, behind {m['behind']}/{m['nb']}, "
                              f"cabinets {m['cabinets']}/{m['of']}, extra {m['extra']}, H-H(true) {m['dH']:+.2f}")
            print(f"{name.replace('main_edp_dev_', '')}\n  stored (old code): {show(old)}\n  fixed code:        "
                  f"{show(new)} ({moves} polish moves)", flush=True)
