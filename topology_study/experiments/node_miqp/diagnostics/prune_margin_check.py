"""What would a decided tree look like? Offline, on the ladder rows' 8 + 0 trees (identification tree, polished) and the
8 passive days: drop, one at a time, the line whose removal raises H least while that rise is below m (a line is kept
only when its existence is decided at m, as the certificate decides). Prints the accuracy before and after and every
line dropped (its size, the rise, whether it was a true line). No change to Algorithm 1; a check before proposing one.
(Seed 81, M2s_0: a spurious 52-meter line above the outer cabinet paid 0.64 more than a line's price even on the true
tree, so it was kept at every rung; extra_line_check.py.) Run from topology_study:
    python -B experiments/node_miqp/diagnostics/prune_margin_check.py ROWS [ROWS ...] >> OUT.jsonl
"""
import json
import sys

from ptid.method.sets import canonical
from ptid.runs import main_cases as mc
from ptid.runs.node_probe2 import grouping_f1
from ptid.runs.node_study import M, Simulator, model_of, root_lines, score, truth


def path(tree, i):
    return frozenset(tuple(sorted(C)) for C in tree if i in C)


def accuracy(f, tree):
    T = [tuple(sorted(C)) for C in truth(f)[0]]
    tree = [tuple(sorted(C)) for C in tree]
    behind = sorted({i for L in root_lines(f) for i in L})
    return dict(f1=round(grouping_f1(tree, truth(f)[0]), 4), right=sum(path(tree, i) == path(T, i) for i in range(f.n)),
                right_behind=sum(path(tree, i) == path(T, i) for i in behind), n=f.n, behind=len(behind),
                extra=len(set(tree)-set(T)), missing=len(set(T)-set(tree)))


def prune_at(model, tree, margin=M):
    tree, dropped = canonical(tree), []
    while tree:
        h = score(model, tree)
        rise = {C: score(model, canonical(D for D in tree if D != C))-h for C in tree}
        C = min(rise, key=rise.get)
        if rise[C] >= margin:
            break
        tree = canonical(D for D in tree if D != C)
        dropped.append((C, rise[C]))
    return tree, dropped


def check(row):
    pool, layout, draw, _, seed = row["feeder"].replace("main_edp_", "").split("_")
    f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
    model, _ = model_of(Simulator(f).history())
    tree = canonical(row["proposed_finished"]["tree"])
    pruned, dropped = prune_at(model, tree)
    T = set(map(tuple, truth(f)[0]))
    print(json.dumps(dict(feeder=f.name, before=accuracy(f, tree), after=accuracy(f, pruned),
                          dropped=[dict(size=len(C), rise=round(r, 2), true=tuple(C) in T) for C, r in dropped])),
          flush=True)


if __name__ == "__main__":
    for fn in sys.argv[1:]:
        for line in open(fn):
            check(json.loads(line))
