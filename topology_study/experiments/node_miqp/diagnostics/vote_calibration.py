"""How informative are the builders' votes? (the user, 2026-12-02: "is price = beta + a - b votes reasonable?") Over
the base rows' nine builder trees (8 passive days) and the true networks: every distinct pool line, its votes (trees
holding it), and whether it is true, false but compatible with the true tree, or crossing a true line; by votes, and
by votes for lines holding two or more true lines (cabinet level) apart. Also the true cabinet lines' votes. The
empirical log-odds of "true" against votes shows whether the price may be affine in the votes (a naive-Bayes vote
model gives exactly that) and how steep. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/vote_calibration.py ROWS [ROWS ...]
"""
import math
import sys
from collections import Counter, defaultdict

from ptid.method.sets import canonical
from ptid.runs import main_cases as mc
from ptid.runs.node_study import read_rows

by = defaultdict(Counter)
cab_votes = Counter()
for path in sys.argv[1:]:
    for r in read_rows(path):
        name = r["feeder"]["name"]
        layout, draw = name.replace("main_edp_dev_", "").split("_")[:2]
        f = mc.make_main(layout, int(name.split("_s")[-1]), int(draw), "dev")
        true = set(map(tuple, f.truth()[0]))
        trees = [set(canonical([tuple(C) for C in t])) for t in r["builder_trees"].values()]
        votes = Counter(C for t in trees for C in t)
        for C, v in votes.items():
            crosses = any(set(C) & set(T) and not set(C) <= set(T) and not set(T) <= set(C) for T in true)
            kind = "true" if C in true else ("crossing" if crosses else "compatible")
            level = "cabinet level" if sum(set(T) <= set(C) for T in true if T != C) >= 2 else "lateral level"
            by[("all", v)][kind] += 1
            by[(level, v)][kind] += 1
        for rl in f.root_lines():
            cab_votes[votes.get(tuple(rl), 0)] += 1

for level in ("all", "lateral level", "cabinet level"):
    print(f"\n{level}")
    print("| votes | lines | true | compatible | crossing | P(true) | log-odds true |")
    print("| ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for v in range(1, 10):
        c = by[(level, v)]
        n = sum(c.values())
        if n:
            p = (c["true"]+.5)/(n+1)
            print(f"| {v} | {n} | {c['true']} | {c['compatible']} | {c['crossing']} | {100*c['true']/n:.0f}% | "
                  f"{math.log(p/(1-p)):+.2f} |")
print("\ntrue cabinet lines by votes:", dict(sorted(cab_votes.items())))
