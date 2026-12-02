"""Why does basic (B: Algorithm 1 without the node MIQP) miss cabinet lines? (the user, 2026-12-02: "basic did not
find the right path or the cabinet line: is it built to perform badly?"). For each row with arms B and D, and each
true cabinet (root) line L:
  - evidence of L on the 8 days (the row's), whether L is in the builders' pool and in the first tree solve;
  - found by B, by D;
  - where B misses it: the node of B's final tree that would hold L, its number of children, whether L is a union
    of them (insertable there in one step) and whether B was allowed to search that node (at most 9 children);
  - H(B) - H(D) on the same data (positive: B's tree scores worse, so B's miss is a search failure, not a lack of
    evidence), and the meters behind L (whose path is wrong while L is missing).
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/basic_miss_check.py ROWS [ROWS ...]
"""
import sys

from ptid.method.sets import basis, canonical, children
from ptid.runs import main_cases as mc
from ptid.runs.node_study import Simulator, model_of, read_rows, score

WIDE = 9


def holder(tree, L, leaves):
    fam = canonical([*basis(leaves), *tree])
    node = min((C for C in fam if set(L) < set(C)), key=len)
    kids = list(children(fam, leaves)[node])
    union = all(set(k) <= set(L) or not set(k) & set(L) for k in kids)
    return node, kids, union


print("| case | line (meters) | evidence | in pool | in first solve | B | D | B's node: children | union of them | "
      "B may search it | H(B) - H(D) |")
print("| --- | ---: | ---: | :---: | :---: | :---: | :---: | ---: | :---: | :---: | ---: |")
for path in sys.argv[1:]:
    for r in read_rows(path):
        if not {"B", "D"} <= set(r["arms"]):
            continue
        f = mc.case_of(r["feeder"])
        data = Simulator(f).history()
        model, _ = model_of(data)
        TB = canonical([tuple(C) for C in r["arms"]["B"]["tree"]])
        TD = canonical([tuple(C) for C in r["arms"]["D"]["tree"]])
        dH = score(model, TB)-score(model, TD)
        for k, x in enumerate(r["roots"]):
            L = tuple(x["line"])
            fb, fd = L in set(TB), L in set(TD)
            node = ""
            if not fb:
                _, kids, union = holder(TB, L, model.leaves)
                node = f"{len(kids)} | {'yes' if union else 'no'} | {'yes' if len(kids) <= WIDE else 'no'}"
            else:
                node = "- | - | -"
            print(f"| {f.name.replace('main_edp_dev_', '')} | {len(L)} | {x['evidence']:.1f} | "
                  f"{'yes' if x['in_pool'] else 'no'} | {'yes' if r['roots_in_first'][k] else 'no'} | "
                  f"{'yes' if fb else 'no'} | {'yes' if fd else 'no'} | {node} | {dH:+.1f} |", flush=True)
