"""The user's case (2026-12-02): a false line {1,2} inside a true line {1,2,3} that the node MIQP added later. Does the
final tree keep such lines, and why? For each base row's proposed tree (8 passive days, after prune and the decided
step) and each line not in the true tree: compatible or crossing, its size, the smallest true line holding it (or
the root), and its removal cost H(T - C) - H(T) (the decided step keeps it only when this is at least m). Also: the
same for the trees right after Algorithm 1 (before prune and the decided step) is not in the rows; see step_trace.
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/nested_false_check.py ROWS [ROWS ...]
"""
import sys

from ptid.method.sets import canonical
from ptid.runs import main_cases as mc
from ptid.runs.node_study import Simulator, model_of, read_rows, score

print("| case | false line (meters) | kind | inside true line of | removal cost | true lines inside it |")
print("| --- | ---: | --- | ---: | ---: | ---: |")
for path in sys.argv[1:]:
    for r in read_rows(path):
        f = mc.case_of(r["feeder"])
        T = canonical([tuple(C) for C in r["arms"]["D"]["tree"]])
        true = set(map(tuple, f.truth()[0]))
        false = [C for C in T if C not in true]
        if not false:
            continue
        model, _ = model_of(Simulator(f).history())
        h = score(model, T)
        for C in false:
            cross = any(set(C) & set(R) and not set(C) <= set(R) and not set(R) <= set(C) for R in true)
            holders = [R for R in true if set(C) < set(R)]
            holder = min(holders, key=len) if holders else None
            rise = score(model, canonical(D for D in T if D != C))-h
            inside = sum(set(R) < set(C) for R in true)
            print(f"| {f.name.replace('main_edp_dev_', '')} | {len(C)} | {'crossing' if cross else 'compatible'} | "
                  f"{len(holder) if holder else 'root'} | {rise:+.1f} | {inside} |", flush=True)
