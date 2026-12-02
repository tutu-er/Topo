"""Does Algorithm 1 beat the best tree the builders' pool already holds? (the user, 2026-12-02: "have we compared
Algorithm 1 with the best tree found with the pool of builders? does the node MIQP matter?"). For each base row
(8 passive days), on the same data and without the truth:
  - best builder: the builder tree with the lowest score H (picked by the score, not by accuracy);
  - pool best: Algorithm 1's line 3 alone (identify.solve: local search from every builder tree, then the tree MIQP
    over all pool lines, `mid` limits): the best tree made of pool lines;
  - basic (B, when the row has it) and proposed (D): the rows' Algorithm 1 trees.
Accuracy as in ladder_accuracy: F1, right path (all meters), right path behind cabinet lines, cabinet lines found,
extra lines; and H - H(true). Run from topology_study:
    python -B experiments/node_miqp/diagnostics/pool_best_check.py OUT WORKERS ROWS [ROWS ...]
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import sys
from pathlib import Path

from ptid.method.identify import solve
from ptid.method.sets import canonical
from ptid.runs import main_cases as mc
from ptid.runs.node_study import Simulator, grouping_f1, model_of, read_rows, score, write_row


def measures(f, model, tree, h_true):
    tree = canonical([tuple(C) for C in tree])
    true = set(map(tuple, f.truth()[0]))
    behind = sorted({i for rl in f.root_lines() for i in rl})
    return dict(f1=grouping_f1(tree, list(true)), right=mc.right_paths(tree, f)[0]/f.n,
                behind=mc.right_paths(tree, f, behind)[0]/max(len(behind), 1),
                cabinets=sum(tuple(rl) in set(tree) for rl in f.root_lines()), of=len(f.root_lines()),
                extra=len(set(tree)-true), dH=score(model, tree)-h_true)


def job(row):
    f = mc.case_of(row["feeder"])
    data = Simulator(f).history()
    model, load = model_of(data)
    assert not load, f.name
    h_true = score(model, f.truth()[0])
    B = row["builder_trees"]
    H = {k: score(model, canonical([tuple(C) for C in t])) for k, t in B.items()}
    best = min(H, key=H.get)
    st = mc.arm_settings(mc.limits("mid"))["D"]
    trees = [canonical([tuple(C) for C in t]) for t in B.values()]
    pool = canonical(C for t in trees for C in t)
    seconds = st.short_seconds if f.n <= st.large_n else st.long_seconds
    first, info = solve(model, pool, list(dict.fromkeys(frozenset(t) for t in trees)), seconds, st)
    out = dict(feeder=f.name, best_builder=best, builder_H={k: round(v-h_true, 1) for k, v in H.items()},
               pool_status=int(info["status"]) if info.get("status") is not None else None,
               arms={"best builder": measures(f, model, B[best], h_true),
                     "pool best": measures(f, model, first, h_true)})
    for a in ("B", "D"):
        if a in row["arms"]:
            out["arms"][a] = measures(f, model, row["arms"][a]["tree"], h_true)
    return out


if __name__ == "__main__":
    out, workers = Path(sys.argv[1]), int(sys.argv[2])
    done = {r["feeder"] for r in read_rows(out)}
    rows = [r for p in sys.argv[3:] for r in read_rows(p) if r["feeder"]["name"] not in done]
    print(f"{len(rows)} rows -> {out}", flush=True)
    with ProcessPoolExecutor(workers) as pool:
        for j in as_completed([pool.submit(job, r) for r in rows]):
            r = j.result()
            write_row(out, r)
            print(r["feeder"], r["best_builder"], {k: (round(100*v["right"]), v["cabinets"], round(v["dH"])) for k, v in r["arms"].items()}, flush=True)
