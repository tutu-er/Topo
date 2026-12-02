"""Are the lines of Algorithm 1's first step reliable, and do unreliable ones block the node MIQP? (the user,
2026-12-02: "we need more reliable and stronger lines from the first step, to leave the node MIQP enough space; we only
want lines that are true or at least compatible with the true topology"). A line is compatible with the true tree when
it crosses none of its lines (nested in or disjoint from each). Only a crossing line can stop a missing true line from
being a union of children at its node, i.e. from being found by one node MIQP there. For each base row (8 passive
days), on the same data:
  first   Algorithm 1's line 3 (identify.solve over the builders' pool: local search, then the tree MIQP);
  anchors its lines decided by the flip test (label_groupings: what Algorithm 1 keeps as anchors);
  strong  its lines whose removal raises H by at least m (node_probe2.decided on the first tree);
  final   the row's D tree.
Per tree: lines true / compatible / crossing, F1, right path; per cabinet line: present, insertable (a union of the
children of its node: one node MIQP away; the node's width), or blocked (how many crossing lines, their labels).
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/first_step_check.py OUT WORKERS ROWS [ROWS ...] [--only NAME,...]
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
import sys
import time
from pathlib import Path

from ptid.method.identify import solve
from ptid.method.labels import DECIDED, label_groupings
from ptid.method.sets import basis, canonical, children
from ptid.runs import main_cases as mc
from ptid.runs.node_probe2 import decided
from ptid.runs.node_study import Simulator, grouping_f1, model_of, read_rows, score, write_row


def crosses(a, b):
    a, b = set(a), set(b)
    return bool(a & b) and not a <= b and not b <= a


def kind(C, true):
    return "true" if C in true else ("crossing" if any(crosses(C, T) for T in true) else "compatible")


def where(tree, L, leaves):
    """Present, insertable at a node of `width` children (one node MIQP away), or blocked by crossing lines."""
    if L in set(tree):
        return dict(state="present")
    block = [C for C in tree if crosses(C, L)]
    if block:
        return dict(state="blocked", by=[list(C) for C in block])
    fam = canonical([*basis(leaves), *tree])
    node = min((C for C in fam if set(L) < set(C)), key=len)
    return dict(state="insertable", width=len(children(fam, leaves)[node]))


def job(row):
    t0 = time.perf_counter()
    f = mc.case_of(row["feeder"])
    data = Simulator(f).history()
    model, load = model_of(data)
    assert not load, f.name
    true = set(map(tuple, f.truth()[0]))
    st = mc.arm_settings(mc.limits("mid"))["D"]
    trees = [canonical([tuple(C) for C in t]) for t in row["builder_trees"].values()]
    pool = canonical(C for t in trees for C in t)
    seconds = st.short_seconds if f.n <= st.large_n else st.long_seconds
    first = canonical(solve(model, pool, list(dict.fromkeys(frozenset(t) for t in trees)), seconds, st)[0])
    labels, _ = label_groupings(model, first, pool, st.m, st.flip_seconds or seconds, st.seed, None, st.tighten)
    lab = {tuple(M): l["label"] for M, l in labels.items() if l["inside"]}
    anchors = canonical(M for M in lab if lab[M] == DECIDED)
    strong = decided(model, first)[0]
    out = dict(feeder=f.name, seconds=None, trees={})
    for name, T in (("first", first), ("anchors", anchors), ("strong", strong),
                    ("final", canonical([tuple(C) for C in row["arms"]["D"]["tree"]]))):
        T = [tuple(C) for C in canonical(T)]
        kinds = [kind(C, true) for C in T]
        out["trees"][name] = dict(
            lines=len(T), true=kinds.count("true"), compatible=kinds.count("compatible"),
            crossing=kinds.count("crossing"), f1=grouping_f1(T, list(true)), right=mc.right_paths(T, f)[0]/f.n,
            labels_of_crossing=[lab.get(C, "-") for C, k in zip(T, kinds) if k == "crossing"],
            labels_of_compatible=[lab.get(C, "-") for C, k in zip(T, kinds) if k == "compatible"],
            cabinets=[dict(line=len(L), **where(T, tuple(L), model.leaves)) for L in f.root_lines()])
    out["first_labels"] = {k: sum(v == k for v in lab.values()) for k in set(lab.values())}
    out["seconds"] = round(time.perf_counter()-t0)
    return out


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--only")]
    only = next((a.split("=", 1)[1].split(",") for a in sys.argv[1:] if a.startswith("--only=")), None)
    out, workers = Path(args[0]), int(args[1])
    done = {r["feeder"] for r in read_rows(out)}
    rows = [r for p in args[2:] for r in read_rows(p) if r["feeder"]["name"] not in done
            and (only is None or any(x in r["feeder"]["name"] for x in only))]
    print(f"{len(rows)} rows -> {out}", flush=True)
    with ProcessPoolExecutor(workers) as pool:
        for j in as_completed([pool.submit(job, r) for r in rows]):
            r = j.result()
            write_row(out, r)
            T = r["trees"]
            print(r["feeder"].replace("main_edp_dev_", ""), r["seconds"], "s, first labels", r["first_labels"], "|",
                  "; ".join(f"{k}: {v['lines']} lines {v['true']}/{v['compatible']}/{v['crossing']} F1 {v['f1']:.2f} "
                            f"right {100*v['right']:.0f}% cab {[c['state'][:5] + str(c.get('width', '')) for c in v['cabinets']]}"
                            for k, v in T.items()), flush=True)
