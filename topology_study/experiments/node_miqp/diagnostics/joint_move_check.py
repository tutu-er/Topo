"""The joint move on the trap cases (the user, 2026-12-02: "test the joint move on the trap cases quickly"). In 6 of
40 main cases the reported tree keeps false lines whose removal costs 6.9-109, next to a wrong line crossing a cabinet
line (nested_false_check.py): the two prop each other up, so no one-at-a-time step removes either.

The joint move at a line X of tree T: take X out; at its node v take the best other union L of v's children (all
unions enumerated up to 9 children, the node MIQP beyond, warm-started, 60 s), or no line; then release: drop, one at
a time, the line strictly inside X or L whose removal lowers H most, while one does (exact refits). The move is taken
when the result scores lower than T. Each pass takes the best move over all X; passes repeat while one improves (at
most 4). Start: the reported 8 + 0 tree as Algorithm 1's end makes it (node_probe2.refit: finish, prune, the decided
step) from the base row's tree; end: the decided step again. Logged: each move (X, L, released lines, gain with and
without the release), and for both trees H - H(true), right path, behind cabinets, cabinet lines, extra and crossing
lines. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/joint_move_check.py OUT WORKERS CASE [CASE ...]   (CASE: a feeder name)
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import combinations
import sys
import time
from pathlib import Path

ROWS = ("main_cab_dev_base81", "mg_bal81_base", "a82_base", "mg_bal82_83_base")


def measures(f, model, T, h_true):
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import score
    T = [tuple(C) for C in canonical(T)]
    true = set(map(tuple, f.truth()[0]))
    cross = lambda C, R: set(C) & set(R) and not set(C) <= set(R) and not set(R) <= set(C)
    behind = sorted({i for rl in f.root_lines() for i in rl})
    return dict(dH=round(score(model, T)-h_true, 2), right=round(mc.right_paths(T, f)[0]/f.n, 3),
                behind=round(mc.right_paths(T, f, behind)[0]/max(len(behind), 1), 3),
                cabinets=sum(tuple(L) in set(T) for L in f.root_lines()), of=len(f.root_lines()),
                extra=len(set(T)-true), crossing=sum(any(cross(C, R) for R in true) for C in T))


def best_union(model, rest, kids, X, seconds):
    """The best union of 2 to d-1 of `kids` other than X's, refitted with `rest` (enumerated up to 9 kids)."""
    from ptid.method.search import node_miqp
    from ptid.method.sets import canonical
    from ptid.runs.node_study import score, union_search
    d = len(kids)
    chosen = frozenset(a for a, kid in enumerate(kids) if set(kid) <= set(X))
    if d < 3:
        return None
    U = lambda S: tuple(sorted(i for a in S for i in kids[a]))
    if d <= 9:
        best = None
        for k in range(2, d):
            for S in combinations(range(d), k):
                if frozenset(S) == chosen:
                    continue
                h = score(model, canonical([*rest, U(S)]))
                if best is None or h < best[0]:
                    best = (h, U(S))
        return None if best is None else best[1]
    start = union_search(model, rest, kids, forbid=chosen)
    line = node_miqp(model, rest, kids, seconds, exclude=[chosen], start=start)[0]
    return None if line is None else tuple(sorted(line))


def release(model, T, region):
    """Drop, one at a time, the line strictly inside a region line whose removal lowers H most, while one does."""
    from ptid.method.sets import canonical
    from ptid.runs.node_study import score
    out = []
    while True:
        h = score(model, T)
        best = None
        for C in T:
            if any(set(C) < set(R) for R in region):
                h2 = score(model, canonical(D for D in T if D != C))
                if h2 < h-1e-9 and (best is None or h2 < best[0]):
                    best = (h2, C)
        if best is None:
            return T, out
        T = canonical(D for D in T if D != best[1])
        out.append(list(best[1]))


def job(name):
    from ptid.method.sets import basis, canonical, children
    from ptid.runs import main_cases as mc
    from ptid.runs.node_probe2 import decided, finish
    from ptid.runs.node_study import Simulator, model_of, read_rows, score
    t0 = time.perf_counter()
    row = next(r for p in ROWS for r in read_rows(f"experiments/node_miqp/{p}.jsonl") if r["feeder"]["name"] == name)
    f = mc.case_of(row["feeder"])
    model, _ = model_of(Simulator(f).history())
    h_true = score(model, f.truth()[0])
    T0 = canonical([tuple(C) for C in row["arms"]["D"]["tree"]])
    T = finish(model, T0, 60.)[0]
    T = mc.prune(model, T)[0]
    T = canonical(decided(model, T)[0])
    rep = measures(f, model, T, h_true)
    moves = []
    for _ in range(4):
        h0, best = score(model, T), None
        for X in sorted(T, key=lambda C: (-len(C), C)):
            rest = [C for C in T if C != X]
            fam = canonical([*basis(model.leaves), *rest])
            parent = min((v for v in fam if set(X) < set(v)), key=len)
            kids = list(children(fam, model.leaves)[parent])
            for L in (best_union(model, rest, kids, X, 60.), None):
                T1 = canonical([*rest, *([L] if L else [])])
                plain = score(model, T1)
                T2, released = release(model, T1, [X, *([L] if L else [])])
                h2 = score(model, T2)
                if h2 < h0-1e-6 and (best is None or h2 < best[0]):
                    best = (h2, T2, dict(X=len(X), L=None if L is None else len(L), released=[len(C) for C in released],
                                         gain=round(h0-h2, 2), gain_without_release=round(h0-plain, 2)))
        if best is None:
            break
        T = best[1]
        moves.append(best[2])
    T = canonical(decided(model, T)[0])
    return dict(feeder=name, reported=rep, joint=measures(f, model, T, h_true), moves=moves,
                seconds=round(time.perf_counter()-t0))


if __name__ == "__main__":
    from ptid.runs.node_study import read_rows, write_row
    out, workers, cases = Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3:]
    done = {r["feeder"] for r in read_rows(out)}
    todo = [c for c in cases if c not in done]
    print(f"{len(todo)} cases -> {out}", flush=True)
    with ProcessPoolExecutor(workers) as pool:
        for j in as_completed([pool.submit(job, c) for c in todo]):
            r = j.result()
            write_row(out, r)
            a, b = r["reported"], r["joint"]
            print(f"{r['feeder'].replace('main_edp_dev_', '')} ({r['seconds']/60:.0f} min): reported dH {a['dH']:+.1f} "
                  f"right {100*a['right']:.0f}% cab {a['cabinets']}/{a['of']} extra {a['extra']} cross {a['crossing']} "
                  f"-> joint dH {b['dH']:+.1f} right {100*b['right']:.0f}% cab {b['cabinets']}/{b['of']} extra "
                  f"{b['extra']} cross {b['crossing']}; moves {r['moves']}", flush=True)
