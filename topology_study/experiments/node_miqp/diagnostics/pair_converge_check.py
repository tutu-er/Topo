"""The two-line node MIQP given time (2026-12-03). node_converge_check.txt: on M2p_1 s81 and M2p_0 s83 the root's
single-line node MIQP, solved to proof, returns a compromise across both side-by-side cabinets, so waiting longer only
proves the trap. Does the two-line node MIQP (search.node_miqp_multi, each line at its price; the pair search of arm
SP), given SECONDS and started from the proved single line, converge and return the two cabinet lines?
Reported per case: status (2 proved, 9 time limit), seconds, gap, the lines found, H - H(truth) with the prices.
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/pair_converge_check.py SECONDS WORKERS OUT.txt
"""
from concurrent.futures import ProcessPoolExecutor
import os
import sys

from ptid.method import search
from ptid.method.search import greedy_union, node_miqp, node_miqp_multi, node_price
from ptid.method.sets import basis, canonical, children
from ptid.runs import main_cases as mc
from ptid.runs.node_study import Simulator, model_of, score

CASES = (("M2p", 81, 1), ("M2p", 83, 0), ("A2p", 83, 1))


def job(args):
    layout, seed, draw, seconds, logdir = args
    f = mc.make_main(layout, seed, draw, "dev")
    n, true = f.n, canonical(f.truth()[0])
    cabinets = [tuple(C) for C in f.root_lines()]
    T0 = [C for C in true if C not in cabinets]
    kids = children(canonical([*basis(n), *T0]), n)[tuple(range(n))]
    model = model_of(Simulator(f).history())[0]
    price = node_price(model, len(kids), .5)*model.N/2
    h = lambda T, k: score(model, canonical(T))-score(model, true)+k*price
    crosses = lambda A, B: bool(set(A) & set(B)) and not (set(A) <= set(B) or set(B) <= set(A))
    what = lambda L: (f"the {len(L)}-meter cabinet line" if L in cabinets else
                      f"a {len(L)}-meter line crossing {[len(C) for C in true if crosses(L, C)]}")
    g = greedy_union(model, T0, kids)
    idx = lambda L: {a for a, k in enumerate(kids) if set(k) <= set(L)}
    single, _, _ = node_miqp(model, T0, kids, seconds, start=idx(g) if g else None)
    log = os.path.join(logdir, f"pair_converge_{layout}_{draw}_s{seed}.log")
    if os.path.exists(log):
        os.remove(log)
    search.LOG = log
    found, _, status, bound = node_miqp_multi(model, T0, kids, seconds, lines=2, gamma=.5, start=[idx(single)])
    search.LOG = None
    c, secs, st, gap = search.SOLVES[-1]
    lines = [tuple(L) for L in found]
    return (f"{layout}_{draw} s{seed}: root of {len(kids)} children; the proved single line {what(single)} "
            f"{h([*T0, single], 1):+.2f}; two-line node MIQP status {st}, {secs:.0f} s, gap {gap}: "
            f"{'; '.join(what(L) for L in lines)}, {h([*T0, *lines], len(lines)):+.2f}; both cabinet lines "
            f"{h([*T0, *cabinets], 2):+.2f}")


if __name__ == "__main__":
    seconds, workers, out = float(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    logdir = os.path.dirname(os.path.abspath(out))
    with ProcessPoolExecutor(workers) as pool, open(out, "a", encoding="utf-8") as fh:
        for res in pool.map(job, [(*c, seconds, logdir) for c in CASES]):
            fh.write(res+"\n")
            fh.flush()
            print(res, flush=True)
