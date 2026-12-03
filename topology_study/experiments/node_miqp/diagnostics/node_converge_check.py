"""Does the node MIQP converge on the hard cases if it is given time? (the user, 2026-12-03: "expand the time limit of
node MIQP, 240 s may be not enough, more time and wait it to converge, especially for the hard cases")
For each side-by-side case that S got wrong on 8 days (M2p_1 s81; A2p_1, M2p_0, M2p_1 s83), the root node of the truth
less both cabinet lines, where line generation must find the cabinet lines: the node MIQP from the greedy union with a
limit of SECONDS (1 thread), Gurobi's log kept. For M2p_1 s83, whose S tree scores 224 above the truth, also the root of
S's final tree. Reported: status (2 proved, 9 time limit), seconds, gap, the time of the last better incumbent, and the
line found (a cabinet line, or which true lines it crosses) with H - H(truth) in score units (wide-node price in).
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/node_converge_check.py SECONDS WORKERS OUT.txt
"""
from concurrent.futures import ProcessPoolExecutor
import os
import re
import sys
import time

from ptid.method import search
from ptid.method.search import greedy_union, node_miqp, node_price
from ptid.method.sets import basis, canonical, children
from ptid.runs import main_cases as mc
from ptid.runs.node_study import Simulator, model_of, read_rows, score

CASES = (("M2p", 81, 1, "truth"), ("A2p", 83, 1, "truth"), ("M2p", 83, 0, "truth"), ("M2p", 83, 1, "truth"),
         ("M2p", 83, 1, "S"))


def job(args):
    layout, seed, draw, start, seconds, logdir = args
    f = mc.make_main(layout, seed, draw, "dev")
    n, true = f.n, canonical(f.truth()[0])
    cabinets = [tuple(C) for C in f.root_lines()]
    if start == "truth":
        T0 = [C for C in true if C not in cabinets]
    else:
        rows = "experiments/node_miqp/arm_S81_fix.jsonl" if seed == 81 else "experiments/node_miqp/arm_S_SB_82_83.jsonl"
        T0 = next(canonical(tuple(C) for C in r["arms"]["S"]["tree"]) for r in read_rows(rows)
                  if r["feeder"]["name"] == f.name)
    kids = children(canonical([*basis(n), *T0]), n)[tuple(range(n))]
    model = model_of(Simulator(f).history())[0]
    price = node_price(model, len(kids), .5)*model.N/2 if len(kids) > 9 else 0.
    h = lambda T, k: score(model, canonical(T))-score(model, true)+k*price
    crosses = lambda A, B: bool(set(A) & set(B)) and not (set(A) <= set(B) or set(B) <= set(A))
    log = os.path.join(logdir, f"node_converge_{layout}_{draw}_s{seed}_{start}.log")
    if os.path.exists(log):
        os.remove(log)
    search.LOG = log
    g = greedy_union(model, T0, kids)
    t0 = time.time()
    line, _, status = node_miqp(model, T0, kids, seconds,
                                start={a for a, k in enumerate(kids) if g and set(k) <= set(g)} or None)
    wall = time.time()-t0
    c, secs, st, gap = search.SOLVES[-1]
    last = None                         # the time of the last new incumbent in Gurobi's log ('H' or '*' lines)
    for ln in open(log, encoding="utf-8", errors="ignore"):
        if re.match(r"^\s*[H*]\s", ln):
            m = re.search(r"(\d+)s\s*$", ln.strip())
            last = int(m.group(1)) if m else last
    what = ("none" if line is None else f"the {len(line)}-meter cabinet line" if line in cabinets else
            f"a {len(line)}-meter line crossing true lines of {[len(L) for L in true if crosses(line, L)]}")
    greedy = "none" if g is None else f"{h([*T0, g], 1):+.2f}"
    add = [C for C in cabinets if C not in T0]          # meaningful only when no line of the start crosses them
    both = "-" if any(crosses(C, X) for C in add for X in T0) else f"{h([*T0, *add], len(add)):+.2f}"
    return (f"{layout}_{draw} s{seed} from {start}: root of {len(kids)} children; start {h(T0, 0):+.2f}; greedy union "
            f"{greedy}; node MIQP status {st}, {secs:.0f} s (wall {wall:.0f} s), gap {gap}, last better incumbent at "
            f"{last} s: {what}, {h([*T0, line], 1) if line else float('nan'):+.2f}; both cabinet lines {both}")


if __name__ == "__main__":
    seconds, workers, out = float(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    logdir = os.path.dirname(os.path.abspath(out))
    with ProcessPoolExecutor(workers) as pool, open(out, "a", encoding="utf-8") as fh:
        for res in pool.map(job, [(*c, seconds, logdir) for c in CASES]):
            fh.write(res+"\n")
            fh.flush()
            print(res, flush=True)
