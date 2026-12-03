"""The repair candidate for M2p_1's trap (m2p1_check.txt): a second start from the bottom lines of S's tree (the lines
that hold no other line), S's passes again, then the end steps; the lower H is kept. On 8 days S's tree scores 0.32 above
the truth and 5.22 above the tree S finds on 7 days (70 of 74 right): a 32-meter line crossing both cabinet lines
blocks them (compatibility lemma), and no single-line move takes it out. The bottom lines are the small lines, which
the builders find well; the second start leaves every upper line to the node MIQP.
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/m2p1_rebuild_check.py
"""
import time

from ptid.method.identify import passes
from ptid.method.sets import canonical, lines_of
from ptid.runs import main_cases as mc
from ptid.runs.node_probe2 import decided, finish
from ptid.runs.node_study import Simulator, model_of, read_rows, score

f = mc.make_main("M2p", 81, 1, "dev")
n, true = f.n, canonical(f.truth()[0])
cabinets = [tuple(C) for C in f.root_lines()]
S = next(canonical(tuple(C) for C in r["arms"]["S"]["tree"]) for r in read_rows("experiments/node_miqp/arm_S81_fix.jsonl")
         if r["feeder"]["name"] == "main_edp_dev_M2p_1_n74_s81")
model = model_of(Simulator(f).history())[0]
h0 = score(model, true)


def show(label, T):
    T = canonical(T)
    right, _ = mc.right_paths(T, f)
    print(f"{label}: H - H(truth) {score(model, T)-h0:+.2f}; right paths {right}/{n}; cabinet lines "
          f"{sum(C in set(T) for C in cabinets)}/2; {len(set(T)-set(true))} extra, {len(set(true)-set(T))} missing; "
          f"{len(T)} lines", flush=True)


bottom = [C for C in S if not any(set(D) < set(C) for D in S)]
show("S (8 days)", S)
show("its bottom lines", bottom)
st = mc.arm_settings(mc.limits("mid"))["S"]
t0 = time.time()
lines, _, rounds, stop = passes(model, lines_of(bottom, n), lines_of(bottom, n), st, say=lambda s: print(s, flush=True))
show(f"passes from the bottom lines ({len(rounds)}, {stop}, {time.time()-t0:.0f} s)", lines)
lines = finish(model, lines, 60.)[0]
show("root swap and polish", lines)
lines, pruned = mc.prune(model, lines)
lines, undecided = decided(model, lines)
show(f"prune ({len(pruned)}) and the decided step ({len(undecided)})", lines)
