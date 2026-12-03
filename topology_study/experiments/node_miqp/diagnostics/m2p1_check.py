"""M2p_1 on seed 81 (74 meters, cabinet lines of 31 and 22 meters): every arm ends at 21 of 74 right paths on 8 days
(S: 0 of 2 cabinet lines, 3 extra lines), while S on 7 passive days gets 70 of 74. Where does the search go wrong?
  1. H (half-BIC units, relative to the truth) of the truth and of the arms' final trees, on 8 days and on 7; right
     paths; each tree's lines beyond the truth, the true lines it lacks, and which of its lines cross a true line;
  2. the two-edit moves the compatibility lemma points to: for each true cabinet line missing from S's tree, take out
     the lines that cross it, add it, and polish;
  3. S's passes and end steps started from the truth: does the search leave the truth, and to where?
  4. the evidence by day: H(tree) - H(truth) on the first k days, k = 1..8.
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/m2p1_check.py
"""
import time

from ptid.method.identify import passes
from ptid.method.sets import canonical, lines_of
from ptid.runs import main_cases as mc
from ptid.runs.node_probe2 import decided, finish, polish
from ptid.runs.node_study import Simulator, model_of, read_rows, score

ROWS = "experiments/node_miqp/"
f = mc.make_main("M2p", 81, 1, "dev")
n = f.n
true = canonical(f.truth()[0])
cabinets = [tuple(C) for C in f.root_lines()]
name = "main_edp_dev_M2p_1_n74_s81"


def tree_of(path, arm):
    for r in read_rows(ROWS+path):
        if r["feeder"]["name"] == name and arm in r["arms"]:
            return canonical(tuple(C) for C in r["arms"][arm]["tree"])


def start_of(path, variant):
    for r in read_rows(ROWS+path):
        if r["case"] == name and r["variant"] == variant:
            return canonical(tuple(C) for C in r["ladder"]["start"]["tree"])


trees = {"truth": true, "S": tree_of("arm_S81_fix.jsonl", "S"), "S2": tree_of("arm_S2_81_fix.jsonl", "S2"),
         "D": tree_of("ablation81_M.jsonl", "D"), "B": tree_of("ablation81_M.jsonl", "B"),
         "S, 7 days": start_of("m2p_7p1_fix.jsonl", "S")}
crosses = lambda A, B: bool(set(A) & set(B)) and not (set(A) <= set(B) or set(B) <= set(A))
sim = Simulator(f)
data8, data7 = sim.history(), Simulator(f).hours(0, f.hours-24)
m8, m7 = model_of(data8)[0], model_of(data7)[0]
h8, h7 = score(m8, true), score(m7, true)
print(f"M2p_1: {n} meters, cabinet lines of {[len(C) for C in cabinets]} meters, {len(true)} true lines", flush=True)


def describe(label, T, model=m8, h0=h8):
    right, _ = mc.right_paths(T, f)
    extra, missing = sorted(set(T)-set(true), key=len), sorted(set(true)-set(T), key=len)
    print(f"\n{label}: H - H(truth) {score(model, T)-h0:+.2f}; right paths {right}/{n}; "
          f"cabinet lines {sum(C in set(T) for C in cabinets)}/2; {len(extra)} extra, {len(missing)} missing", flush=True)
    for C in extra:
        cut = [len(L) for L in true if crosses(C, L)]
        print(f"   extra {len(C)}-meter line {C if len(C) <= 12 else str(C[:12])[:-1]+', ...)'}"
              f"{'; crosses true lines of ' + str(cut) + ' meters' if cut else ''}", flush=True)
    for C in missing:
        print(f"   missing {len(C)}-meter line{' (cabinet)' if C in cabinets else ''}"
              f"{'; crossed by ' + str(sum(crosses(C, X) for X in T)) + ' of its lines' if any(crosses(C, X) for X in T) else ''}",
              flush=True)


print("\n== 1. the trees on 8 days (and H on 7 days) ==", flush=True)
for label, T in trees.items():
    if T is None:
        print(f"{label}: no row", flush=True)
        continue
    describe(label, T)
    print(f"   on 7 days: H - H(truth) {score(m7, T)-h7:+.2f}", flush=True)

print("\n== 2. two-edit moves from S's tree ==", flush=True)
S = trees["S"]
for C in cabinets:
    if C in set(S):
        continue
    out = [X for X in S if crosses(C, X)]
    T = canonical([X for X in S if X not in out]+[C])
    describe(f"S - {len(out)} crossing lines + the {len(C)}-meter cabinet line", T)
    T2, moves = polish(m8, T, n)
    describe(f"   ... then polished ({len(moves)} moves)", canonical(T2))
both = canonical([X for X in S if not any(crosses(C, X) for C in cabinets)]+list(cabinets))
describe("S - every line crossing a cabinet line + both cabinet lines", both)
describe("   ... then polished", canonical(polish(m8, both, n)[0]))

print("\n== 3. S's passes and end steps from the truth ==", flush=True)
st = mc.arm_settings(mc.limits("mid"))["S"]
t0 = time.time()
lines, _, rounds, stop = passes(m8, lines_of(true, n), lines_of(true, n), st, say=lambda s: print(s, flush=True))
describe(f"after the passes ({len(rounds)}, {stop}, {time.time()-t0:.0f} s)", canonical(lines))
lines = finish(m8, lines, 60.)[0]
describe("after the root swap and polish", canonical(lines))
lines, pruned = mc.prune(m8, lines)
lines, undecided = decided(m8, lines)
describe(f"after prune ({len(pruned)}) and the decided step ({len(undecided)})", canonical(lines))

print("\n== 4. evidence by day: H(tree) - H(truth) on the first k days ==", flush=True)
labels = [k for k, T in trees.items() if T is not None and k != "truth"]
print("| days | " + " | ".join(labels) + " |", flush=True)
for k in range(1, f.hours//24+1):
    m = model_of(Simulator(f).hours(0, 24*k))[0]
    h = score(m, true)
    print(f"| {k} | " + " | ".join(f"{score(m, trees[x])-h:+.2f}" for x in labels) + " |", flush=True)
