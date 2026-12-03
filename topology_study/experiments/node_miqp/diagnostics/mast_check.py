"""The root-preserving MAST distance on M2p_0 s83's trap (the probing day's start after 8 passive days, trap test): the
DP's distance and deletion set, the exhaustive check (every deletion set of size 0, 1 and 2), and the right-path count
for comparison. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/mast_check.py
"""
from dataclasses import replace
from itertools import combinations
import json
import time

from ptid.method import mast
from ptid.method.sets import canonical
from ptid.runs import main_cases as mc

NAME = "main_edp_dev_M2p_0_n74_s83"
r = next(json.loads(x) for x in open("experiments/node_miqp/trap_ladder9.jsonl") if json.loads(x)["feeder"] == NAME)
_, _, _, layout, draw, _, seed = NAME.split("_")
f = replace(mc.make_main(layout, int(seed[1:]), int(draw), "dev"), hours=216)
trap, true, n = canonical(tuple(C) for C in r["splits"]["1"]["start"]["tree"]), f.truth()[0], f.n
t0 = time.perf_counter()
out = mc.mast_metrics(trap, f)
print(f"DP ({time.perf_counter()-t0:.2f} s): {out}")
print(f"right paths {mc.right_paths(trap, f)[0]}/{n}")
for k in range(3):
    ok = [M for M in combinations(range(n), k)
          if mast.restriction(trap, n, set(range(n))-set(M)) == mast.restriction(true, n, set(range(n))-set(M))]
    print(f"exhaustive: {len(ok)} deletion sets of size {k} make the two agree" + (f": {ok}" if ok else ""))
    if ok:
        break
