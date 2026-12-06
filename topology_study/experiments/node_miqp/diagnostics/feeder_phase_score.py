"""E15: the real-feeder rows by phase. (1) The phase make-up of the true lines and of the proposed arm's lines (one
phase or mixed). (2) MAST and lines against the per-phase truth: each true line cut to one phase's meters (kept with 2
or more), plus each phase's meters as a group (three-phase meters count as a fourth "phase"). Run from topology_study:
    python -B experiments/node_miqp/diagnostics/feeder_phase_score.py ROWS [ROWS ...]
"""
import sys, collections
from ptid.runs import main_cases as mc
from ptid.runs.node_study import read_rows
for path in sys.argv[1:]:
  for r in read_rows(path):
    f = mc.case_of(r["feeder"])
    ph = [p[0] if len(p) == 1 else 3 for p in f.dataset_phases()]
    true = {tuple(sorted(C)) for C in f.truth()[0]}
    got = {tuple(sorted(C)) for C in r["arms"]["X240"]["tree"] if 1 < len(C) < f.n}
    kind = lambda C: "one phase" if len({ph[i] for i in C}) == 1 else "mixed"
    c = collections.Counter((C in true, kind(C)) for C in got)
    t = collections.Counter(kind(C) for C in true)
    print(f.name, "truth:", dict(t), " X240 lines (true?, phases):", dict(c))
from ptid.method import mast
from ptid.method.sets import canonical
print("\nagainst the per-phase truth (each true line cut to one phase's meters, 2 or more kept; plus each phase as a group)")
for path in sys.argv[1:]:
  for r in read_rows(path):
    f = mc.case_of(r["feeder"])
    ph = [p[0] if len(p) == 1 else 3 for p in f.dataset_phases()]
    fam = set()
    for C in f.truth()[0]:
        for a in set(ph):
            D = tuple(sorted(i for i in C if ph[i] == a))
            if len(D) >= 2: fam.add(D)
    for a in set(ph):
        fam.add(tuple(i for i in range(f.n) if ph[i] == a))
    fam = [list(C) for C in fam if len(C) < f.n]
    out = [f.name]
    for arm, tree in (("SB", r["arms"]["SB"]["tree"]), ("X240", r["arms"]["X240"]["tree"])) + tuple(("b_"+k, t) for k, t in r["builder_trees"].items() if k == "rnj"):
        got = {tuple(sorted(C)) for C in tree if 1 < len(C) < f.n}
        tr = {tuple(sorted(C)) for C in fam}
        kept = f.n - mast.metrics([list(C) for C in tree], fam, f.n)["mast_distance"]
        out.append(f"{arm}: MAST {kept}/{f.n}, lines {len(got & tr)}/{len(tr)} true, {len(got - tr)} extra")
    print(" | ".join(out))
