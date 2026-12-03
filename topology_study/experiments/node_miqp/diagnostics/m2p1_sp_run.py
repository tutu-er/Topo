"""Arm SP (S with two sibling lines per node MIQP in line generation, Settings.node_pairs) on one main case, end to
end as main_cases.run does it, against arm S's stored row (arm_S81_fix.jsonl).
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/m2p1_sp_run.py LAYOUT DRAW OUT.jsonl     (default M2p 1)
"""
import sys

from ptid.runs import main_cases as mc
from ptid.runs.node_study import read_rows, write_row

layout, draw = (sys.argv[1], int(sys.argv[2])) if len(sys.argv) > 2 else ("M2p", 1)
out = sys.argv[3] if len(sys.argv) > 3 else "experiments/node_miqp/diagnostics/m2p1_sp_run.jsonl"
f = mc.make_main(layout, 81, draw, "dev")
mc.probe_settings((12, 2000, 30000, 20000), ())
row = mc.one(f, "mid", 60., ("SP",))
write_row(out, row)
old = next((r for r in read_rows("experiments/node_miqp/arm_S81_fix.jsonl") if r["feeder"]["name"] == f.name), None)
for name, arm in (("S (stored)", old and old["arms"]["S"]), ("SP", row["arms"]["SP"])):
    if arm:
        right, n = mc.right_paths(arm["tree"], f)
        print(f"{f.name} {name}: right paths {right}/{n}, cabinet lines {sum(arm['found'])}/{len(arm['found'])}, "
              f"certified {sum(arm.get('certified') or [])}, extra {len(arm['extra'])}, F1 {arm['f1']:.3f}, "
              f"{arm['seconds']/60:.0f} min, stop: {arm['stop']}", flush=True)
