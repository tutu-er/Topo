"""The table of weight_parts.py's replays: per KEEP and case, MAST accuracy (meters kept) of the day's tree against
8 + 0 (Algorithm 1's tree on 8 passive days, `proposed`), the false lines of the day's tree and of its working tree at
the end, the spend, and the share of the day's weight on questions where the leader is wrong (when logged).
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/weight_parts_table.py OUT_<keep>.jsonl [...]
"""
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ladder_accuracy import feeder_of, score               # noqa: E402
from ptid.runs.node_study import truth                     # noqa: E402

NAMES = {"all": "default (all parts)", "none": "equal weights 1 (A2-W)", "n": "equal weights 1/n", "phalf": "2 p_R, p_R = 1/(1 + e^(g/2))", "phipi+n+mdelta": "without 2 p_R",
         "p+n+mdelta": "without phi_R - pi_R", "p+phipi+mdelta": "without 1/n (every weight times n)",
         "p+phipi+n": "without m/delta_R"}

print("| w_R | case | MAST accuracy, meters kept (8 + 0) | false lines at the end (meters) | false lines in the "
      "working tree at the end | CNY | kWh | homes | hours with an order |")
print("| --- | --- | ---: | --- | --- | ---: | ---: | ---: | ---: |")
for fn in sys.argv[1:]:
    keep = Path(fn).stem.split("_", 2)[-1]
    label = NAMES.get(keep, keep)
    for line in open(fn):
        r = json.loads(line)
        f = feeder_of(r["feeder"])
        d = r["splits"]["1"]["days"][0]
        T = {tuple(sorted(C)) for C in truth(f)[0]}
        lead = {tuple(sorted(C)) for C in d["targets"]["lead_tree"]}
        s, s0 = score(f, d), score(f, r["proposed"])
        false = sorted(len(C) for C in {tuple(sorted(C)) for C in d["tree"]}-T)
        print(f"| {label} | {r['feeder'].replace('main_edp_dev_', '')} | {s['mast']} of {f.n} "
              f"({s0['mast']}) | {false or '-'} | {sorted(len(C) for C in lead-T) or '-'} | {d['cost']:.0f} | "
              f"{d['kwh']:.0f} | {d['homes']} | {sum(bool(h.get('order')) for h in d['hourly'])} |")
