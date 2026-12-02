"""Per-set accuracy table of rows that hold per-method measures (pool_best_check, builder_decided_check): right path
(all meters, pooled), behind cabinet lines (pooled), cabinet lines found, mean F1, extra lines per case, mean
H - H(true). Sets: A seed 81, A seed 82, M seed 81, M seeds 82-83. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/accuracy_summary.py ROWS [ROWS ...]
"""
import sys
from collections import defaultdict

from ptid.runs import main_cases as mc
from ptid.runs.node_study import read_rows


def set_of(name):
    layout, seed = name.replace("main_edp_dev_", "").split("_")[0], name.split("_s")[-1]
    return f"{'M' if layout.startswith('M') else 'A'} seed {'82-83' if layout.startswith('M') and seed != '81' else seed}"


acc = defaultdict(lambda: defaultdict(lambda: defaultdict(float)))
for path in sys.argv[1:]:
    for r in read_rows(path):
        name = r["feeder"]
        layout, draw = name.replace("main_edp_dev_", "").split("_")[:2]
        f = mc.make_main(layout, int(name.split("_s")[-1]), int(draw), "dev")
        behind = len({i for rl in f.root_lines() for i in rl})
        arms = dict(r.get("arms", {}))
        if "builders" in r:
            arms["best builder + decided"] = r["builders"][r["best"]]
            for k, v in r["builders"].items():
                arms[f"{k} + decided"] = v
        for k, v in arms.items():
            a = acc[set_of(name)][k]
            a["cases"] += 1
            a["n"] += f.n
            a["right"] += v["right"]*f.n
            a["behind_n"] += behind
            a["behind"] += v["behind"]*behind
            a["cab"] += v["cabinets"]
            a["of"] += v["of"]
            a["f1"] += v["f1"]
            a["extra"] += v["extra"]
            a["dH"] += v["dH"]
order = ["best builder", "best builder + decided", "pool best", "B", "L", "D"]
for s in sorted(acc):
    print(f"\n{s}")
    print("| method | cases | right path | behind cabinets | cabinet lines found | F1 | extra lines / case | H - H(true) |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for k in sorted(acc[s], key=lambda k: (order.index(k) if k in order else len(order), k)):
        a = acc[s][k]
        c = a["cases"]
        print(f"| {k} | {c:.0f} | {100*a['right']/a['n']:.1f}% | {100*a['behind']/max(a['behind_n'], 1):.1f}% | "
              f"{a['cab']:.0f} of {a['of']:.0f} | {a['f1']/c:.3f} | {a['extra']/c:.1f} | {a['dH']/c:+.1f} |")
