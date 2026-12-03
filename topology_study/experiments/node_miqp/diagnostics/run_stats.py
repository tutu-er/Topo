"""E3 (EXPERIMENTS.md): solver and certificate statistics per arm over rows of main_cases run (no new solves).
Per arm: evaluations, minutes (mean, max), stop reasons, node MIQP solves per evaluation, passes and lines added per
evaluation (rows from 2026-12-02 on), cabinet lines found and certified, wrong certificates (certified lines that are
not true: the extra lines over half the meters that the certificate decided), and the certificate gaps where stored.
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/run_stats.py ROWS [ROWS ...]
"""
from collections import Counter, defaultdict
import statistics
import sys

from ptid.runs.node_study import read_rows

by = defaultdict(list)
for path in sys.argv[1:]:
    for r in read_rows(path):
        for a, x in r["arms"].items():
            by[a].append(x)

print("| arm | evaluations | minutes (mean / max) | stops | node MIQP solves per evaluation | passes per evaluation | "
      "lines added per evaluation | cabinet lines found / certified | wrong certificates |")
print("| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |")
for a in sorted(by):
    xs = by[a]
    mins = [x.get("seconds", 0)/60 for x in xs]
    stops = Counter("stable" if str(x.get("stop", "")).startswith("stable") else str(x.get("stop", "")) for x in xs)
    miqp = [x.get("wide_searches", {}).get("miqp", 0) for x in xs]
    passes = [len(x["passes"]) for x in xs if "passes" in x]
    added = [sum(len(p["added"]) for p in x["passes"]) for x in xs if "passes" in x]
    found = sum(sum(x.get("found", [])) for x in xs)
    cabs = sum(len(x.get("found", [])) for x in xs)
    cert = sum(sum(x.get("certified") or []) for x in xs)
    wrong = sum(x.get("extra_decided") or 0 for x in xs)
    mean = lambda v: f"{statistics.mean(v):.1f}" if v else "-"
    print(f"| {a} | {len(xs)} | {statistics.mean(mins):.0f} / {max(mins):.0f} | "
          + ", ".join(f"{k} {v}" for k, v in stops.most_common()) + f" | {mean(miqp)} | {mean(passes)} | {mean(added)} | "
          f"{found} / {cert if any('certified' in x for x in xs) else '-'} of {cabs} | "
          f"{wrong if any('extra_decided' in x for x in xs) else '-'} |")

gaps = [(a, g) for a, xs in by.items() for x in xs for g in (x.get("cert_gaps") or []) if g]
if gaps:
    print("\nCertificate gaps (score units) of the found cabinet lines, and how many would be certified at each m:")
    print("| arm | lines | m = 2.3 | m = 4.6 | m = 6.9 | median node gap | median one-meter gap |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: |")
    for a in sorted({a for a, _ in gaps}):
        G = [g for b, g in gaps if b == a]
        at = lambda m: sum(g["node"] >= m and g["meter"] >= m for g in G)
        print(f"| {a} | {len(G)} | {at(2.3)} | {at(4.6)} | {at(6.9)} | {statistics.median(g['node'] for g in G):.1f} | "
              f"{statistics.median(g['meter'] for g in G):.1f} |")
