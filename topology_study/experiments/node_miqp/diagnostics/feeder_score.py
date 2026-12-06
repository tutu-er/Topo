"""E15's table: the real-feeder rows (layout F397, the three 1 m bus cables dropped; ptid.runs.feeder_case) scored
against the case's truth (every remaining line, no floor).

Per case and pooled: MAST accuracy first (meters kept / meters), then right paths, meters behind the cabinet lines with
the right path, the two cabinet lines found (the 53-meter 18 m line, the 35-meter 9 m line), F1 and extra lines, and the
proposed arm's certified cabinet lines. The best builder is the one with the most MAST meters kept over all the rows
under the truth: chosen on the truth, so a retrospective oracle. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/feeder_score.py ROWS [ROWS ...]
"""
import sys
from collections import defaultdict

from ptid.method import mast
from ptid.method.sets import laminar
from ptid.runs import main_cases as mc
from ptid.runs.node_study import read_rows

rows = [r for p in sys.argv[1:] for r in read_rows(p) if r["feeder"].get("feeder")]
cases = [(mc.case_of(r["feeder"]), r) for r in rows]


def score(tree, f, truth):
    tree = [tuple(C) for C in tree]
    if not laminar(tree):
        return None
    true = {tuple(sorted(C)) for C in truth}
    got = {tuple(sorted(C)) for C in tree if 1 < len(C) < f.n}
    kept = f.n-mast.metrics(tree, [list(C) for C in truth], f.n)["mast_distance"]
    lines_of = lambda fam, i: frozenset(C for C in fam if i in C)
    right = sum(lines_of(got, i) == lines_of(true, i) for i in range(f.n))
    behind = sorted({i for rl in f.root_lines() for i in rl})
    rb = sum(lines_of(got, i) == lines_of(true, i) for i in behind)
    tp = len(got & true)
    return dict(kept=kept, right=right, rb=rb, nb=len(behind), cab=[tuple(sorted(c)) in got for c in f.root_lines()],
                f1=2*tp/(2*tp+len(got-true)+len(true-got)), extra=len(got-true), n=f.n)


methods = {}
for f, r in cases:
    for a, x in r["arms"].items():
        methods.setdefault(a, {})[f.name] = x["tree"]
    for b, t in r["builder_trees"].items():
        methods.setdefault("builder " + b, {})[f.name] = t
builders = [m for m in methods if m.startswith("builder ")]
best = max(builders, key=lambda m: sum((score(methods[m][f.name], f, f.truth()[0]) or {"kept": 0})["kept"]
                                       for f, _ in cases))
order = [best]+[a for a in ("SB", "X240") if a in methods]+sorted(a for a in methods if a not in (best, "SB", "X240")
                                                                 and not a.startswith("builder "))
name_of = {best: f"best builder ({best.split()[1]}, retrospective)", "X240": "proposed (X240)"}

for label, truth_of in (("the case's truth (3 lines: 53, 35, 13 meters)", lambda f: f.truth()[0]),):
    print(f"\n### {label}\n")
    print("| case | start hour | " + " | ".join(name_of.get(m, m) for m in order) + " |")
    print("| --- | ---: |" + " --- |"*len(order))
    tot = defaultdict(lambda: defaultdict(float))
    for f, r in cases:
        cells = []
        for m in order:
            s = score(methods[m][f.name], f, truth_of(f))
            if s is None:
                cells.append("crossing (abandoned)")
                tot[m]["crossing"] += 1
                continue
            for k in ("kept", "right", "rb", "nb", "f1", "extra", "n"):
                tot[m][k] += s[k]
            tot[m]["cab18"] += s["cab"][0]
            tot[m]["cab9"] += s["cab"][1]
            tot[m]["cases"] += 1
            cert = r["arms"].get(m, {}).get("certified") if not m.startswith("builder ") else None
            found = r["arms"].get(m, {}).get("found") if not m.startswith("builder ") else None
            if cert is not None and found is not None:
                tot[m]["cert"] += sum(cert)
            cells.append(f"MAST {s['kept']}/{s['n']}, path {s['right']}, 18 m {'yes' if s['cab'][0] else 'no'}, "
                         f"9 m {'yes' if s['cab'][1] else 'no'}, F1 {s['f1']:.2f}, x{s['extra']}"
                         + ("" if cert is None else f", cert {sum(cert)}"))
        print(f"| {f.name.replace('main_edp_feeder_', '')} | {f.start} | " + " | ".join(cells) + " |")
    print("\n| method | MAST accuracy | right path | behind cabinets | 18 m line found | 9 m line found | mean F1 | "
          "extra lines | cabinet lines certified |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for m in order:
        t = tot[m]
        c = t["cases"] or 1
        print(f"| {name_of.get(m, m)} | {100*t['kept']/max(t['n'], 1):.1f}% | {100*t['right']/max(t['n'], 1):.1f}% | "
              f"{100*t['rb']/max(t['nb'], 1):.1f}% | {t['cab18']:.0f} of {t['cases']:.0f} | {t['cab9']:.0f} of "
              f"{t['cases']:.0f} | {t['f1']/c:.3f} | {t['extra']:.0f} | "
              + (f"{t['cert']:.0f}" if m != best and m in ("X240",) else "-")
              + (f" ({t['crossing']:.0f} crossing)" if t["crossing"] else "") + " |")
