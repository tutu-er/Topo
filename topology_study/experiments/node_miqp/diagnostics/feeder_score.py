"""E15's tables: the real-feeder rows (ptid.runs.feeder_case: F397, F34, F95, F83, FIEEE) scored against each case's
truth (every line of the derived tree, no floor), one table per layout.

Per case and pooled: MAST accuracy first (meters kept / meters), then right paths, meters behind the junction (root)
lines with the right path, the junction lines found (F397's: the 53-meter 18 m line and the 35-meter 9 m line), F1 and
extra lines, and the proposed arm's certified lines. The best builder is chosen per layout: the one with the most MAST
meters kept over the layout's rows under the truth (chosen on the truth, so a retrospective oracle; until 2026-12-06
one builder over all rows, which FIEEE decided). Each layout also gets every builder's MAST accuracy, F1 and extra
lines, and the end a pooled table (each layout's best builder). Run from topology_study:
    python -B experiments/node_miqp/diagnostics/feeder_score.py ROWS [ROWS ...] [--layouts F397,F34,...]
"""
import sys
from collections import defaultdict

from ptid.method import mast
from ptid.method.sets import laminar
from ptid.runs import main_cases as mc
from ptid.runs.node_study import read_rows

args = [a for a in sys.argv[1:] if not a.startswith("--layouts")]
keep = next((a.split("=", 1)[1].split(",") for a in sys.argv[1:] if a.startswith("--layouts=")), None)
rows = [r for p in args for r in read_rows(p) if r["feeder"].get("feeder")]
cases = [(mc.case_of(r["feeder"]), r) for r in rows]
cases = [(f, r) for f, r in cases if keep is None or f.label.split("_")[2] in keep]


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
builders = sorted(m for m in methods if m.startswith("builder "))
truth_of = lambda f: f.truth()[0]
kept_of = lambda m, sub: sum((score(methods[m][f.name], f, truth_of(f)) or {"kept": 0})["kept"] for f, _ in sub)
pooled = defaultdict(lambda: defaultdict(float))
for layout in sorted({f.label.split("_")[2] for f, _ in cases}):
    sub = [(f, r) for f, r in cases if f.label.split("_")[2] == layout]
    best = max(builders, key=lambda m: kept_of(m, sub))
    order = [best]+[a for a in ("SB", "X240") if a in methods]+sorted(a for a in methods if a not in (best, "SB", "X240")
                                                                     and not a.startswith("builder "))
    name_of = {best: f"best builder ({best.split()[1]}, retrospective)", "X240": "proposed (X240)"}
    sizes = sorted((len(C) for C in truth_of(sub[0][0])), reverse=True)
    print(f"\n### {layout}: the case's truth ({len(sizes)} lines: {', '.join(map(str, sizes[:12]))}"
          f"{', ...' if len(sizes) > 12 else ''} meters)\n")
    print("| case | start hour | " + " | ".join(name_of.get(m, m) for m in order) + " |")
    print("| --- | ---: |" + " --- |"*len(order))
    tot = defaultdict(lambda: defaultdict(float))
    for f, r in sub:
        cells = []
        for m in order:
            s = score(methods[m][f.name], f, truth_of(f))
            if s is None:
                cells.append("crossing (abandoned)")
                tot[m]["crossing"] += 1
                continue
            for k in ("kept", "right", "rb", "nb", "f1", "extra", "n"):
                tot[m][k] += s[k]
            tot[m]["cab"] += sum(s["cab"])
            tot[m]["ncab"] += len(s["cab"])
            tot[m]["cases"] += 1
            cert = r["arms"].get(m, {}).get("certified") if not m.startswith("builder ") else None
            found = r["arms"].get(m, {}).get("found") if not m.startswith("builder ") else None
            if cert is not None and found is not None:
                tot[m]["cert"] += sum(cert)
            cells.append(f"MAST {s['kept']}/{s['n']}, path {s['right']}, junction lines {sum(s['cab'])}/{len(s['cab'])}, "
                         f"F1 {s['f1']:.2f}, x{s['extra']}"
                         + ("" if cert is None else f", cert {sum(cert)}"))
        print(f"| {f.name.replace('main_edp_feeder_', '')} | {f.start} | " + " | ".join(cells) + " |")
    print("\n| method | MAST accuracy | right path | behind junction lines | junction lines found | mean F1 | "
          "extra lines | lines certified |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for m in order:
        t = tot[m]
        c = t["cases"] or 1
        print(f"| {name_of.get(m, m)} | {100*t['kept']/max(t['n'], 1):.1f}% | {100*t['right']/max(t['n'], 1):.1f}% | "
              f"{100*t['rb']/max(t['nb'], 1):.1f}% | {t['cab']:.0f} of {t['ncab']:.0f} | "
              f"{t['f1']/c:.3f} | {t['extra']:.0f} | "
              + (f"{t['cert']:.0f}" if m != best and m in ("X240",) else "-")
              + (f" ({t['crossing']:.0f} crossing)" if t["crossing"] else "") + " |")
        key = "best builder (each layout's, retrospective)" if m == best else name_of.get(m, m)
        for k in ("kept", "right", "rb", "nb", "f1", "extra", "n", "cab", "ncab", "cases", "cert", "crossing"):
            pooled[key][k] += t[k]
    print(f"\n{layout}, every builder (MAST accuracy; mean F1; extra lines):",
          "; ".join(f"{m.split()[1]} {100*kept_of(m, sub)/sum(f.n for f, _ in sub):.1f}%, "
                    f"{sum((score(methods[m][f.name], f, truth_of(f)) or {'f1': 0})['f1'] for f, _ in sub)/len(sub):.2f}, "
                    f"x{sum((score(methods[m][f.name], f, truth_of(f)) or {'extra': 0})['extra'] for f, _ in sub)}"
                    for m in sorted(builders, key=lambda m: -kept_of(m, sub))))

print(f"\n### Pooled over {len({f.label.split('_')[2] for f, _ in cases})} layouts, {len(cases)} cases\n")
print("| method | MAST accuracy | right path | behind junction lines | junction lines found | mean F1 | extra lines | "
      "lines certified |")
print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
for m, t in pooled.items():
    c = t["cases"] or 1
    print(f"| {m} | {100*t['kept']/max(t['n'], 1):.1f}% | {100*t['right']/max(t['n'], 1):.1f}% | "
          f"{100*t['rb']/max(t['nb'], 1):.1f}% | {t['cab']:.0f} of {t['ncab']:.0f} | {t['f1']/c:.3f} | {t['extra']:.0f} | "
          + (f"{t['cert']:.0f}" if m == "proposed (X240)" else "-") + " |")
