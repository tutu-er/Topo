"""All comparisons of the study of V on one page, and whether their records are complete.

    python -B summary.py RUNS OUTDIR rec_GROUP.json...        writes OUTDIR/SUMMARY.md and figdata/SUMMARY_*.csv; paper/scripts and evidence/ on the path

Complete means, for each group: every registered job (validation/settings.py, `registered`) is in the finished group, has a record, and every tree with an error has its score against the true tree on its own readings. A group that has not passed is named as not finished, and its settings are left out.
Any other gap is an error: nothing is written."""
import json
import sys
from pathlib import Path
from statistics import median

import eff_read as E
import hours
from eff_read import RULES, settings, text
from validation.values import point

SEEDS = range(81, 87)
CELLS = [(5, V) for V in E.GRID if V]+[(4, 20000.), (4, 5000.)]
MATCHED = [(5, 20000.), (5, 5000.), (5, 1250.), (5, 312.5), (4, 20000.), (4, 5000.)]


def complete(runs, files, read):
    """[(group, registered jobs, there, with a record, trees with an error, of them with a score, state)]; raises when a finished group has a gap."""
    rec = {Path(f).stem[4:]: json.load(open(f, encoding="utf-8"))["records"] for f in files}
    if len(rec) != len(files):
        raise settings.Refused("one group's records are given twice")
    out = []
    for g in settings.EFFECT:
        want, D = set(settings.registered(g)), Path(runs)/"PIPE"/g
        if not (D/"PASSED").exists():
            out.append([g, len(want), "-", "-", "-", "-", "not finished"])
            continue
        if g not in rec:
            raise settings.Refused(f"{g} has passed, but its records are not given")
        x, there, names, scored = 4 if g.startswith("EFD") else 5, {p.parent.name for p in (D/"jobs").glob("*/done.json")}, set(), 0
        wrong = [r for r in rec[g] if not r["exact"]]
        for r in rec[g]:
            c, V = "_".join(r["case"].split("_")[i] for i in (3, 4, 6)), None
            if r["point"] == f"{x}+0":
                names.add(f"start_{c}")
            elif r["method"] == "NOORD":
                names.add(f"NOORD_{c}")
            else:
                V, = [v for v, number in settings.EFFECT[g]["value"].items() if point(x, number) == r["point"]]
                names.add(f"{r['method']}{r.get('rep', 1) if r['method'] in RULES else ''}_{V}_{c}")
            scored += not r["exact"] and r["point"] != f"{x}+0" and (x, r["case"], f"{r['method']}{r.get('rep', 1) if r['method'] in RULES else ''}{'' if V is None else '_'+V}_{c}") in read.less
        days = [r for r in wrong if r["point"] != f"{x}+0"]
        if not want == there == names or len(rec[g]) != len(want) or scored != len(days):
            raise settings.Refused(f"{g}: {len(want)} registered, {len(there)} there, {len(rec[g])} records of {len(names)} jobs, {len(days)} days with an error and {scored} scores; missing {sorted((want-there) | (want-names))[:3]}")
        out.append([g, len(want), len(there), len(rec[g]), len(days), scored, "complete"])
    return out


def quantile(a, q):
    a = sorted(a)
    i = q*(len(a)-1)
    return a[int(i)]+(i-int(i))*(a[min(int(i)+1, len(a)-1)]-a[int(i)])


def build(r, state):
    """The four tables from the reader's records."""
    L = r.L
    r.table("Are the records complete?", ["group", "registered jobs", "in the finished group", "with a record", "days whose tree has an error", "of them scored against the true tree", "state"], state, "complete")
    have = lambda x, V, m: V == 0 and (x == 5 or any(s[0].startswith("EFDa") and s[-1] == "complete" for s in state)) or any(q["point"] == point(x, V) and q["method"] == m for q in r.R if V)
    full = lambda x, V, m: have(x, V, m) and len(r.L.pick(r.R, point(x, V) if V else f"{x}+1", m if V else "NOORD", "M", r.seeds)) == 8*len(r.seeds)
    rows, pairs, match, solver = [], [], [], []
    for x, V in [(5, 0.), *CELLS[:-2], (4, 0.), *CELLS[-2:]]:
        for m in ("NOORD",) if V == 0 else ("PROP", *RULES):
            if not full(x, V, m):
                continue
            X = r.at(V, x, m)
            t, a, e = L.total(X), L.interval(X), hours.solver([h for z in r.H[x, m, V] for h in z["hours"]]) if m == "PROP" else None
            name = f"{x} + 1, {'NOORD' if V == 0 else f'V = {text(V)}, {m}'}"
            rows.append([name, sum(len(y["all"]) for y in X.values()), f"{a[0]:.2f} [{a[1]:.2f}, {a[2]:.2f}]", f"{t['n']-t['kept']:.1f}", f"{t['path']:.1f}", f"{t['behind']:.1f}", f"{t['F1']:.3f}", f"{t['cab']:.1f}", f"{t['certified']:.1f} / {t['false_cert']:.1f}", f"{t['exact']:.1f}", f"{t['settled']/t['N']:.0f}"])
            S = [q.get("solver") or {} for y in X.values() for q in y["all"]]
            k, none = sum(s.get("stopped", 0) for s in S), sum(s.get("unknown_gap", 0) for s in S)
            most = max((s["max_gap"] for s in S if s.get("stopped", 0) > s.get("unknown_gap", 0)), default=None)
            solver.append([name, sum(s.get("miqps", 0) for s in S), k, none, "-" if most is None else f"{most:.2f}", *(["-"]*5 if not e or not e["problems"] else [e["problems"], f"{100*e['proved']/e['problems']:.0f}", len(e["known"]), f"{100*median(e['known']):.0f}" if e["known"] else "-", e["unknown"]])])
    for x, V in [*CELLS[:-2], *CELLS[-2:]]:
        if not full(x, V, "PROP"):
            continue
        P = r.at(V, x)
        own = r.own(P, V, x)
        for m in ("NOORD", *RULES):
            if not full(x, 0. if m == "NOORD" else V, m):
                continue
            B = r.at(0., x) if m == "NOORD" else r.paired(V, x, m)
            o = r.own(B, 0., x) if m == "NOORD" else r.own(B, V, x, m)
            F = r.found(B, o)
            pairs.append([f"{x} + 1, V = {text(V)}: PROP less {m}", r.ci(L.pair(P, B)), r.ci(L.pair(P, B, "right")), r.fewer(P, B), r.counts(P, B)[1], r.ci(L.pair({c: P[c] for c in F}, F)), f"{sum(v > 0 for v in o.values())} / {sum(v > 0 for v in own.values())}"])
            if m in RULES:
                days, mean = E.ratios(P, B)
                d, c = [v for q in days.values() for v in q], list(mean.values())
                match.append([f"{x} + 1, V = {text(V)}, {m}", len(d), *(f"{quantile(d, q):.3f}" for q in (0, .05, .25, .5, .75, .95, 1)), sum(v < .95 for v in d), "met" if median(d) >= .95 else "NOT met", f"{min(c):.3f}", f"{median(c):.3f}", f"{max(c):.3f}", f"{sum(v < .95 for v in c)} of {len(c)}", 8*len(r.seeds)-len(c)])
    r.table("Accuracy, certificates and settled money", ["setting", "days", "MAST, % [95%]", "misplaced customers", "complete paths, %", "behind cabinets, %", "F1", "cabinet lines found, of 60", "certified: correct / wrong", "trees without error, of 48", "settled, CNY a day"], rows, "accuracy")
    r.table("Paired differences over the cases [95%] better/worse/equal", ["pair", "MAST, points", "complete paths, points", "fewer misplaced with PROP, %", "cabinet lines certified correctly", "MAST without the other's days whose search missed the true tree", "days with a missed tree: the other / PROP"], pairs, "pairs")
    r.table("How well the spending matches: a rule's settled money over PROP's", ["setting", "days with a ratio", "lowest day", "5%", "25%", "median", "75%", "95%", "highest day", "days below 0.95", "registered limit (median of the days at least 0.95)", "lowest case", "median case", "highest case", "cases below 0.95", "cases without spending"], match, "match")
    r.table("How the solver ended", ["setting", "tree problems", "of them stopped", "of these with an unknown gap", "largest known gap, H", "order problems", "proved within 1%, %", "stopped with a known gap", "median known gap, %", "stopped with an unknown gap"], solver, "solver")


def main(runs, out, *files):
    r = E.Read(runs, files, SEEDS)
    state = complete(runs, files, r)
    build(r, state)
    r.write(out, "SUMMARY", "# Probing effectiveness and spending: all comparisons on one page\n\nMade by summary.py from the stored days. 48 microgrid cases (seeds 81 to 86), 2,988 customers. RAND-H is the mean of its five repetitions in each case. Development cases; the text and the limits are in the reports.")
    print(*(f"{s[0]}: {s[-1]}" for s in state), sep=", ")


if __name__ == "__main__":
    main(*sys.argv[1:])
