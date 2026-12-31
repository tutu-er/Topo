"""The evidence for PROP in one place: EVIDENCE.md (by research question), the same tables as CSV, and INVENTORY.csv (where every result comes from). Stored results only.

    python -B evidence.py make RUNS OUT        everything written into the folder OUT; RUNS is the run archive with RUNS/EVID/{adopted,ends,support}.json
                                               needs numpy, ../../../paper/scripts (lib.py), ../screened_feeders and ../certificates; no case code
How the kept readings are made and compared: run.sh.

Four statements, never mixed: accuracy (MAST), structure (paths and lines), support (what the readings say for a true line; needs the truth), certificates (what the method itself claims)."""

import csv
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[2]/"paper/scripts"), str(HERE.parent/"screened_feeders"), str(HERE.parent/"certificates")]
import certificates as K  # noqa: E402
import lib as L  # noqa: E402
import sf_read as SR  # noqa: E402
import stored  # noqa: E402

load = lambda p: json.loads(Path(p).read_text(encoding="utf-8"))
acc, mean = SR.acc, SR.mean
NAME = {"RNJ-t": "RNJ (tuned)", "RG-t": "RG (tuned)", "best builder": "best of nine builders (chosen with the truth)", "PROP-votes": "PROP without votes", "PROP-swaps": "PROP without swaps", "PROP-price": "PROP without the width price",
        "PROP-price-reselect": "PROP without the width price and re-selection", "PROP-nodeMIQP": "PROP without the search of wide nodes", "PROP-greedy": "greedy union search in place of the node MIQP"}
HEAD = ["data and method", "trees", "MAST accuracy, %", "customers misplaced", "complete paths, %", "behind junctions, %", "F1", "junction lines found", "false lines", "certified: correct / wrong", "PROP less this row, points [95%]", "better / worse / equal"]


def md(head, rows, left=1):
    return ["| "+" | ".join(head)+" |", "|"+"---|"*left+"---:|"*(len(head)-left), *("| "+" | ".join(map(str, r))+" |" for r in rows), ""]


def cert(X):
    """Correct / wrong over every stored tree of X (each repetition by itself)."""
    return K.cell([dict(certified=r.get("certified"), false_cert=r.get("false_cert"), untested=r.get("cert_untested")) for x in X.values() for r in x["all"]])


def row(label, X, ref=None):
    t = L.total(X)
    n = sum(x["reps"] for x in X.values())
    d = L.pair(ref, X) if ref else None
    f = lambda v: f"{v:.0f}" if abs(v-round(v)) < 1e-9 else f"{v:.1f}"
    return [label, n, f"{t['mast']:.2f}", f"{f(t['n']-t['kept'])} of {t['n']:.0f}", f"{t['path']:.1f}", f"{t['behind']:.1f}", f"{t['F1']:.3f}", f"{f(t['cab'])} of {t['cabs']:.0f}", f(t["false"]), cert(X),
            f"{d['diff']:+.2f} [{d['lo']:+.2f}, {d['hi']:+.2f}]" if d else "-", f"{d['better']} / {d['worse']} / {d['tied']}" if d else "-"]


class Evidence:
    def __init__(self, runs, out):
        self.runs, self.out, self.T = Path(runs), Path(out), {}
        self.R = load(self.runs/"PAPER/paper_data.json")
        a = load(self.runs/"EVID/adopted.json")
        self.A, self.waiting = a["records"], a["waiting"]
        self.support = load(self.runs/"EVID/support.json")
        self.ends = load(self.runs/"EVID/ends.json")
        self.SF, self.LONG = load(self.runs/"SF/read_all.json")["records"], load(self.runs/"LONG/read.json")["records"]
        self.X = {1: self.sf_cases(), 2: load(self.runs/"X2M/read.json"), 3: load(self.runs/"X3M/read.json")}

    def pick(self, point, method, part="A+M", seeds=None, adopted=False):
        X = L.pick(self.A if adopted else self.R, point, method, part, seeds)
        assert X, (point, method)
        return X

    def table(self, name, head, rows, left=1):
        """A table for the text, and the same cells as tables/<name>.csv."""
        (self.out/"tables").mkdir(parents=True, exist_ok=True)
        with open(self.out/"tables"/f"{name}.csv", "w", encoding="utf-8", newline="") as g:
            csv.writer(g, lineterminator="\n").writerows([head, *rows])
        self.T[name] = rows
        return md(head, rows, left)

    # ------------------------------------------------------------------ Q1 to Q5: the 96 synthetic cases
    def q1(self):
        rows = []
        for d in (5, 6, 8):
            ref = self.pick(f"{d}+0", "PROP")
            rows += [row(f"{d} days: {NAME.get(m, m)}", self.pick(f"{d}+0", m), None if m == "PROP" else ref) for m in ("PROP", "SB", "RNJ-t", "RG-t", "Flynn", "best builder")]
            late = range(84, 87)
            rows.append(row(f"{d} days: Park et al., seeds 84-86", self.pick(f"{d}+0", "Park"), self.pick(f"{d}+0", "PROP", seeds=late)))
        a = {d: L.total(self.pick(f"{d}+0", "PROP"))["mast"] for d in (5, 6, 8)}
        b = {d: L.total(self.pick(f"{d}+0", "SB"))["mast"] for d in (5, 6, 8)}
        return ["## Q1. Does PROP find the tree from ordinary days?", "",
                f"**On the synthetic cases, yes.** MAST accuracy is {a[5]:.1f}, {a[6]:.1f} and {a[8]:.1f}% after 5, 6 and 8 days; the best other method that needs no truth, SB, has {b[5]:.1f}, {b[6]:.1f} and {b[8]:.1f}%. "
                "No other method finds more than 2 of the 120 junction lines. On real feeders the answer depends on the size of the load: Q6.", "",
                *self.table("q1_passive", HEAD, rows), "Park et al. was run on 48 cases. SB is a local search without the node MIQP. State: verified.", ""]

    def q2(self):
        rows = []
        for d, V in ((8, ("PROP-votes", "PROP-swaps", "PROP-price", "PROP-price-reselect", "PROP-nodeMIQP", "PROP-greedy")), (6, ("PROP-votes", "PROP-swaps", "PROP-price", "PROP-price-reselect", "PROP-nodeMIQP", "PROP-greedy")), (5, ("PROP-greedy",))):
            ref = self.pick(f"{d}+0", "PROP")
            rows += [row(f"{d} days: PROP", ref), *(row(f"{d} days: {NAME[m]}", self.pick(f"{d}+0", m), ref) for m in V)]
        bad = sum(r.get("false_cert") is None for r in self.R if r["point"] in ("8+0", "6+0") and r["method"] in ("PROP-price", "PROP-price-reselect", "PROP-nodeMIQP"))
        return ["## Q2. Which parts of PROP are needed?", "",
                "**The search of wide nodes is needed** (about 41 points), and the width price together with re-selection (about 7 to 9 points). For the width price alone the interval is above 0 after 8 days only and cases go both ways. "
                "For votes, for swaps and for the exact node search against a greedy one, no gain is shown at a single length; over all 288 runs of 8, 6 and 5 days the exact search gains 1.1 points [0.2, 2.5], from few cases (19 better, 11 worse).", "",
                *self.table("q2_parts", HEAD, rows),
                f"State: accuracy and lines verified. **Check incomplete** for the certificates of three variants (no width price; no width price and re-selection; no wide-node search): {bad} trees hold false junction lines that were never tested. \"Not verified\" is not zero.", ""]

    def q3(self):
        rows = []
        for part, name in (("A", "homes"), ("M", "microgrids"), ("A+M", "all")):
            ref = self.pick("5+1", "PROP", part, adopted=True)
            rows += [row(f"{name}: 5 ordinary days", self.pick("5+0", "PROP", part), ref), row(f"{name}: 6 ordinary days", self.pick("6+0", "PROP", part), ref), row(f"{name}: NOORD 5+1", self.pick("5+1", "NOORD", part), ref),
                     row(f"{name}: **PROP 5+1, adopted settings**", ref), row(f"{name}: PROP 5+1, earlier settings", self.pick("5+1", "PROP", part), ref), row(f"{name}: 8 ordinary days", self.pick("8+0", "PROP", part), ref)]
        g = {p: L.pair(self.pick("5+1", "PROP", p, adopted=True), self.pick("5+1", "NOORD", p)) for p in ("A", "M", "A+M")}
        e8 = L.pair(self.pick("5+1", "PROP", adopted=True), self.pick("8+0", "PROP"))
        s = lambda d: f"{d['diff']:+.2f} points [{d['lo']:+.2f}, {d['hi']:+.2f}]"
        return ["## Q3. What do the orders of one probing day add?", "",
                f"**With microgrids, a clear gain; with homes only, none is shown.** PROP 5+1 less the same day without orders (NOORD): microgrids {s(g['M'])}, homes {s(g['A'])}, all 96 cases {s(g['A+M'])}. Against eight ordinary days, all cases: {s(e8)}.", "",
                *self.table("q3_probing", HEAD, rows),
                "In the last two columns PROP is the row with the adopted settings. NOORD, 5+0, 6+0 and 8+0 have no orders, so they do not depend on the settings. The two rows of PROP 5+1 are shown beside each other and never pooled. State: verified; every day is a DUAL end.", ""]

    def money(self, X, ref):
        ratio = [sum(r["settled"] for r in x["all"])/x["reps"]/ref[c]["settled"] for c, x in X.items() if ref[c]["settled"] > 0]
        return f"{L.total(X)['settled']/len(X):.0f}", f"{sorted(ratio)[len(ratio)//2]:.3f}" if X is not ref else "1"

    def q4(self):
        out, head = [], [*HEAD, "CNY settled a day", "median spend, ratio to PROP"]
        sets = [("adopted settings, seed 81 (16 cases)" if self.waiting else "adopted settings, all 96 cases", True, [81] if self.waiting else None, "q4_matched_adopted"), ("earlier settings, all 96 cases", False, None, "q4_matched_earlier")]
        for title, new, seeds, name in sets:
            rows = []
            for part, p in (("A", "homes"), ("M", "microgrids"), ("A+M", "all")):
                ref = self.pick("5+1", "PROP", part, seeds, new)
                rows += [[*row(f"{p}: {m}", X, None if m == "PROP" else ref), *(self.money(X, ref) if m != "NOORD" else ("0", "-"))] for m in ("PROP", "RAND-H", "RAND-F", "EXC", "NOORD")
                         for X in [ref if m == "PROP" else self.pick("5+1", m, part, seeds, new and m != "NOORD")]]
            out += [f"**{title[0].upper()+title[1:]}**", "", *self.table(name, head, rows)]
        D = {m: L.pair(self.pick("5+1", "PROP"), self.pick("5+1", m)) for m in ("RAND-H", "RAND-F", "EXC")}
        words = ", ".join(f"{d['diff']:+.2f} [{d['lo']:+.2f}, {d['hi']:+.2f}] over {m}" for m, d in D.items())
        new = {p: {m: L.pair(self.pick("5+1", "PROP", p, None, True), self.pick("5+1", m, p, None, True)) for m in D} for p in ("A+M", "M", "A")} if not self.waiting else {}
        say = lambda p: ", ".join(f"{d['diff']:+.2f} [{d['lo']:+.2f}, {d['hi']:+.2f}] over {m}" for m, d in new[p].items())
        first = (f"**With the adopted settings, no** (the comparison of record, all 96 cases): PROP is ahead by {say('A+M')}. {'Every interval lies above 0' if all(d['lo'] > 0 for d in new['A+M'].values()) else 'Not every interval lies above 0'}. The gain comes from the cases with microgrids ({say('M')}); "
                 f"with homes only it is {'not ' if all(d['lo'] <= 0 for d in new['A'].values()) else ''}shown ({say('A')}).") if new else ""
        return ["## Q4. Would the same money spent by another rule do as well?", "",
                *([first, ""] if new else []), f"{'With the earlier settings too' if new else '**With the earlier settings, no**'}: PROP is ahead by {words} on all 96 cases, almost all of it with microgrids."
                + (" With the adopted settings seed 81 is finished (16 cases, same direction); seeds 82-86 run now (BMK8286), and the comparison of record is made when they have passed." if self.waiting else ""), "",
                "RAND-H: random customers, PROP's hours and spending in every hour (5 repetitions). RAND-F: random hours too, PROP's spending of the day (2). EXC: the most power for PROP's money in every hour (1). Repetitions are averaged within a case; certificates count every tree.", "", *out,
                "State: earlier settings verified; adopted settings "+(f"incomplete ({', '.join(self.waiting)} not finished)." if self.waiting else "verified."), ""]

    def q5(self):
        rows, normal = [], self.pick("8+0", "PROP")
        head = ["condition", "trees", "MAST accuracy, %", "customers misplaced", "complete paths, %", "behind junctions, %", "F1", "junction lines found", "false lines", "certified: correct / wrong", "this less normal, points [95%]", "better / worse / equal"]

        def cond(label, point, method="PROP", ref=None):
            X = self.pick(point, method)
            r = row(label, X)
            if ref:
                d = L.pair(X, {c: ref[c] for c in X})
                r[-2:] = [f"{d['diff']:+.2f} [{d['lo']:+.2f}, {d['hi']:+.2f}]", f"{d['better']} / {d['worse']} / {d['tied']}"]
            rows.append(r)
        rows.append(row("8 days, normal", normal))
        cond("8 days, voltage noise x1.5", "8+0 noise x1.5", ref=normal)
        cond("8 days, voltage noise x2", "8+0 noise x2", ref=normal)
        rows.append(row("8 days, normal, the 72 cases with junctions", {c: normal[c] for c in self.pick("8+0 cables x0.5", "PROP")}))
        cond("8 days, cabinet cables x0.5", "8+0 cables x0.5", ref=normal)
        cond("8 days, cabinet cables x2", "8+0 cables x2", ref=normal)
        base = self.pick("8+0 long x1", "PROP")
        rows.append(row("8 days, normal, the 32 cases with long records", base))
        for d in (8, 12, 18):
            cond(f"{d} days, voltage noise x1.5, the same 32", f"{d}+0 long x1.5", ref=base)
        for p, n in (("5+0 other", "other layouts, 5 ordinary days"), ("6+0 other", "other layouts, 6 ordinary days"), ("8+0 other", "other layouts, 8 ordinary days")):
            cond(n, p)
        cond("other layouts, NOORD 5+1", "5+1 other", "NOORD")
        cond("other layouts, PROP 5+1 (earlier settings)", "5+1 other")
        places = sorted({r["point"] for r in self.R if r["point"].startswith("8+0 load")})
        rows += [row(f"8 days, one unmetered load, {p[9:].replace('cabinet', 'junction').replace('end', 'line end').replace('0.05', '5%').replace('0.1', '10%')} of the load", self.pick(p, "PROP")) for p in places]
        o = L.pair(self.pick("5+1 other", "PROP"), self.pick("5+1 other", "NOORD"))
        tr = [[NAME.get(m, m), *(f"{L.total(self.pick(f'5+1 data {q}', m))['mast']:.1f}" for q in ("NOORD", "RAND-H", "RAND-F", "EXC", "PROP"))] for m in ("best builder", "RG-t", "RNJ-t", "SB", "PROP, one start", "PROP, both starts")]
        ps = [row(n, X) for n, X in (("no orders", self.pick("5+1", "NOORD", "M")), ("a quarter of PROP's value", self.pick("5+1 value x1/4", "PROP")), ("PROP's value", self.pick("5+1", "PROP", "M")), ("four times PROP's value", self.pick("5+1 value x4", "PROP")))]
        m = {k: L.total(self.pick(k, "PROP"))["mast"] for k in ("8+0", "8+0 noise x1.5", "8+0 noise x2", "8+0 cables x0.5", "8+0 cables x2", "8+0 other", "18+0 long x1.5")}
        return ["## Q5. How far does this hold?", "",
                f"**Voltage noise and short cables are the weak points.** From {m['8+0']:.1f}% PROP falls to {m['8+0 noise x1.5']:.1f}% and {m['8+0 noise x2']:.1f}% at 1.5 and 2 times the noise, and to {m['8+0 cables x0.5']:.1f}% with cabinet cables half as long. More days repair the first ({m['18+0 long x1.5']:.1f}% after 18 days). "
                f"Longer cables ({m['8+0 cables x2']:.1f}%) and four other layouts ({m['8+0 other']:.1f}%) are no problem. On the other layouts, all homes, the orders gain {o['diff']:+.2f} points [{o['lo']:+.2f}, {o['hi']:+.2f}] over the same day without orders.", "",
                *self.table("q5_robustness", head, rows),
                "**Other methods on the readings of one probing day** (MAST accuracy, %; the day's orders chosen by the rule in the column; the reported DUAL tree is \"both starts\")", "",
                *self.table("q5_transfer", ["identification", "NOORD", "RAND-H", "RAND-F", "EXC", "PROP"], tr),
                "**Another money value of the evidence**, microgrid cases, PROP 5+1, earlier settings", "", *self.table("q5_value", HEAD[:-2], [r[:-2] for r in ps]),
                "The unmetered loads were tested on 4 cases of seed 81 for each place and share: a small test. Probing days in this section have the earlier settings. State: verified.", ""]

    # ------------------------------------------------------------------ Q6: the real feeders
    def sf_cases(self):
        """The cases of load x 1 with microgrids in the form of x3m_read.py."""
        by = {}
        for q in self.SF:
            if q["kind"] == "SM" and (q["point"], q["method"]) in (("5+0", "PROP"), ("5+1", "NOORD"), ("5+1", "PROP")):
                by.setdefault((q["feeder"], q["case"]), dict(feeder=q["feeder"], case=q["case"]))[f"{q['method']} {q['point']}"] = q
        return [c for c in by.values()]

    def sup(self, x, s, k):
        r, = [r for r in self.support if (r["feeder"], r["load"], r["scenario"]) == (x, s, k)]
        return r

    def rf1(self):
        at = lambda kind, d, m: {(q["feeder"], q["case"]): q for q in self.SF if (q["kind"], q["point"], q["method"]) == (kind, f"{d}+0", m)}
        ev = load(self.runs/"SF/evidence.json")
        rows = []
        for kind, s in (("S", 1), ("S3", 3)):
            for d in (8, 20):
                for m in ("PROP", "SB", "RNJ", "RG", "best builder"):
                    X = at(kind, d, m)
                    by = lambda g: mean([mean([g(q) for (y, _), q in X.items() if y == x]) for x in SR.ORDER])
                    E = [mean([z["dH"] > 0 for z in e["lines"]]) for e in ev if e["case"] in [f"{x}{kind}|{k}|{d}" for x in SR.ORDER for k in (0, 1)]]
                    assert len(X) == 14 and len(E) == 14
                    lines = [z["dH"] > 0 for e in ev if e["case"] in [f"{x}{kind}|{k}|{d}" for x in SR.ORDER for k in (0, 1)] for z in e["lines"]]
                    rows.append([f"x {s}, {d} days: {NAME.get(m, m)}", f"{by(acc):.1f}", f"{by(lambda q: 100*q['right']/q['n']):.1f}", f"{by(lambda q: 100*q['rb']/max(q['nb'], 1)):.1f}", f"{sum(q['found'] for q in X.values())} of {sum(q['true'] for q in X.values())}",
                                 sum(q["false"] for q in X.values()), f"{100*mean(lines):.0f}%" if m == "PROP" else "", K.cell(list(X.values())) if m == "PROP" else "none made"])
        P = lambda a, b: SR.pairs("", at(*a), at(*b), SR.ORDER, False)[0].split(" | ")[1:3]
        diff = [[n, *P(a, b)] for n, a, b in (("PROP less SB, x 1, 8 days", ("S", 8, "PROP"), ("S", 8, "SB")), ("PROP less SB, x 1, 20 days", ("S", 20, "PROP"), ("S", 20, "SB")), ("PROP less SB, x 3, 8 days", ("S3", 8, "PROP"), ("S3", 8, "SB")),
                                             ("PROP less SB, x 3, 20 days", ("S3", 20, "PROP"), ("S3", 20, "SB")), ("PROP, x 3 less x 1, 8 days", ("S3", 8, "PROP"), ("S", 8, "PROP")), ("PROP, x 3 less x 1, 20 days", ("S3", 20, "PROP"), ("S", 20, "PROP")),
                                             ("PROP, 20 less 8 days, x 1", ("S", 20, "PROP"), ("S", 8, "PROP")), ("PROP, 20 less 8 days, x 3", ("S3", 20, "PROP"), ("S3", 8, "PROP")))]
        v = {r[0]: r for r in rows}
        a = lambda s, d, m="PROP": v[f"x {s}, {d} days: {m}"][1]
        return ["### RF1. Seven screened feeders, ordinary days, no microgrids", "",
                f"**At the recorded load PROP does not find these networks; at three times the load it finds much more.** 20 days: {a(1, 20)}% at x 1, {a(3, 20)}% at x 3. PROP is ahead of SB in all four settings. "
                f"The readings explain most of it: at x 1 they support only {v['x 1, 20 days: PROP'][6]} of the true lines even after 20 days, at x 3 {v['x 3, 20 days: PROP'][6]}.", "",
                *self.table("rf1_passive", ["load, days, method", "MAST accuracy, %", "complete paths, %", "behind junctions, %", "true lines found", "false lines", "support: true lines that the readings favour (needs the truth)", "certified: correct / wrong"], rows),
                "Means over a feeder's two draws first, then over the seven feeders; lines and certificates are sums over 14 trees.", "",
                *self.table("rf1_differences", ["MAST accuracy", "points [95%]", "better / worse / equal"], diff)]

    def rf2_cases(self, s):
        return sorted((c for c in self.X[s] if c["feeder"] in ("F101", "F34")), key=lambda c: (c["feeder"], c["case"]))

    def rf2(self):
        M, rows, av, sup = ("PROP 5+0", "NOORD 5+1", "PROP 5+1"), [], [], []
        for s in (1, 2, 3):
            C = self.rf2_cases(s)
            assert len(C) == 8
            of = lambda m, x: mean([acc(c[m]) for c in C if c["feeder"] == x])
            d = {(c["feeder"], c["case"]): acc(c[M[2]])-acc(c[M[1]]) for c in C}
            top = max(d, key=d.get)
            by = lambda D: mean([mean([v for (y, _), v in D.items() if y == x]) for x in ("F101", "F34")])
            av.append([f"x {s}", *(f"{mean([of(m, x) for x in ('F101', 'F34')]):.1f}" for m in M), f"{by(d):+.1f}", *(f"{mean([v for (y, _), v in d.items() if y == x]):+.1f}" for x in ("F101", "F34")),
                       f"{by({k: v for k, v in d.items() if k != top}):+.1f} (without {top[0]}, scenario {top[1]})", f"{sum(v > 1e-9 for v in d.values())} / {sum(v < -1e-9 for v in d.values())} / {sum(abs(v) < 1e-9 for v in d.values())}",
                       *(K.cell([c[m] for c in C]) for m in M)])
            for c in C:
                r = self.sup(c["feeder"], s, c["case"])
                E = c["PROP 5+1"]["economics"]
                letters = lambda q: "".join("ABCDEFG"[i] for i, z in enumerate(self.lines(c["feeder"])) if z not in [sorted(t) for t in q["missing"]]) or "-"
                rows.append([f"x {s} {c['feeder']} scenario {c['case']}", *(f"{acc(c[m]):.1f}" for m in M), f"{acc(c[M[2]])-acc(c[M[1]]):+.1f}", *(f"{100*c[m]['right']/c[m]['n']:.0f}" for m in M), *(f"{letters(c[m])} / {c[m]['false']}" for m in M),
                             *(stored.certificate_cell(c[m]) for m in M), f"{E['settled']:.0f}", f"{E['kwh_delivered']:.0f}", *(f"{c[m]['stopped']} / {c[m]['solves']}" for m in M)])
                sup.append([f"x {s} {c['feeder']} scenario {c['case']}", *(" ".join(f"{'ABCDEFG'[i]} {v:+.1f}" for i, v in enumerate(r["runs"][m]["support"])) for m in M)])
        g = [r[4] for r in av]
        A = [(s, k) for s in (1, 2, 3) for k in range(4) for c in self.rf2_cases(s) if (c["feeder"], c["case"]) == ("F101", k) and self.has(c["PROP 5+1"], "F101", 0) and not self.has(c["NOORD 5+1"], "F101", 0)]
        assert A == [(3, 0)], A
        return ["### RF2. F101 and F34, four scenarios, one probing day at three loads", "",
                f"**The gain from the orders grows with the load: {g[0]}, {g[1]} and {g[2]} points at x 1, x 2 and x 3.** It rests partly on single cases: without the best case of each load it is smaller, and at x 3 most of it goes. "
                "Two feeders, selected because the orders helped them; no interval is given.", "",
                *self.table("rf2_means", ["load", "PROP 5+0, %", "NOORD 5+1, %", "PROP 5+1, %", "**PROP less NOORD, points**", "F101", "F34", "without the best case", "better / worse / equal", "certified, 5+0: correct / wrong", "NOORD 5+1", "PROP 5+1"], av),
                "Eight matched cases a load: the same network, customers, record, draws, starting tree, demand and noise in NOORD and PROP. The load scale also changes the size of the microgrids and the hour's cap: it is demand and flexibility together.", "",
                *self.table("rf2_cases", ["case", "5+0, %", "NOORD, %", "PROP, %", "PROP less NOORD", "complete paths 5+0, %", "NOORD", "PROP", "lines found / false, 5+0", "NOORD", "PROP", "certified 5+0", "NOORD", "PROP", "CNY settled", "kWh delivered", "searches stopped / all, 5+0", "NOORD", "PROP"], rows),
                "**F101's long line A (38 customers) is found one day earlier with orders in one of the twelve cases** (x 3, scenario 0). At x 3 the day without orders finds it too in scenarios 1 and 3, and scenario 2 has it after 5+0; at x 1 and x 2 no day finds it.", "",
                "Support of every true line (H of the true tree without the line, less with it; needs the truth, is no certificate; below 0 the readings prefer the tree without it):", "", *self.table("rf2_support", ["case", *M], sup),
                "**Supporting evidence, kept in full:** F397 at x 1 and F95 at x 1 and x 3 (`../screened_feeders/RESULTS_RUNS.md`, `RESULTS_X3M.md`). With them the gain is +1.2 points at x 1 (four feeders, not shown) and +5.4 at x 3 (three feeders).", ""]

    def lines(self, x):
        """The true lines of a feeder, largest first: A, B, C ..."""
        r = next(q for q in self.LONG if q["feeder"] == x and q["exact"]) if x == "F101" else None
        T = r["tree"] if r else [*next(q for q in self.LONG if q["feeder"] == x)["missing"], *(t for t in next(q for q in self.LONG if q["feeder"] == x)["tree"] if t not in next(q for q in self.LONG if q["feeder"] == x)["wrong_lines"])]
        return sorted((sorted(t) for t in T), key=lambda t: (-len(t), t[0]))

    def has(self, q, x, i):
        return self.lines(x)[i] in [sorted(t) for t in q["tree"]]

    def rf3(self):
        out = ["### RF3. F101 and F34, scenario 0, load x 3: several probing days", "",
               "**F34 (the main probing case): the orders keep helping.** NOORD stays between 59 and 69% while PROP rises to 96.7% after five days with orders; line F is found from the second day with orders on, line D from the third. **F101 (complementary): the orders are one day earlier, and a second ordinary day does the same.** "
               "Two cases chosen because the orders helped there; one scenario.", ""]
        cost, seq = [], []
        for x in ("F101", "F34"):
            get = {(q["method"], q["X"], q["k"]): q for q in self.LONG if q["feeder"] == x}
            c = e = 0.
            for k in range(6):
                p, n, o = get["PROP", 5, k], get.get(("NOORD", 5, k), get["PROP", 5, 0]), get["PROP", 5+k, 0]
                if k:
                    c, e = c+p["economics"]["settled"], e+p["economics"]["kwh_delivered"]
                cell = lambda q: [f"{acc(q):.1f}", f"{q['found']} ({q['letters'] or '-'})", q["false"]]
                cost.append([x, f"5+{k}", f"{c:.0f}", f"{e:.0f}", *cell(p), *cell(n), stored.certificate_cell(p), stored.certificate_cell(n)])
                seq.append([x, 5+k, f"{acc(o):.1f}", f"{acc(n):.1f}", f"{acc(p):.1f}", "same" if stored.same_tree(o["tree"], n["tree"]) else f"other: {o['twice'][0]:+.1f}" if o.get("twice") else "same" if k == 0 else f"{-n['twice'][0]:.1f} better by NOORD's",
                            *(f"{q['stopped']} / {q['solves']}, {q['gap']:.1f}" for q in (o, n, p)), f"{p['lead']:+.1f}"])
        n = {x: sum(q["feeder"] == x and "world" in q for q in self.LONG) for x in ("F101", "F34")}
        assert n == dict(F101=18, F34=18) or n == dict(F101=16, F34=16), n
        return out+["**Cost and result, day by day** (summed over the probing days; NOORD costs nothing)", "",
                    *self.table("rf3_cost", ["feeder", "days", "CNY settled, summed", "kWh delivered, summed", "PROP: accuracy, %", "true lines found", "false lines", "NOORD: accuracy, %", "true lines found", "false lines", "PROP certified: correct / wrong", "NOORD certified: correct / wrong"], cost, 2),
                    "**The search by itself.** PROP on ordinary days has the readings of NOORD and another way of searching. Where their trees differ, the search made the difference, not the readings.", "",
                    *self.table("rf3_search", ["feeder", "days in all", "PROP, ordinary days, %", "NOORD, %", "PROP with orders, %", "ordinary against NOORD (score of the tree)", "searches stopped / all, largest gap: ordinary", "NOORD", "PROP", "H of the true tree less the found one (PROP)"], seq, 1),
                    "In every row the true tree does not score better than the found one, so a missing line is missing because the readings prefer another tree. Chains after ten ordinary days and all lengths to 20 days: `../screened_feeders/RESULTS_LONG.md`. State: verified.", "", *self.scenarios()]

    def scenarios(self):
        """Study LONGS (PLAN_LONGS.md): F34's other three scenarios, one to three probing days."""
        p = self.runs/"LONGS/read.json"
        if not p.exists():
            return []
        import longs_read as R
        A = load(p)
        assert not A["missing"], A["missing"]
        get = {(q["scenario"], q["method"], q["k"]): q for q in A["records"]}
        rows, D = [], {}
        assert all(e == 0 for q in A["records"] for _, _, _, e in R.near(q)), "a false line with a wrong customer: change the text"
        F = {(k, m): [q[1] for q in R.near(get[k, m, 3]) if q[0] == "F"] for k in (1, 2, 3) for m in ("PROP", "NOORD")}
        held = lambda m: ", ".join(str(F[k, m][0] if F[k, m] else 11 if "F" in get[k, m, 3]["letters"] else 0) for k in (1, 2, 3))
        true = lambda m: ", ".join(str(get[k, m, 3]["found"]) for k in (1, 2, 3))
        for k in (1, 2, 3, 0):
            c = e = 0.
            for j in range(4):
                p, n = get[k, "PROP", j], get.get((k, "NOORD", j), get[k, "PROP", 0])
                if j:
                    c, e = c+p["economics"]["settled"], e+p["economics"]["kwh_delivered"]
                D[k, j] = acc(p)-acc(n)
                cell = lambda q: [f"{acc(q):.1f}", f"{100*q['right']/q['n']:.0f}", f"{q['found']} ({q['letters'] or '-'})", q["false"], stored.certificate_cell(q), f"{q['stopped']} / {q['solves']}, {q['gap']:.1f}"]
                rows.append([k, f"5+{j}", *cell(n), *cell(p), f"{D[k, j]:+.1f}", f"{c:.0f}", f"{e:.0f}"])
        d = [D[k, 3] for k in (1, 2, 3)]
        h = ["true paths, %", "true lines found", "false lines", "certified: correct / wrong", "searches stopped / all, largest gap"]
        return ["**F34's other three scenarios** (study LONGS, load x 3; rules fixed before the runs: `../screened_feeders/PLAN_LONGS.md`)", "",
                f"**Scenarios 1 to 3 after three days with orders: {', '.join(f'{x:+.1f}' for x in d)} points against the same days without; mean {sum(d)/3:+.1f}. By the rule: {R.rule(d)}.** "
                f"With scenario 0 ({D[0, 3]:+.1f}), which was chosen because the orders helped there, the mean of four is {(sum(d)+D[0, 3])/4:+.1f}. Four related scenarios of one feeder: no interval and no test.", "",
                f"**The gain is a more complete line F, not one more exact line.** Every false line in these runs is a true line with some customers left out; none holds a wrong customer. At 5+3 the trees with orders hold {held('PROP')} of F's 11 customers, those without {held('NOORD')}. MAST counts them; the strict measures do not: "
                f"PROP finds {true('PROP')} true lines, NOORD {true('NOORD')}, and complete paths and F1 show no gain. In scenario 1 part of the difference can be the search: PROP's tree scores {get[1, 'NOORD', 3]['cross']:.2f} better on NOORD's own readings than NOORD's tree. With the better tree in both arms the mean is {R.mean(R.best_known(get, D)):+.1f} (calculated after the results).", "",
                *self.table("rf3_scenarios", ["scenario", "days", "NOORD: accuracy, %", *(f"NOORD: {x}" for x in h), "PROP: accuracy, %", *(f"PROP: {x}" for x in h), "**PROP less NOORD, points**", "CNY settled, summed", "kWh delivered, summed"], rows, 2),
                "Support of each line, the check of the search and the cost by day: `../screened_feeders/RESULTS_LONGS.md`; figures 6 and 7. State: verified.", ""]

    # ------------------------------------------------------------------ the inventory
    def inventory(self):
        P, S, F = "../../../paper/tables/", "../screened_feeders/", []
        prov = load(self.runs/"PAPER/provenance.json")["sources"]
        for k, v in prov.items():                                             # the files outside the queue: still what the paper's records were read from
            p = self.runs/k
            if "*" in k:
                H = hashlib.md5()
                for q in sorted((self.runs/k.split("/*/")[0]).glob("*/day.jsonl")):
                    H.update(q.read_bytes()), H.update((q.parent/"end.json").read_bytes())
                assert H.hexdigest() == v["md5"], k
            elif not k.startswith("PIPE/"):
                assert hashlib.md5(p.read_bytes()).hexdigest() == v["md5"], k
        old = "passive (no orders)"

        def group(g):
            G = stored.Group(self.runs/"PIPE", g)
            assert G.complete and not G.problems(), g
            D = [load(p) for p in sorted(G.dir.glob("jobs/*/done.json"))]
            return len(D), "+".join(sorted({d["commit"][:8] for d in D})), stored.sha((G.dir/"SHA256SUMS").read_bytes())[:16]

        def add(q, what, groups, settings, reader, table, state, note=""):
            for g in groups:
                if isinstance(g, str):
                    if g in self.waiting:
                        F.append([q, what, f"PIPE/{g}", "", "", settings, "", reader, table, "running", note])
                        continue
                    n, c, h = group(g)
                    F.append([q, what, f"PIPE/{g}", n, c, settings, h, reader, table, state, note])
                else:
                    f, n, c, h = g
                    F.append([q, what, f, n, c, settings, h, reader, table, state, note])
        src = lambda *k: [(p, v["records"], (v.get("code") or "see PROVENANCE.md"), "md5 "+v["md5"][:12]) for p, v in prov.items() if any(p.startswith(z) for z in k)]
        cp, rq = "../../../paper/scripts/collect.py", "../remaining/readout.py"
        ok, part, gone = "verified", "check incomplete", "superseded"
        add("Q1", "PROP after 5 days", src("WGT_full"), old, cp, P+"passive.tex", ok, "the full certificate check is in the logs of the days that begin there")
        add("Q1, Q2", "PROP and three variants after 6 and 8 days", src("E2P"), old, cp, P+"passive.tex, ablation.tex", part, "215 trees of the three variants have no full certificate check; PROP's own trees do")
        add("Q1", "full certificate check of PROP after 6 and 8 days", src("PAPER/passive_full"), old, "../../../paper/scripts/passive_full_check.py", P+"certificates.tex", ok)
        add("Q1", "SB, nine builders, RNJ, RG, Park, Flynn", [z for z in src("P1_apply") if "regime" not in z[0]], old, cp, P+"passive.tex", ok)
        add("Q2", "PROP without votes, without swaps", ("ABL81", "ABL8286"), old, rq, P+"ablation.tex", ok)
        add("Q2", "greedy union search", ("GRD81", "GRD8286"), old, "../remaining/greedy_read.py", P+"ablation.tex", ok, "a labelled baseline, not a proposal")
        add("Q3, Q4", "the day without orders (NOORD)", src("P1_closedR"), "no orders: valid for both settings", cp, P+"active.tex", ok)
        add("Q3, Q4", "PROP 5+1 and matched spending (RAND-H, RAND-F, EXC)", src("P13"), "earlier", cp, P+"active.tex, matched.tex", ok, "supporting: the comparison of record has the adopted settings (CLN, BMK)")
        add("Q3", "PROP 5+1", ("CLN81", "CLN8286"), "adopted", "adopted.py", "tables/q3_probing.csv", ok)
        add("Q4", "matched spending", ("BMK81", "BMK8286"), "adopted", "adopted.py", "tables/q4_matched_adopted.csv", ok)
        add("Q3", "PROP 5+1 of seed 81 again", ("CLO81",), "earlier", "none", "none", gone, "a repeat, to see how far a day reproduces; the stored days (P13) are the reported ones")
        add("Q5", "noise, cables, other layouts, 8 days", src("ROB"), old, cp, P+"robustness.tex", ok)
        add("Q5", "more days under noise x1.5", ("NOI81b", "NOI8286"), old, rq, P+"robustness.tex", ok)
        add("Q5", "other layouts, 5 and 6 days and 5+1", ("LAY81", "LAY8286b"), "earlier", rq, P+"layouts.tex", ok)
        add("Q5", "one unmetered load", ("UNM81",), old, rq, P+"load.tex", ok, "4 cases of seed 81 for each place and share")
        add("Q5", "every method on the readings of a probing day", ("TRA81", "TRA8286"), "earlier", rq, P+"transfer.tex", ok)
        add("Q5", "value of evidence", ("PSI81", "PSI8286"), "earlier", rq, P+"value.tex", ok)
        add("Q5", "other layouts with an older arm (WG, 240 s a problem)", [z for z in src("P1_apply") if "WG_regime" in z[0]], old, cp, "none", gone, "by PROP itself (ROB); its certificates were never checked")
        add("Q5", "other layouts, SB and builders", [z for z in src("P1_apply") if "regime" in z[0] and "WG_regime" not in z[0]], old, cp, P+"layouts.tex", ok)
        add("Q6 RF1", "seven screened feeders, ordinary days, x 1", ("SFP8", "SFP20"), old, S+"sf_read.py", S+"RESULTS_RUNS.md", ok)
        add("Q6 RF1", "the same, x 3", ("SFX8", "SFX20"), old, S+"sf_read.py", S+"RESULTS_RUNS.md", ok)
        add("Q6 RF2", "one probing day, x 1: F101, F34", ("SFM1",), "earlier", S+"sf_read.py", S+"RESULTS_RUNS.md", ok)
        add("Q6 RF2", "one probing day, x 2: F101, F34", ("X2M",), "earlier", S+"x3m_read.py", S+"RESULTS_X2M.md", ok)
        add("Q6 RF2", "one probing day, x 3: F101, F34, F95", ("X3MA", "X3MB"), "earlier", S+"x3m_read.py", S+"RESULTS_X3M.md", ok, "F95 is supporting evidence")
        add("Q6 RF2, supporting", "one probing day, x 1: F397, F95", ("SFM2", "SFM2b"), "earlier", S+"sf_read.py", S+"RESULTS_RUNS.md", ok, "five days failed in SFM2 (a solver fault) and ran again in SFM2b")
        add("Q6 RF2, supporting", "x 1 with microgrids, 8 and 20 ordinary days; homes, 6 days", ("SFML", "SFH6"), old, S+"sf_read.py", S+"RESULTS_RUNS.md", ok)
        add("Q6 RF3", "several probing days and long records, F101 and F34, scenario 0, x 3", ("LONG5", "LONG10", "LONGP"), "earlier", S+"long_read.py", S+"RESULTS_LONG.md", ok)
        if (self.runs/"LONGS/read.json").exists():
            add("Q6 RF3", "F34's scenarios 1 to 3, second and third probing day, x 3", ("LONGS2", "LONGS3"), "earlier", S+"longs_read.py", S+"RESULTS_LONGS.md", ok, "their first day: X3MA, X3MB; scenario 0: LONGP")
        add("Q6 RF3", "their first day, and the case studies", ("X3MB",), "earlier", S+"case_study/case_study.py", S+"case_study/table.md", ok)
        add("Q6, earlier real feeders", "seven feeders with every customer, x 3, ordinary days", [*src("RF_repaired"), "RF2", "RFR"], old, "../diagnostics/real_feeders.py, ../real_feeders/", P+"feeders.tex; ../real_feeders/RESULTS_RF2.md", gone, "as the main real-feeder study, by RF1 (feeders without inactive customers); the results are valid and in the paper")
        add("Q6, earlier real feeders", "the same, one to three probing days", ("EDP1", "EDP2", "EDP3", "EDM1", "EDM2"), "earlier", rq+", ../remaining/multi_read.py", P+"feeder_days.tex", gone, "as the main real-feeder study, by RF2 and RF3; the results are valid and in the paper")
        for f in ("experiments before PROP (phases A to W, E1 to E15; arms X240 to VAL0)",):
            F.append(["before PROP", f, "../EXPERIMENTS.md and the folders P1, P3, DD3", "", "", "older methods", "", "their own", "none here", gone, "history only; no number of it is used as evidence for PROP"])
        head = ["question", "result", "source (under the run archive)", "jobs or records", "code", "probing settings", "checksum of the list or file", "reader", "table", "state", "note"]
        with open(self.out/"INVENTORY.csv", "w", encoding="utf-8", newline="") as g:
            csv.writer(g, lineterminator="\n").writerows([head, *F])
        return F

    def make(self):
        F = self.inventory()
        E, n = self.ends, {s: sum(r[9] == s for r in F) for s in ("verified", "check incomplete", "superseded", "running")}
        assert not E["errors"]
        s = lambda k: sum(t[k] for t in E["studies"].values())
        text = ["# The evidence for PROP, by research question", "",
                "Written by `evidence.py` from the stored runs; plan: `PLAN_P0.md`. **Development evidence**: seeds 81-86 and seven real feeders, no freeze, no independent confirmation. Where every number comes from: `INVENTORY.csv`. The tables as data: `tables/`. The figures: `FIGURES.md`.", "",
                "**Four different statements, in this order in every table:** *accuracy* (MAST: the share of customers in the largest common tree); *structure* (complete paths, lines found, false lines); *support* (what the readings say for a true line; needs the truth, real feeders only); *certificates* (what the method claims without the truth). "
                "Certificates have one definition (`../certificates/certificates.py`): junction lines of the found tree only; \"wrong\" needs the full check of every false one, else it says \"not verified\".", "",
                "**X+0**: X ordinary days. **X+k**: then k probing days. **NOORD**: the same days without orders, the control. Intervals: 95%, over groups of cases that share their draws.", "",
                "**Two versions of the probing settings.** *Adopted* (2026-12-28): the hour's cap is 0.2 kW a customer, no limit on customers or money. *Earlier*: 25% of the mean demand, 12 customers, 2,000 CNY an hour, 30,000 CNY a day. All real-feeder runs have the earlier ones. No comparison mixes the two.", "",
                f"**Day ends** (`check_ends.py`): all {E['days']:,} reported probing days were read again. Each reports the DUAL tree: the better of two last searches with PROP's limits, one from new trees and one from the day's Leader. The accuracy of all {E['records']:,} records is that tree's, measured again. "
                f"In {s('other than the final Leader')} days it is another tree than the final hourly Leader, in {s(chr(111)+'ther than the day'+chr(39)+'s own end')} days another than the day's own end, so taking a wrong tree would have shown.", "",
                f"**State of the {len(F)} sources**: {n['verified']} verified, {n['check incomplete']} with an incomplete check, {n['superseded']} superseded, {n['running']} running.", "",
                *self.q1(), *self.q2(), *self.q3(), *self.q4(), *self.q5(),
                "## Q6. What happens on real feeders?", "", "Illustrative simulations on real feeder topologies and historical load profiles, not field tests. Three studies. RF1 has no microgrids, RF2 and RF3 have them, so their numbers are not put side by side.", "", *self.rf1(), *self.rf2(), *self.rf3()]
        (self.out/"EVIDENCE.md").write_text("\n".join(text).rstrip()+"\n", encoding="utf-8", newline="\n")
        print("EVIDENCE.md, INVENTORY.csv and", len(self.T), "tables:", len(F), "sources", n)


if __name__ == "__main__":
    assert sys.argv[1] == "make"
    Evidence(*sys.argv[2:4]).make()
