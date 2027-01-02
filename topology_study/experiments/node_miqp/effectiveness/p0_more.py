"""P0 completed on 2027-01-02: three of its analyses over seven values of the evidence instead of three, now that the days of P1 (V = 312.5 to 2,500, 48 microgrid cases) are stored. No search, no new run.

    python -B p0_more.py RUNS OUTDIR REC.json [REC.json ...]        needs paper/scripts on the path; REC: the records of EFV81 and EFV8286 (eff_read.py collect)

  1 money after the day's last new leader, and whether what came after it still changed the reported tree
  2 evidence that the orders were expected to add, and the evidence that came, before and after the last new leader
  3 the six cases in which psi/4 did better than psi: do lower values help them? (three of the six are microgrid cases and have the new values; the three homes cases have none)
Written after P0's and P1's results were seen: a diagnosis, not a registered comparison. The split at the last new leader needs the end of the day; "exact" and the distance to the true tree need the truth."""
import csv
import json
import sys
from pathlib import Path

import numpy as np

import eff_read as E
import lib as L
from p0 import md, ratio
from validation.values import tag, text

SIX = ("M0_0_s83", "M1_1_s83", "M2s_1_s81")                                          # of the six, the microgrid cases
V7 = (312.5, 625., 1250., 2500., 5000., 20000., 80000.)
short = lambda c: "_".join(c.split("_")[i] for i in (3, 4, 6))
lines = lambda T: {tuple(sorted(x)) for x in T}


def folder(V, c):
    """The stored day of PROP at V."""
    s = "81" if c.endswith("s81") else "8286"
    return f"CLN{s}/jobs/new_{short(c)}" if V == 20000. else f"PSN{s}/jobs/{tag(V)}_{short(c)}" if V in (5000., 80000.) else f"EFV{s}/jobs/PROP_{tag(V)}_{short(c)}"


def main(runs, out, *rec):
    r, text_ = E.Read(runs, rec, range(81, 87)), []
    X, D, P = {V: r.at(V) for V in V7}, {V: {z["case"]: z for z in r.H[5, "PROP", V]} for V in V7}, {}
    C = sorted(X[20000.])
    G = [L.group(X[20000.][c]) for c in C]
    pc = lambda t: f"{100*t[0]:.0f} [{100*t[1]:.0f}, {100*t[2]:.0f}]"
    head = ["V, CNY", "settled, CNY a day", "days without a new leader", "hour of the last new leader, mean", "money after it, % [95%]", "before it, CNY a day", "after it, CNY a day", "open questions when it came", "at the end of the day",
            "days whose reported tree is not the last leader", "customers placed right by that change, net", "misplaced: last leader", "misplaced: reported tree"]
    one, two, plot = [], [], []
    for V in V7:
        late, paid, at, o0, o1, moved, gain, lead = [], [], [], [], [], 0, 0, 0
        B = {k: [[], []] for k in ("before", "after, exact", "after, error")}
        for c in C:
            H = D[V][c]["hours"]
            last = max((i for i, h in enumerate(H) if h["new"]), default=0)
            paid.append(sum(h["paid"] for h in H))
            late.append(sum(h["paid"] for h in H[last:]))
            assert abs(paid[-1]-X[V][c]["settled"]) < 1e-6, (V, c)
            at.append(last)
            o0.append(H[last]["open"])
            o1.append(H[23]["open"])
            e = json.load(open(Path(runs)/"PIPE"/folder(V, c)/"end.json", encoding="utf-8"))[c]
            a, q = e["trees"]["L0"], e["trees"]["D"]
            k = X[V][c]["kept_leader"]
            moved += lines(a) != lines(q)
            gain += X[V][c]["kept"]-k
            lead += X[V][c]["n"]-k
            sums = {k: [0., 0.] for k in B}
            for i, h in enumerate(H):
                if "sum" in h:
                    b = sums["before" if i < last else "after, exact" if X[V][c]["exact"] else "after, error"]
                    b[0], b[1] = b[0]+h["sum"], b[1]+h["got"]
            for k, (x, y) in sums.items():
                B[k][0].append(x)
                B[k][1].append(y)
        t = ratio(late, paid, G)
        n = len(C)
        one.append([text(V), f"{np.mean(paid):.0f}", sum(not any(h["new"] for h in D[V][c]["hours"]) for c in C), f"{np.mean(at):.1f}", pc(t), f"{(sum(paid)-sum(late))/n:.0f}", f"{sum(late)/n:.0f}", f"{np.mean(o0):.1f}", f"{np.mean(o1):.1f}", f"{moved} of {n}",
                    f"{gain:+.0f}", f"{lead:.0f}", f"{sum(X[V][c]['n']-X[V][c]['kept'] for c in C):.0f}"])
        cell = []
        for k in B:
            x, y = (sum(z) for z in B[k])
            q = ratio(B[k][1], B[k][0], G) if x > 0 else None
            cell += [f"{x/n:.1f}", f"{y/n:.1f}", "-" if q is None else pc(q)]
            plot.append([V, k, x/n, y/n, *(q or ("", "", ""))])
        tot = ratio([sum(B[k][1][i] for k in B) for i in range(n)], [sum(B[k][0][i] for k in B) for i in range(n)], G)
        two.append([text(V), *cell, pc(tot)])
        P[V] = (sum(paid)-sum(late), sum(late))
    text_ += ["## 1. Money after the day's last new leader (48 M cases)", "", *md(head, one),
              "A day without a new leader counts as 'after' from its first hour. The leader is the tree that the questions are about; the reported tree is DUAL's, from all readings of the day, so what is bought after the last new leader can still change it.", ""]
    part = ("before the last new leader", "after it, days whose reported tree is exact", "after it, days whose reported tree has an error")
    text_ += ["## 2. Evidence expected and seen (H a day; counted up to what each question needs, with kappa)", "", *md(["V, CNY", *(x for p in part for x in (f"{p}: expected", "seen", "seen / expected, % [95%]")), "whole day: seen / expected, % [95%]"], two)]
    # ---------------------------------------------------------------- how good is one hour's prediction, once the leader is right
    rows = []
    for V in V7:
        Z = [(h["sum"], h["got"], L.group(X[V][c])) for c in C if X[V][c]["exact"] for i, h in enumerate(D[V][c]["hours"]) if "sum" in h and i >= max((j for j, q in enumerate(D[V][c]["hours"]) if q["new"]), default=0)]
        e, s = np.array([z[0] for z in Z]), np.array([z[1] for z in Z])
        edge = [(-1e-9, .5), (.5, 2.), (2., 5.), (5., 1e9)]
        rows.append([text(V), len(Z), *(f"{s[(e > a) & (e <= b)].sum()/e[(e > a) & (e <= b)].sum():.2f} ({((e > a) & (e <= b)).sum()})" if ((e > a) & (e <= b)).any() and e[(e > a) & (e <= b)].sum() > 0 else "-" for a, b in edge), f"{np.corrcoef(e, s)[0, 1]:.2f}"])
    text_ += ["Hour by hour, after the last new leader on days with an exact tree: seen / expected (hours), by the size of what was expected.", "", *md(["V, CNY", "hours", "up to 0.5 H", "0.5 to 2", "2 to 5", "above 5", "correlation over the hours"], rows)]
    # ---------------------------------------------------------------- the six cases
    less = r.less
    N, R, now = r.at(0.), r.at(20000., m="RAND-H"), []
    for c in (c for s in SIX for c in C if short(c) == s):
        mis = lambda V: f"{X[V][c]['n']-X[V][c]['kept']:.0f}"
        own = lambda V: "0" if X[V][c]["exact"] else f"{less[5, c, {5000.: 'psi/4', 20000.: 'psi', 80000.: '4 psi'}.get(V) or Path(folder(V, c)).name]:+.1f}"
        now.append([short(c), f"{N[c]['n']-N[c]['kept']:.0f}", *(f"{mis(V)} ({X[V][c]['settled']:.0f}; {own(V)})" for V in V7), " ".join(f"{q['n']-q['kept']}" for q in sorted(R[c]["all"], key=lambda q: q["rep"]))])
    text_ += ["## 3. The six cases, at the values that now exist", "", "Misplaced customers (CNY settled; H of the reported tree less the true tree's on the day's own readings: below 0, the readings prefer the wrong tree; 0: the tree is exact).", "",
              *md(["case", "NOORD", *(f"V = {text(V)}" for V in V7), "RAND-H 1 to 5 at V = 20000's money"], now)]
    low = (312.5, 625., 1250., 2500.)
    inn = [c for c in C if short(c) in SIX]
    err = lambda V, K: sum(X[V][c]["n"]-X[V][c]["kept"] for c in K)
    text_ += [f"In these three cases the four new values leave {sum(not X[V][c]['exact'] for V in low for c in inn)} of {4*len(inn)} days with an error ({', '.join(f'{err(V, inn):.0f}' for V in low)} misplaced at V = {', '.join(map(text, low))}); V = 5000 left {err(5000., inn):.0f} and V = 20000 {err(20000., inn):.0f}.", ""]
    rows = []
    for V in V7:
        if V == 20000.:
            continue
        b = [c for c in C if X[V][c]["kept"] > X[20000.][c]["kept"]]
        w = [c for c in C if X[V][c]["kept"] < X[20000.][c]["kept"]]
        rows.append([text(V), len(b), len(w), " ".join(map(short, b)) or "-", " ".join(map(short, w)) or "-", f"{sum(X[V][c]['kept']-X[20000.][c]['kept'] for c in C):+.0f}", f"{sum(X[V][c]['kept']-X[20000.][c]['kept'] for c in C if short(c) not in SIX):+.0f}"])
    text_ += ["Every M case in which a value does better or worse than V = 20000:", "", *md(["V, CNY", "better", "worse", "the better cases", "the worse cases", "customers, net", "net without the three cases"], rows)]
    seen = [c for c in C if len({X[V][c]["kept"] for V in V7}) > 1]
    rows = [[short(c), *(f"{X[V][c]['n']-X[V][c]['kept']:.0f}" for V in V7), sum(a != b for a, b in zip([X[V][c]["kept"] for V in V7], [X[V][c]["kept"] for V in V7][1:]))] for c in seen]
    text_ += [f"Misplaced customers in the {len(seen)} of 48 cases in which the seven settings do not all agree; the last column counts the steps from one value to the next that change the result:", "", *md(["case", *(text(V) for V in V7), "changes in 6 steps"], rows)]
    O = Path(out)
    O.mkdir(parents=True, exist_ok=True)
    (O/"p0_more.md").write_text("\n".join(["# P0 completed: tables over seven values of the evidence (M cases)", "", "Made by p0_more.py from stored days. The text is in P0_REPORT.md, section 5.", "", *text_]), encoding="utf-8", newline="\n")
    (O/"figdata").mkdir(exist_ok=True)
    for name, h, rows in (("p0_more_leader", head, one), ("p0_more_evidence", ["V", "part", "expected_H_a_day", "seen_H_a_day", "ratio", "lo", "hi"], plot)):
        with open(O/"figdata"/f"{name}.csv", "w", encoding="utf-8", newline="") as g:
            csv.writer(g, lineterminator="\n").writerows([h, *rows])
    print("\n".join(text_))


if __name__ == "__main__":
    main(*sys.argv[1:])
