"""P0 of the study of probing effectiveness: what the stored days say about psi, about the room that is left, and about when orders help.

    python -B p0.py RUNS OUTDIR        needs paper/scripts on the path, RUNS/PAPER_v37/paper_data.json, RUNS/EVID/adopted.json and RUNS/EFFECT/hours.json (hours.py)

Writes OUTDIR/p0_tables.md and OUTDIR/figdata/p0_*.csv (what the figures draw). 96 development cases, adopted settings; no search, no new run.
Accuracy, sums, paired differences and intervals are lib.py's: repetitions averaged within a case first; 95% intervals over the 24 groups (seed, customers)."""
import csv
import json
import sys
from pathlib import Path

import numpy as np

import hours
import lib as L

VALUES = ((0., "NOORD", "5+1", "NOORD"), (5000., "psi/4", "5+1 value x1/4", "PROP"), (20000., "psi", "5+1", "PROP"), (80000., "4 psi", "5+1 value x4", "PROP"))
SETS = (("M", "microgrids"), ("A", "homes"), ("A+M", "all"))
NEAR, AT = .95, .99                                                                 # shares of the power cap


def md(head, rows):
    return ["| "+" | ".join(head)+" |", "|---|"+"---:|"*(len(head)-1), *("| "+" | ".join(map(str, r))+" |" for r in rows), ""]


def ratio(num, den, groups, f=lambda a, b: a/b, draws=20000, seed=813):
    """f(sum num, sum den) and its 95% interval over the groups."""
    G = sorted(set(groups))
    a, b = (np.array([sum(v for v, g in zip(x, groups) if g == h) for h in G], float) for x in (num, den))
    i = np.random.default_rng(seed).integers(0, len(G), (draws, len(G)))
    with np.errstate(all="ignore"):
        B = f(a[i].sum(1), b[i].sum(1))
    B = B[np.isfinite(B)]
    return f(a.sum(), b.sum()), float(np.percentile(B, 2.5)), float(np.percentile(B, 97.5))


def ranks(x):
    """Ranks, ties at their mean."""
    _, i, n = np.unique(x, return_inverse=True, return_counts=True)
    return (np.cumsum(n)-(n-1)/2)[i]


def spearman(x, y, groups, draws=2000, seed=813):
    """Rank correlation and its 95% interval, whole groups drawn."""
    def rho(a, b):
        a, b = ranks(a), ranks(b)
        a, b = a-a.mean(), b-b.mean()
        d = np.sqrt((a*a).sum()*(b*b).sum())
        return float((a*b).sum()/d) if d > 1e-12 else np.nan
    x, y = np.asarray(x, float), np.asarray(y, float)
    G = sorted(set(groups))
    at = {g: [i for i, h in enumerate(groups) if h == g] for g in G}
    rng = np.random.default_rng(seed)
    B = [rho(x[j], y[j]) for j in ([i for g in rng.integers(0, len(G), len(G)) for i in at[G[g]]] for _ in range(draws))]
    B = [b for b in B if b == b]
    return rho(x, y), float(np.percentile(B, 2.5)), float(np.percentile(B, 97.5))


ci = lambda t, d=2, s="+": f"{t[0]:{s}.{d}f} [{t[1]:{s}.{d}f}, {t[2]:{s}.{d}f}]"


class P0:
    def __init__(self, runs, out):
        self.runs, self.out, self.text = runs, Path(out), []
        self.R = L.load(Path(runs)/"PAPER_v37")
        (self.out/"figdata").mkdir(parents=True, exist_ok=True)
        mine = {(r["case"], r["point"], r["method"], r["rep"]): r for r in json.load(open(Path(runs)/"EVID/adopted.json", encoding="utf-8"))["records"]}
        here = {(r["case"], r["point"], r["method"], r.get("rep", 1)): r for r in self.R}
        for k, r in mine.items():                                                   # two readings of the same days
            assert all(here[k][f] == r[f] for f in ("kept", "right", "rb", "cab", "false", "exact", "certified", "false_cert")) and abs(here[k]["settled"]-r["settled"]) < 1e-6, k
        self.H = {}
        for z in json.load(open(Path(runs)/"EFFECT/hours.json", encoding="utf-8")):
            self.H.setdefault((z["method"], z["value"]), {}).setdefault(z["case"], []).append(z)
        self.cases = sorted(self.H["NOORD", 0.])

    def say(self, *x):
        self.text += x

    def data(self, name, head, rows):
        with open(self.out/"figdata"/f"{name}.csv", "w", encoding="utf-8", newline="") as g:
            csv.writer(g, lineterminator="\n").writerows([head, *rows])

    def pick(self, q, m, s, cases=None):
        X = L.pick(self.R, q, m, s)
        return X if cases is None else {c: X[c] for c in X if c in cases}

    def days(self, m, v, s):
        return {c: z for c, z in self.H[m, v].items() if s == "A+M" or z[0]["set"] == s}

    # -------------------------------------------------------------- P0.1
    def accuracy(self):
        rows, plot = [], []
        for s, title in SETS:
            ref = self.pick("5+1", "PROP", s)
            for v, name, q, m in VALUES:
                X = self.pick(q, m, s)
                t, p, a = L.total(X), L.pair(X, ref), L.interval(X)
                rows.append([f"{title}: {name}", t["N"], f"{a[0]:.2f} [{a[1]:.2f}, {a[2]:.2f}]", f"{t['n']-t['kept']:.0f}", f"{t['path']:.1f}", f"{t['behind']:.1f}", f"{t['F1']:.3f}", f"{t['cab']:.0f}/{t['cabs']:.0f}", f"{t['false']:.0f}", f"{t['exact']:.0f}",
                             f"{L.count(t, 'certified')} / {L.count(t, 'false_cert')}", "-" if v == 20000. else ci((p["diff"], p["lo"], p["hi"])), "-" if v == 20000. else f"{p['better']}/{p['worse']}/{p['tied']}"])
                plot.append([s, v, name, t["settled"]/t["N"], *a, t["path"], t["behind"], 100*t["F1"], 100*t["cab"]/t["cabs"], 100*t["exact"]/t["N"]])
            for name, q, m in (("RAND-H", "5+1", "RAND-H"), ("EXC", "5+1", "EXC")):
                X = self.pick(q, m, s)
                t = L.total(X)
                plot.append([s, 20000., name, t["settled"]/t["N"], *L.interval(X), t["path"], t["behind"], 100*t["F1"], 100*t["cab"]/t["cabs"], 100*t["exact"]/t["N"]])
        self.say("## 1. Accuracy at four values of the evidence", "", *md(["cases: setting", "days", "MAST, % [95%]", "misplaced", "complete paths, %", "behind cabinets, %", "F1", "cabinet lines", "false lines", "exact trees", "certified: correct / wrong", "less psi, points [95%]", "better / worse / equal"], rows))
        self.data("p0_accuracy", ["set", "V", "setting", "settled_cny_a_day", "mast", "lo", "hi", "paths", "behind", "f1", "cabinets", "exact"], plot)

    def money(self):
        rows, step = [], []
        for s, title in SETS:
            last = None
            for v, name, q, m in VALUES:
                X, D = self.pick(q, m, s), self.days(m, v, s)
                H = [(h, z["cap"]) for zs in D.values() for z in zs for h in zs[0]["hours"] if z is zs[0]]
                buy = [(h["kw"]/c, h) for h, c in H if h["kw"] > 0]
                t, N = L.total(X), len(X)
                kept, cny = t["kept"], t["settled"]
                if v:
                    med = np.median([x["settled"] for x in X.values()])
                    gain = self.per(X, self.pick("5+1", "NOORD", s)) if L.pair(X, self.pick("5+1", "NOORD", s))["lo"] > 0 else None
                    rows.append([f"{title}: {name}", f"{cny/N:.0f}", f"{med:.0f}", f"{t['kwh_delivered']/N:.0f}", f"{t['orders']/N:.0f}", f"{t['users']/N:.1f}", f"{t['hours']/N:.1f}", f"{100*len([1 for u, _ in buy if u >= AT])/len(buy):.0f}",
                                 f"{100*len([1 for u, _ in buy if u >= NEAR])/len(buy):.0f}", f"{100*np.mean([u for u, _ in buy]):.0f}", f"{cny/t['kwh_delivered']:.2f}", "gain not shown" if gain is None else ci(gain, 0, "")])
                    if last:
                        step.append([f"{title}: {last[2]} to {name}", f"{(cny-last[1])/N:+.0f}", f"{kept-last[0]:+.0f}", "-" if kept-last[0] <= 0 else f"{(cny-last[1])/(kept-last[0]):,.0f}"])
                last = (kept, cny, name)
        self.say("## 2. What was bought", "", *md(["cases: setting", "settled, CNY a day", "median", "delivered, kWh", "orders", "customers", "hours", f"hours at ≥ {AT:.0%} of the cap, %", f"≥ {NEAR:.0%}", "mean share of the cap, %", "CNY a kWh", "CNY for one more customer placed right than NOORD [95%]"], rows),
                 "From one setting to the next (all cases of the set together):", "", *md(["step", "settled, CNY a day", "customers placed right", "CNY for each"], step))

    def excess(self):
        """Money that could not have changed the reported tree, seen afterwards: after the day's last new leader, and in cases whose start was already right."""
        rows = []
        for s, title in SETS:
            S = self.pick("5+0", "PROP", s)
            for v, name, q, m in VALUES[1:]:
                X = self.pick(q, m, s)
                late = [(x["spent_after"] if x["spent_after"] is not None else x["committed"], x["committed"]) for x in X.values()]
                ok, no = ([x["settled"] for c, x in X.items() if bool(S[c]["exact"]) == e] for e in (True, False))
                none = [x["settled"] for c, x in X.items() if not x["leader_changes"]]
                H = [(h["paid"], h["unsure"]) for z in self.days("PROP", v, s).values() for h in z[0]["hours"] if h["kw"] > 0]
                paid = sum(p for p, _ in H)
                rows.append([f"{title}: {name}", f"{100*sum(a for a, _ in late)/sum(b for _, b in late):.0f}", f"{len(none)}", f"{np.mean(none):.0f}" if none else "-", f"{len(ok)}", f"{np.mean(ok):.0f}" if ok else "-", f"{np.mean(no):.0f}",
                             f"{100*sum(p for p, u in H if u < 1)/paid:.0f}"])
        self.say("Was any of it too much? The first columns are known only afterwards, those on the start's errors only with the truth; the last is known in the hour itself.", "",
                 *md(["cases: setting", "money after the day's last new leader, %", "days without a new leader", "their CNY a day", "cases whose start is exact", "their CNY a day", "CNY a day, other cases", "money in hours whose weights sum to less than 1, %"], rows))

    def repeats(self, runs):
        """The same setting run twice: seed 81 with the earlier limits, in P1.3 and again with the cleaned code (CLO81)."""
        rows, P = [], Path(runs)
        old = json.load(open(P/"P13/P13S81/prop_end.json", encoding="utf-8"))
        day = {r["feeder"]: r["splits"]["1"]["days"][0] for r in map(json.loads, open(P/"P13/P13S81/plan.jsonl", encoding="utf-8"))}
        for D in sorted((P/"PIPE/CLO81/jobs").iterdir()):
            e = json.load(open(D/"end.json", encoding="utf-8"))
            c, = e
            d = json.loads(open(D/"day.jsonl", encoding="utf-8").readline())["splits"]["1"]["days"][0]
            a, b = e[c]["meas"]["D"], old[c]["meas"]["D"]
            first = next((h for h in range(24) if (d["hourly"][h]["order"] or {}) != (day[c]["hourly"][h]["order"] or {})), None)
            rows.append([c[13:], "none" if first is None else first, f"{day[c]['settled']:.0f}", f"{d['settled']:.0f}", b["n"]-b["kept"], a["n"]-a["kept"], f"{b['cabs']}", f"{a['cabs']}"])
        self.say("The same setting run twice (seed 81, the earlier limits; only solves that stop on clock time, 20 s for an order and 60 s for a question's tree, can make a difference):", "",
                 *md(["case", "first hour with another order", "CNY, first run", "second", "misplaced, first run", "second", "cabinet lines, first run", "second"], rows))

    def per(self, X, Y):
        """Money for one more customer placed right than in Y: (sum X settled) / (sum kept X - kept Y)."""
        C = sorted(X)
        return ratio([X[c]["settled"] for c in C], [X[c]["kept"]-Y[c]["kept"] for c in C], [L.group(X[c]) for c in C])

    def evidence(self):
        rows, prof = [], []
        for s, title in SETS:
            for m, v, name in (("NOORD", 0., "NOORD"), ("PROP", 5000., "psi/4"), ("PROP", 20000., "psi"), ("PROP", 80000., "4 psi"), ("RAND-H", 20000., "RAND-H"), ("EXC", 20000., "EXC")):
                D = [z for zs in self.days(m, v, s).values() for z in zs]
                at = lambda f, h: np.mean([z["hours"][h][f] for z in D])
                have = [(h["raw"], h["seen"]) for z in D for h in z["hours"] if "raw" in h]
                raw, seen = (sum(x) for x in zip(*have)) if have else (0, 0)
                due, got = (sum(h[f] for z in D for h in z["hours"] if "sum" in h) for f in ("sum", "got"))
                plan = [sum(h.get("plan", 0.) for h in z["hours"]) for z in D]
                early = [sum(h["paid"] for h in z["hours"][:12])/max(1e-9, sum(h["paid"] for h in z["hours"])) for z in D if sum(h["paid"] for h in z["hours"]) > 0]
                rows.append([f"{title}: {name}", *(f"{at('open', h):.1f}" for h in (0, 6, 12, 18, 23)), *(f"{at('unsure', h):.2f}" for h in (0, 12, 23)), f"{np.mean([sum(h['new'] for h in z['hours']) for z in D]):.2f}", "-" if m == "NOORD" or m in ("RAND-H", "EXC") else f"{np.mean(plan):.1f}",
                             "-" if not have else f"{raw/len(D):.1f}", "-" if not have else f"{seen/len(D):.1f}", "-" if not have or not raw else f"{seen/raw:.2f}", *(("-", "-", "-") if not have else (f"{due/len(D):.1f}", f"{got/len(D):.1f}", f"{got/due:.2f}")), "-" if not early else f"{100*np.mean(early):.0f}"])
                for h in range(24):
                    zh = [z["hours"][h] for z in D]
                    prof.append([s, name, h, np.mean([x["open"] for x in zh]), np.mean([x["unsure"] for x in zh]), np.mean([x["kw"] for x in zh]), np.mean([z["cap"] for z in D]), np.mean([x["kw"]/z["cap"] for x, z in zip(zh, D)]), np.mean([x["can"] for x in zh]) if all("can" in x for x in zh) else "",
                                 np.mean([x["paid"] for x in zh]), np.mean([x["new"] for x in zh]), np.mean([x.get("plan", 0.) for x in zh]), np.mean([x["open"] > 0 for x in zh])])
        self.say("## 3. Questions and evidence over the day", "", *md(["cases: setting", "open questions, hour 0", "6", "12", "18", "23", "sum of weights, hour 0", "12", "23", "new leaders a day", "planned gain, H a day", "gap change expected", "seen", "seen / expected", "counted up to the need and with kappa: expected", "seen", "seen / expected", "money spent before noon, %"], rows))
        self.data("p0_hours", ["set", "setting", "hour", "open", "unsure", "kw", "cap", "share_of_cap", "offered_kw", "settled_cny", "new_leader", "planned_gain", "share_with_questions"], prof)

    def split(self):
        """Evidence expected and seen, before and after the day's last new leader: a prediction takes the leader for the true tree."""
        rows = []
        for s, title in SETS[:2]:
            for v, name, q, m in VALUES[1:]:
                E, B = self.pick(q, m, s), {k: [0, 0., 0.] for k in range(3)}
                for c, zs in self.days("PROP", v, s).items():
                    H = zs[0]["hours"]
                    last = max((i for i, h in enumerate(H) if h["new"]), default=-1)
                    for i, h in enumerate(H):
                        if "sum" in h:
                            b = B[0 if i < last else 1 if E[c]["exact"] else 2]
                            b[0], b[1], b[2] = b[0]+1, b[1]+h["sum"], b[2]+h["got"]
                rows.append([f"{title}: {name}", *(x for b in B.values() for x in (b[0], f"{b[1]:.0f}", f"{b[2]:.0f}", f"{b[2]/b[1]:.2f}"))])
        part = ("before the last new leader", "after it, the day's tree exact", "after it, the day's tree with an error")
        self.say("The same (counted up to the need and with kappa; H, all days together) by the part of the day. Every prediction takes the leader for the true tree; the split needs the end of the day and the truth:", "",
                 *md(["cases: setting", *(x for p in part for x in (f"{p}: hours", "expected", "seen", "seen / expected"))], rows))

    def worth(self):
        """The value V at which each hour's own order would just have paid for itself: its cost x m / (sum of w_R times its planned gain)."""
        rows, plot = [], []
        for s, title in SETS:
            for v, name in ((5000., "psi/4"), (20000., "psi"), (80000., "4 psi")):
                E = sorted((h["cost"]*4.6/h["worth"], h["paid"]) for zs in self.days("PROP", v, s).values() for z in zs for h in z["hours"] if h["kw"] > 0 and h.get("worth", 0) > 1e-9)
                none = sum(h["kw"] > 0 and not h.get("worth", 0) > 1e-9 for zs in self.days("PROP", v, s).values() for z in zs for h in z["hours"])
                b, w = np.array([e for e, _ in E]), np.array([p for _, p in E])
                rows.append([f"{title}: {name}", len(E), none, *(f"{np.percentile(b, q):,.0f}" for q in (10, 25, 50, 75, 90)), *(f"{100*w[b > c].sum()/w.sum():.0f}" for c in (312.5, 625, 1250, 2500, 5000))])
                plot += [[s, name, round(e, 2), round(p, 2)] for e, p in E]
        self.say("## 4. At what value would each order just have paid for itself?", "", "V = m psi, CNY. An order with a break-even value above V is not worth its price at V. The right columns give the share of the money that went to such orders.", "",
                 *md(["cases: setting", "orders", "orders with no planned gain", "10% of orders below", "25%", "50%", "75%", "90%", "money above 312.5, %", "625", "1,250", "2,500", "5,000"], rows))
        self.data("p0_break_even", ["set", "setting", "break_even_V", "settled_cny"], plot)

    def solver(self):
        rows = []
        for s, title in SETS:
            for v, name, q, m in VALUES[1:]:
                H = [h for zs in self.days("PROP", v, s).values() for z in zs for h in z["hours"] if "status" in h]
                e = hours.solver(H)
                stop = e["known"]
                t = L.total(self.pick(q, m, s))
                rows.append([f"{title}: {name}", len(H), f"{100*e['proved']/len(H):.0f}", len(stop)+e["unknown"], e["unknown"], f"{np.median(stop):.2f}", f"{np.percentile(stop, 90):.2f}", f"{100*sum(g <= .1 for g in stop)/len(stop):.0f}", sum(g >= 1 for g in stop), f"{t['miqps']:.0f}", f"{t['stopped']:.0f}"])
        self.say("## 5. How the solves ended", "", "Gap: (bound - value) / bound of an order problem stopped at 20 s. The bound is weak, so a large gap does not show a poor order; it shows that the order is not proved. A problem stopped without a finite bound has no known gap: it is counted by itself and is in none of the gap columns.", "",
                 *md(["cases: setting", "order problems", "proved within 1%, %", "stopped at 20 s", "of them without a finite bound: gap unknown", "the known gaps, median", "90%", "known gaps ≤ 0.1, %", "known gaps of 1: no order better than none was found", "tree problems of the day ends", "stopped"], rows))

    def readings(self):
        """cross.py: each final tree's H less the true tree's, on the readings of the day it came from and of the other days of the case."""
        D = {}
        for x in map(json.loads, open(Path(self.runs)/"EFFECT/cross.jsonl", encoding="utf-8")):
            D.setdefault(x["case"], {})[x["day"]] = x["less_true"]
        X = {name: self.pick(q, m, "A+M") for _, name, q, m in VALUES}
        wrong = {c for x in X.values() for c, r in x.items() if not r["exact"]}
        differ = {c for c in self.cases if len({X[k][c]["kept"] for k in ("psi/4", "psi", "4 psi")}) > 1}
        assert set(D) == wrong and all(k in D[c] for c in wrong for k in X if c in differ or not X[k][c]["exact"]), (len(D), len(wrong))
        rows = []
        for s, title in SETS:
            for name, x in X.items():
                v = [D[c][name][name] for c, r in x.items() if not r["exact"] and s in ("A+M", r["set"])]
                assert all(abs(D[c][name][name]) < 1e-6 for c, r in x.items() if name in D.get(c, {}) and r["exact"])
                rows.append([f"{title}: {name}", len(v), sum(a < 0 for a in v), sum(a > 0 for a in v), f"{np.median(v):.2f}", f"{min(v):.2f}", f"{max(v):.2f}", sum(abs(a) < 1 for a in v)])
        self.say("## 6. Errors of the readings or of the search?", "", "H (fit and the price of lines together) of the reported tree less H of the true tree, on the readings of its own day, for every reported tree that is not exact (the truth is needed, so this is a diagnosis only). "
                 "Below 0: the readings prefer the wrong tree, and no better search by H could have found the right one. Above 0: the search missed the better true tree.", "",
                 *md(["cases: setting", "trees with an error", "readings prefer the wrong tree", "search missed the true tree", "median", "lowest", "highest", "closer than 1"], rows))
        P, N = (self.pick("5+1", m, "M") for m in ("PROP", "NOORD"))
        miss = [c for c, r in N.items() if not r["exact"] and D[c]["NOORD"]["NOORD"] > 0]
        best = {c: dict(r, kept=r["n"]) if c in miss else r for c, r in N.items()}
        a, b = L.pair(P, N), L.pair(P, best)
        lost = lambda X: sum(r["n"]-r["kept"] for r in X.values())
        self.say(f"NOORD in M: the search missed the better true tree in {len(miss)} cases, with {lost({c: N[c] for c in miss})} of its {lost(N)} misplaced customers (PROP has {lost({c: P[c] for c in miss})} in them). Had NOORD found the true tree in all of them, PROP's gain over it would be "
                 f"{b['diff']:+.2f} points [{b['lo']:+.2f}, {b['hi']:+.2f}] and not {a['diff']:+.2f}: at most {100*(1-b['diff']/a['diff']):.0f}% of the gain can come from the search, the rest from what the orders add to the readings.", "")
        rows, mis = [], lambda r: f"{r['n']-r['kept']:.0f}"
        H = self.pick("5+1", "RAND-H", "A+M")
        for c in self.cases:
            if c not in differ:
                continue
            other = {name: D[c][name] for name in X}
            rows.append([c[13:], *(mis(X[k][c]) for k in X), " ".join(str(int(r["n"]-r["kept"])) for r in sorted(H[c]["all"], key=lambda r: r["rep"])), *(f"{other[k]['psi']:+.2f}" for k in X), *(f"{other[k]['psi/4']:+.2f}" for k in X)])
        self.say("The cases in which the three settings differ. Misplaced customers, RAND-H's five repetitions (the same money, other offers), and the two trees less the true one on the readings of every day of the case:", "",
                 *md(["case", *(f"misplaced: {k}" if k == "NOORD" else k for k in X), "RAND-H 1 to 5", *(f"psi's tree on the day of {k}" if k == "NOORD" else k for k in X), *(f"psi/4's tree on the day of {k}" if k == "NOORD" else k for k in X)], rows))

    # -------------------------------------------------------------- P0.2
    def room(self):
        rows, rel = [], []
        for s, title in SETS:
            P = self.pick("5+1", "PROP", s)
            C = sorted(P)
            g = [L.group(P[c]) for c in C]
            for name, q, m in (("5 ordinary days", "5+0", "PROP"), ("6 ordinary days", "6+0", "PROP"), ("NOORD", "5+1", "NOORD"), ("RAND-H", "5+1", "RAND-H"), ("EXC", "5+1", "EXC"), ("RAND-F", "5+1", "RAND-F"), ("8 ordinary days", "8+0", "PROP")):
                X = self.pick(q, m, s)
                t, p = L.total(X), L.pair(P, X)
                err, mine = [X[c]["n"]-X[c]["kept"] for c in C], [P[c]["n"]-P[c]["kept"] for c in C]
                r = ratio(mine, err, g, lambda a, b: 100*(1-a/b))
                path = ratio([P[c]["n"]-P[c]["right"] for c in C], [X[c]["n"]-X[c]["right"] for c in C], g, lambda a, b: 100*(1-a/b))
                rows.append([f"{title}: {name}", f"{t['mast']:.2f}", f"{sum(err):.1f}", f"{sum(e < 1e-9 for e in err)} of {len(C)}", ci((p["diff"], p["lo"], p["hi"])), ci(r, 0, ""), f"{t['path']:.1f}", ci(path, 0, ""), f"{p['better']}/{p['worse']}/{p['tied']}"])
                rel.append([s, name, t["mast"], sum(err), p["diff"], p["lo"], p["hi"], *r])
        self.say("## 7. The room that is left, and how much of it PROP closes", "", "Fewer errors: 100 (1 - PROP's misplaced customers / the row's). Negative: PROP has more.", "",
                 *md(["cases: compared with", "its MAST, %", "misplaced", "cases without an error", "PROP less it, points [95%]", "fewer misplaced with PROP, % [95%]", "its complete paths, %", "fewer wrong paths with PROP, % [95%]", "better / worse / equal"], rows))
        self.data("p0_room", ["set", "compared_with", "mast", "misplaced", "diff", "lo", "hi", "fewer", "fewer_lo", "fewer_hi"], rel)

    def signs(self):
        """What goes with a gain, case by case. Before the day: known to the algorithm at hour 0. With the truth: a diagnosis only."""
        P, N, R, E, S = (self.pick(q, m, "A+M") for q, m in (("5+1", "PROP"), ("5+1", "NOORD"), ("5+1", "RAND-H"), ("5+1", "EXC"), ("5+0", "PROP")))
        I = {}
        for c in self.cases:
            z, r = self.H["PROP", 20000.][c][0], self.H["NOORD", 0.][c][0]
            gaps, e, p = z["first"]["gaps"], z["first"]["expect"] or {}, z["first"]["passive"] or {}
            w = {k: 2/(1+np.exp(g/2)) for k, g in gaps.items()}
            I[c] = {"set": z["set"], "layout": z["layout"], "open questions": len(gaps), "sum of weights": sum(w.values()), "closest gap": min(gaps.values(), default=4.6), "evidence still needed": sum(4.6-g for g in gaps.values()),
                    "passive evidence an hour": float(np.median([p[k] for k in gaps if k in p])) if p else 0., "planned gain of the first order": z["hours"][0].get("plan", 0.), "customers": z["n"],
                    "kW offered at hour 0": r["hours"][0].get("can", np.nan), "kW offered, mean of the day": float(np.mean([h.get("can", np.nan) for h in r["hours"]])),
                    "misplaced at the start": S[c]["n"]-S[c]["kept"], "misplaced with NOORD": N[c]["n"]-N[c]["kept"],
                    "gain over NOORD": P[c]["kept"]-N[c]["kept"], "gain over RAND-H": P[c]["kept"]-R[c]["kept"], "gain over EXC": P[c]["kept"]-E[c]["kept"], "settled": P[c]["settled"]}
        before = ("open questions", "sum of weights", "closest gap", "evidence still needed", "passive evidence an hour", "planned gain of the first order", "customers", "kW offered at hour 0", "kW offered, mean of the day")
        truth = ("misplaced at the start", "misplaced with NOORD")
        rows = []
        for s, title in SETS:
            C = [c for c in self.cases if s in ("A+M", I[c]["set"])]
            g = [L.group(S[c]) for c in C]
            for k in before+truth:
                x = [I[c][k] for c in C]
                if any(v != v for v in x) or len(set(x)) < 2:
                    continue
                rows.append([f"{title}: {k}", "before the day" if k in before else "with the truth", *(ci(spearman(x, [I[c][y] for c in C], g)) for y in ("misplaced at the start", "gain over NOORD", "gain over RAND-H", "gain over EXC"))])
        self.say("## 8. What goes with a gain", "", "Rank correlation over the cases, with its 95% interval over the groups.", "", *md(["cases: indicator", "known", "with the start's errors", "with the gain over NOORD", "over RAND-H", "over EXC"], rows))
        rows, strata = [], []
        cut = {"misplaced at the start": ((0, 0), (1, 2), (3, 5), (6, 99)), "sum of weights": None, "open questions": None, "misplaced with NOORD": ((0, 0), (1, 2), (3, 99))}
        for s, title in SETS:
            for k, edges in cut.items():
                C = [c for c in self.cases if s in ("A+M", I[c]["set"])]
                if edges is None:
                    q = np.percentile([I[c][k] for c in C], (0, 25, 50, 75, 100))
                    edges = [(q[i] if i == 0 else np.nextafter(q[i], 1e9), q[i+1]) for i in range(4)]
                for lo, hi in edges:
                    D = [c for c in C if lo <= I[c][k] <= hi]
                    if not D:
                        continue
                    f = lambda X: {c: X[c] for c in D}
                    n = sum(P[c]["n"] for c in D)
                    p = {y: L.pair(f(P), f(X)) for y, X in (("NOORD", N), ("RAND-H", R), ("EXC", E))}
                    err = {y: sum(X[c]["n"]-X[c]["kept"] for c in D) for y, X in (("start", S), ("NOORD", N), ("RAND-H", R), ("EXC", E), ("PROP", P))}
                    label = f"{lo:.0f}" if lo == hi else f"{lo:.0f} to {hi:.0f}" if k != "sum of weights" else f"{lo:.1f} to {hi:.1f}"
                    label = label.replace(" to 99", " or more")
                    rows.append([f"{title}: {k}", "before the day" if k in before else "with the truth", label, len(D), f"{100-100*err['start']/n:.2f}", *(f"{err[y]:.1f}" for y in ("start", "NOORD", "RAND-H", "EXC", "PROP")), *(ci((p[y]["diff"], p[y]["lo"], p[y]["hi"])) for y in ("NOORD", "RAND-H", "EXC")), f"{sum(P[c]['settled'] for c in D)/len(D):.0f}"])
                    strata.append([s, k, label, len(D), *(err[y]/len(D) for y in ("start", "NOORD", "RAND-H", "EXC", "PROP")), *(v for y in ("NOORD", "RAND-H", "EXC") for v in (p[y]["diff"], p[y]["lo"], p[y]["hi"]))])
        self.say("The same in classes (customers misplaced in all the cases of the class; for the indicators known before the day, quarters of the cases):", "",
                 *md(["cases: indicator", "known", "class", "cases", "MAST of the start, %", "misplaced: start", "NOORD", "RAND-H", "EXC", "PROP", "PROP less NOORD, points [95%]", "less RAND-H", "less EXC", "settled, CNY a day"], rows))
        self.data("p0_classes", ["set", "indicator", "class", "cases", "start", "NOORD", "RAND-H", "EXC", "PROP", *(f"{y}_{k}" for y in ("NOORD", "RAND-H", "EXC") for k in ("diff", "lo", "hi"))], strata)
        keys = [k for k in next(iter(I.values())) if k not in ("set", "layout")]
        self.data("p0_cases", ["case", "set", "layout", *keys], [[c[13:], I[c]["set"], I[c]["layout"], *(round(float(I[c][k]), 4) for k in keys)] for c in self.cases])
        rows = []
        for x in ("M0", "M1", "M2s", "M2p", "N0", "A1", "A2s2", "A2p"):
            D = [c for c in self.cases if I[c]["layout"] == x]
            err = {y: sum(X[c]["n"]-X[c]["kept"] for c in D) for y, X in (("start", S), ("NOORD", N), ("RAND-H", R), ("EXC", E), ("PROP", P))}
            m = lambda k: np.mean([I[c][k] for c in D])
            rows.append([x, len(D), P[D[0]]["n"], f"{m('open questions'):.1f}", f"{m('sum of weights'):.1f}", "-" if x[0] != "M" else f"{m('kW offered, mean of the day'):.0f}", f"{max(1, round(.2*P[D[0]]['n']))}", *(f"{err[y]:.1f}" for y in ("start", "NOORD", "RAND-H", "EXC", "PROP")), f"{m('settled'):.0f}"])
        self.say("By layout (12 cases each):", "", *md(["layout", "cases", "customers", "open questions at hour 0", "sum of weights", "kW offered, mean", "cap, kW", "misplaced: start", "NOORD", "RAND-H", "EXC", "PROP", "settled, CNY a day"], rows))

    def make(self):
        self.say("# P0: tables", "", "Made by p0.py from the stored days; 96 development cases, seeds 81 to 86, adopted settings. The text is in P0_REPORT.md.", "")
        for f in (self.accuracy, self.money, self.excess, self.evidence, self.split, self.worth, self.solver, lambda: self.repeats(self.runs), self.readings, self.room, self.signs):
            f()
        (self.out/"p0_tables.md").write_text("\n".join(self.text), encoding="utf-8", newline="\n")
        print("p0_tables.md", len(self.text), "lines;", len(list((self.out/"figdata").glob("p0_*.csv"))), "csv files")


if __name__ == "__main__":
    P0(sys.argv[1], sys.argv[2]).make()
