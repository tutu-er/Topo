"""The readings of P1 to P3 (EXPERIMENTS.md, "Probing effectiveness and spending"), written before any of their days was run.

    python -B eff_read.py collect RUNS OUT.json GROUP [GROUP ...]       the records and the hours of finished groups (needs the code: ptid, paper/scripts/collect.py)
    python -B eff_read.py read P1|P2|P3 RUNS OUTDIR REC.json [...] [--seeds 81]        the tables, from those files and the stored records (PAPER_v37, EFFECT/hours.json)
    python -B eff_read.py rehearse RUNS OUTDIR                          the same tables from stored days alone, against published numbers

Accuracy, sums, paired differences and intervals are the paper's (collect.adopted_day, lib.py). NEAR: a setting is practically comparable with the reference when the whole 95% interval of its
paired difference in MAST lies above -NEAR points (the limit registered for the first study of psi)."""
import csv
import json
import os
import sys
from collections import Counter
from statistics import median
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import hours  # noqa: E402
from validation import settings  # noqa: E402
from validation.values import DEFAULT, experiment, point, tag, text  # noqa: E402

NEAR, MATCH = .5, (.95, 1.05)
MATCHING = ("**How the money is matched.** The target of an hour is PROP's settled money of that hour plus what the rule's earlier hours left of their targets (the carry). One hour of a rule can therefore settle more than PROP did in that hour, but the rule's money from the "
            "start of the day to any hour is never above PROP's. Orders are placed only in hours in which PROP placed orders; what is left after the last of them is not spent. *Ratio of a day:* one rule day's settled money over that of the PROP day it was planned from (RAND-H: "
            "five days in a case). *Ratio of a case:* the mean settled money of its repetitions over PROP's. The registered limit is on the days, the second reading on the cases.")
LOW = (19.53125, 78.125)                                                            # added after P1 was read (groups EFVb81, EFVb8286): in the tables when their records are given
GRID = (0., *LOW, 312.5, 625., 1250., 2500., 5000., 20000., 80000.)
STORED = {0.: ("5+1", "NOORD"), 5000.: ("5+1 value x1/4", "PROP"), 20000.: ("5+1", "PROP"), 80000.: ("5+1 value x4", "PROP")}       # of the M cases' eight settings, those that exist
RULES, REPS = ("RAND-H", "EXC"), {"RAND-H": [1, 2, 3, 4, 5], "EXC": [1]}
GIVEN, DAYS = (0., 5000., 20000., 80000.), ("NOORD", "psi/4", "psi", "4 psi")       # the stored settings and their names in cross.py


# ------------------------------------------------------------------ collect
def collect(runs, out, groups):
    import collect as C
    import hours as H
    C.RUNS = runs
    R, Z, n, seen = [], [], Counter(), set()
    for g in groups:
        x = 4 if g.startswith("EFD") else 5
        for i, D in sorted(C.jobs(g, "the study of probing effectiveness").items()):
            if i.startswith("start_"):
                r, = (json.loads(t) for t in open(os.path.join(D, "start.jsonl"), encoding="utf-8") if t.strip())
                s = r["splits"]["1"]["start"]
                full = C.K.start_check(open(os.path.join(D, "..", "PROP_psi20000"+i[5:], "wrong.log"), encoding="utf-8").read())
                R.append(C.rec(r["feeder"], f"{x}+0", "PROP", s["tree"], **C.certs(r["feeder"], s["tree"], s["certified"], full), solver=C.solves(s["solve_log"]), seconds=r["splits"]["1"]["seconds"]))
                n["starts"] += 1
                continue
            r, = settings.read(open(os.path.join(D, "day.jsonl"), encoding="utf-8").read())
            m, rep, psi = settings.of_job(i)
            name, e = r["feeder"], json.load(open(os.path.join(D, "end.json"), encoding="utf-8"))[r["feeder"]]
            V = settings.value_in(g, m, psi)                                       # of the job's name, exactly; the row must hold the same number (check_day)
            settings.check_day(r, g, m, name, rep, psi)
            settings.check_end(e, r, f"{g} {i}")
            k = experiment(x, m, rep, V, name)
            if not i.endswith("_"+C.short(name)) or r["splits"]["1"]["hours"] != 24*(x+1) or k in seen:
                raise settings.Refused(f"{g} {i}: another case, other days, or {k} twice")
            seen.add(k)
            if m == "NOORD":
                R.append(dict(C.dual(e, name, f"{x}+1", "NOORD", day=r["splits"]["1"]["days"][0])))
            else:
                R.append(C.adopted_day(D, name, point(x, V), m, rep, V))
            if m in RULES:
                R[-1]["plan_cny"] = sum(r["splits"]["1"]["baseline"]["plan"].values())                 # the settled money of the PROP day it was planned from: says in the tables which PROP day it belongs to
            z = H.day(r, m, rep, 0. if m == "NOORD" else V)
            z.pop("start")
            Z.append(dict(z, x=x))
            n[f"{g} {m}"] += 1
    Path(out).write_text(json.dumps(dict(records=R, hours=Z)), encoding="utf-8", newline="\n")
    print(dict(n))


# ------------------------------------------------------------------ read
def plans(stored, adopted):
    """The stored days of the rules, each with its settled money over the PROP day's it was planned from: the paper's records do not hold this ratio, the evidence package's do. Refused when the two do not describe the same day."""
    key = lambda r: (r["case"], r["method"], r["point"], r.get("rep", 1))
    E, out = {key(r): r for r in adopted if "spend_ratio" in r}, []
    for r in stored:
        if r["method"] in RULES and r["point"] == "5+1":
            e = E.get(key(r))
            if e is None or any(e[k] != r[k] for k in ("settled", "kwh_delivered", "kept")):
                raise settings.Refused(f"{key(r)}: no such day in the evidence package, or another one")
            r = dict(r, spend_ratio=e["spend_ratio"])
        out.append(r)
    return out


def ratios(P, B):
    """Settled money of a rule over PROP's: ({case: [the ratio of each of its days]}, {case: the ratio of the case, its repetitions' mean}). A case in which PROP spent nothing has none."""
    days = {c: [r["settled"]/P[c]["settled"] for r in B[c]["all"]] for c in P if P[c]["settled"] > 0}
    return days, {c: sum(d)/len(d) for c, d in days.items()}


class Read:
    def __init__(self, runs, files, seeds):
        import lib as L
        self.L, self.seeds, self.text, self.csv = L, seeds, [], {}
        self.R = [r for r in L.load(Path(runs)/"PAPER_v37") if r["set"] == "M"]
        self.R = plans(self.R, json.load(open(Path(runs)/"EVID/adopted.json", encoding="utf-8"))["records"])
        Z = [dict(z, x=5) for z in json.load(open(Path(runs)/"EFFECT/hours.json", encoding="utf-8")) if z["set"] == "M"]
        for V, (q, m) in STORED.items():                                           # the stored days under this study's names
            if V:
                self.R += [dict(r, point=point(5, V)) for r in self.R if (r["point"], r["method"]) == (q, m)]
        self.R += [dict(r, point=point(5, 20000.)) for r in self.R if r["point"] == "5+1" and r["method"] in RULES]
        for f in files:
            x = json.load(open(f, encoding="utf-8"))
            self.R, Z = self.R+x["records"], Z+x["hours"]
        once = Counter((r["case"], r["method"], r["point"], r.get("rep", 1)) for r in self.R if r["point"].split(" ")[0][-2:] == "+1")
        if any(k > 1 for k in once.values()):
            raise settings.Refused(f"records given twice: {[q for q, k in once.items() if k > 1][:3]}")
        self.less = {}                                                             # (ordinary days, case, day): the day's wrong tree less the true tree, H on the day's own readings (cross.py; item 4 of the readings)
        for f in ("cross.jsonl", "own_BMK.jsonl", "own_P1.jsonl", "own_P2.jsonl", "own_P3.jsonl"):
            if (Path(runs)/"EFFECT"/f).exists():
                self.less.update({(4 if "P3" in f else 5, z["case"], z["day"]): z["less_true"][z["day"]] for z in map(json.loads, open(Path(runs)/"EFFECT"/f, encoding="utf-8"))})
        self.H = {}
        for z in Z:
            if z["seed"] in seeds:
                self.H.setdefault((z["x"], z["method"], z["value"]), []).append(z)

    def pick(self, q, m="PROP"):
        X = self.L.pick(self.R, q, m, "M", self.seeds)
        if len(X) != 8*len(self.seeds):
            raise settings.Refused(f"{q} {m}: {len(X)} cases, must be {8*len(self.seeds)}")
        for c, a in X.items():
            if sorted(r.get("rep", 1) for r in a["all"]) != REPS.get(m, [1]):
                raise settings.Refused(f"{q} {m} {c}: repetitions {sorted(r.get('rep', 1) for r in a['all'])}, must be {REPS.get(m, [1])}")
        return X

    def paired(self, V, x, m):
        """A rule's days at V with PROP's days at the same V. Refused unless each was planned from exactly this PROP day: its targets add up to this day's settled money (the stored days hold the ratio to it)."""
        B, P = self.at(V, x, m), self.at(V, x)
        for c, a in B.items():
            for r in a["all"]:
                plan = r["plan_cny"] if "plan_cny" in r else r["settled"]/r["spend_ratio"] if r.get("spend_ratio") else None
                if plan is None and P[c]["settled"] > 0. or plan is not None and abs(plan-P[c]["settled"]) > 1e-6*max(1., plan):
                    raise settings.Refused(f"{m} {r.get('rep', 1)} {c}, V = {text(V)}: planned from {plan} CNY, PROP's day at this V settled {P[c]['settled']}")
        return B

    def at(self, V, x=5, m="PROP"):
        return self.pick(f"{x}+1", "NOORD") if V == 0 else self.pick(point(x, V), m)

    def ci(self, p, d=2):
        return f"{p['diff']:+.{d}f} [{p['lo']:+.{d}f}, {p['hi']:+.{d}f}] {p['better']}/{p['worse']}/{p['tied']}"

    def fewer(self, X, Y):
        """Errors that X avoids of Y's, %: 100 (1 - misplaced in X / misplaced in Y), 95% interval over the groups."""
        from p0 import ratio
        C = sorted(X)
        r = ratio([X[c]["n"]-X[c]["kept"] for c in C], [Y[c]["n"]-Y[c]["kept"] for c in C], [self.L.group(X[c]) for c in C], lambda a, b: 100*(1-a/b))
        return f"{r[0]:.0f} [{r[1]:.0f}, {r[2]:.0f}]"

    def counts(self, X, Y):
        """Sums over the cases of X less those of Y, 95% interval over the groups: cabinet lines found, found and certified, certified wrongly, trees without error."""
        from p0 import ratio
        C = sorted(X)
        g = [self.L.group(X[c]) for c in C]
        return ["{:+.1f} [{:+.1f}, {:+.1f}]".format(*ratio([float(X[c][f]) for c in C], [float(Y[c][f]) for c in C], g, lambda a, b: a-b)) for f in ("cab", "certified", "false_cert", "exact")]

    def own(self, X, V, x=5, m="PROP"):
        """{(case, repetition): H of its tree less H of the true tree} for the trees of X with an error. Above 0: the search missed the better true tree."""
        out = {}
        for c, a in X.items():
            for r in a["all"]:
                if not r["exact"]:
                    k, short = r.get("rep", 1), "_".join(c.split("_")[i] for i in (3, 4, 6))        # main_edp_dev_M2p_0_n74_s81: M2p_0_s81
                    day = DAYS[GIVEN.index(V)] if x == 5 and m == "PROP" and V in GIVEN else "NOORD_"+short if V == 0 else f"{m}{k if m in RULES else ''}{'' if (x, V) == (5, 20000.) else '_'+tag(V)}_{short}"
                    out[c, k] = self.less[x, c, day]
        return out

    def found(self, X, own):
        """X without the days whose search missed the true tree: each case averaged over its other repetitions; a case that has none is left out."""
        out = {}
        for c, a in X.items():
            rs = [r for r in a["all"] if own.get((c, r.get("rep", 1)), 0) <= 0]
            if rs:
                out[c] = dict(a, **{k: sum(r[k] for r in rs)/len(rs) for k in ("kept", "right")})
        return out

    def table(self, title, head, rows, name=None):
        self.text += [f"### {title}", "", "| "+" | ".join(head)+" |", "|---|"+"---:|"*(len(head)-1), *("| "+" | ".join(map(str, r))+" |" for r in rows), ""]
        if name:
            self.csv[name] = [head, *rows]

    def accuracy(self, title, rows, ref=None, name=None):
        """rows: [(label, records)]; ref: the records every row is compared with."""
        L, out = self.L, []
        for label, X in rows:
            t, a = L.total(X), L.interval(X)
            err = t["n"]-t["kept"]
            p = None if ref is None or X is ref else L.pair(X, ref)
            out.append([label, f"{a[0]:.2f} [{a[1]:.2f}, {a[2]:.2f}]", f"{err:.1f}", f"{t['path']:.1f}", f"{t['behind']:.1f}", f"{t['cab']:.1f}/{t['cabs']:.0f}", f"{t['F1']:.3f}", f"{t['missed']:.1f}", f"{t['false']:.1f}", f"{t['exact']:.1f}",
                        f"{L.count(t, 'certified', '.1f')} / {L.count(t, 'false_cert', '.1f')}", "-" if p is None else self.ci(p), f"{t['stopped']}/{t['miqps']}"])
        self.table(title, ["", "MAST, % [95%]", "misplaced", "complete paths, %", "behind cabinets, %", "cabinet lines", "F1", "true lines missed", "false lines", "exact trees", "certified: correct / wrong",
                           "less the reference, points, better/worse/equal", "tree problems stopped"], out, name)
        S = [r.get("solver") or {} for _, X in rows for a in X.values() for r in a["all"]]
        k, none = sum(s.get("stopped", 0) for s in S), sum(s.get("unknown_gap", 0) for s in S)
        silent = sum(s.get("stopped", 0) for s in S if "unknown_gap" not in s)
        most = max((s["max_gap"] for s in S if s.get("stopped", 0) > s.get("unknown_gap", 0)), default=None)
        self.text += [f"Of the {k} stopped tree problems, {k-none-silent} have a known gap and {none} an unknown one"+(f"; for {silent} the stored record does not say." if silent else ".")
                      + ("" if most is None else f" Largest known gap: {most:.2f} H."), ""]

    def spending(self, title, rows, name=None):
        """rows: [(label, x, method, V)]"""
        import numpy as np
        out = []
        for label, x, m, V in rows:
            X, D = self.at(V, x, m), self.H[x, m, V]
            k = len(D)
            H = [(h["kw"]/z["cap"], h) for z in D for h in z["hours"]]
            buy = [u for u, h in H if h["kw"] > 0]
            t = self.L.total(X)
            out.append([label, f"{t['settled']/t['N']:.0f}", f"{np.median([r['settled'] for r in X.values()]):.0f}", f"{t['kwh_delivered']/t['N']:.0f}", f"{t['orders']/t['N']:.0f}", f"{t['users']/t['N']:.1f}", f"{t['hours']/t['N']:.1f}",
                        sum(all(h["kw"] == 0 for h in z["hours"]) for z in D), f"{100*np.mean(buy):.0f}" if buy else "-", f"{100*np.mean([u >= .95 for u in buy]):.0f}" if buy else "-",
                        *(f"{sum(z['hours'][h]['open'] for z in D)/k:.1f}" for h in (0, 12, 23)), f"{sum(h['new'] for _, h in H)/k:.2f}"])
        self.table(title, ["", "settled, CNY a day", "median", "delivered, kWh", "orders", "customers", "hours", "days without an order", "mean share of the cap, %", "hours at 95% of the cap or more, %", "open questions, hour 0", "12", "23", "new leaders a day"], out, name)
        out = []
        for label, x, m, V in rows:
            e = hours.solver([h for z in self.H[x, m, V] for h in z["hours"]])
            if e["problems"]:
                g = e["known"]
                out.append([label, e["problems"], f"{100*e['proved']/e['problems']:.0f}", len(g), *(f"{100*np.percentile(g, q):.0f}" if g else "-" for q in (50, 90)), sum(v >= 1 for v in g), f"{e['unknown']} ({100*e['unknown']/e['problems']:.0f}%)", e["other"]])
        self.table(title.replace("what was bought", "how PROP's order problems ended"), ["", "order problems", "proved within 1%, %", "stopped, gap known", "median of the known gaps, %", "90% of them below, %", "known gaps of 100%: no order better than none was found", "stopped without a finite bound: gap unknown",
                   "of the stopped, ended by the solver's own failure and not by time"], out, name and name+"_solver")
        self.text += ["RAND-H draws its offers and solves nothing; the two problems that EXC solves in an hour are counted by matched.py.", ""] if any(m in RULES for _, _, m, _ in rows) else []

    # -------------------------------------------------------------- P1
    def P1(self, grid=GRID):
        from p0 import ratio
        L, ref = self.L, self.at(20000.)
        none = [V for V in LOW if V in grid and not any(r["point"] == point(5, V) for r in self.R)]
        grid = tuple(V for V in grid if V not in none)
        if none:
            self.text += ["Without the records of V = "+" and ".join(map(text, none))+" (not given).", ""]
        X = {V: self.at(V) for V in grid}
        lab = lambda V: "NOORD" if V == 0 else f"V = {text(V)}"
        self.accuracy("P1: accuracy at every value of the evidence (reference: V = 20,000)", [(lab(V), X[V]) for V in grid], ref, "p1_accuracy")
        self.spending("P1: what was bought", [(lab(V), 5, "PROP" if V else "NOORD", V) for V in grid if V], "p1_spending")
        own, rows = {V: self.own(X[V], V) for V in grid}, []
        for V, v in own.items():
            a = sorted(v.values())
            rows.append([lab(V), len(a), sum(u < 0 for u in a), sum(u > 0 for u in a), *([f"{(a[(len(a)-1)//2]+a[len(a)//2])/2:+.1f}", f"{a[0]:+.1f}", f"{a[-1]:+.1f}"] if a else "---")])
        self.table("P1: the trees with an error, scored against the true tree on their own readings (H less the truth's)", ["", "trees with an error", "the readings prefer the wrong tree", "the search missed the true tree", "median", "lowest", "highest"], rows, "p1_errors")
        miss = {c for (c, _), v in own[0.].items() if v > 0}
        C, rows = sorted(ref), []
        G = [L.group(ref[c]) for c in C]
        for a, b in zip(grid, grid[1:]):
            d, p = L.pair(X[b], X[a]), L.pair(X[b], X[a], "right")
            cny = [X[b][c]["settled"]-(X[a][c]["settled"] if a else 0.) for c in C]
            kept = [X[b][c]["kept"]-X[a][c]["kept"] for c in C]
            r = ratio(cny, kept, G) if sum(kept) > 0 else None
            rows.append([f"{lab(a)} to {lab(b)}", f"{sum(cny)/len(C):+.0f}", f"{sum(kept):+.0f}", self.ci(d), self.ci(p), "-" if r is None else f"{r[0]:,.0f}", "improves" if d["lo"] > 0 else "gets worse" if d["hi"] < 0 else "no change shown"])
        self.table("P1: from one setting to the next", ["step", "settled, CNY a day", "customers placed right", "MAST, points", "complete paths, points", "CNY for each more customer placed right", "the step"], rows, "p1_steps")
        rows, count = [], lambda V, f: "{:+.0f} [{:+.0f}, {:+.0f}]".format(*ratio([float(X[V][c][f]) for c in C], [float(ref[c][f]) for c in C], G, lambda a, b: a-b))
        for V in grid:
            if V != 20000.:
                rows.append([lab(V), *(count(V, f) for f in ("certified", "cab", "exact"))])
        self.table("P1: counts less those of V = 20,000 [95%] (added after the results were seen)", ["", "cabinet lines found and certified", "cabinet lines found", "trees without error"], rows, "p1_counts")
        rows = []
        for V in grid[1:]:
            K = {"all": C, "start without error": [c for c in C if self.pick("5+0")[c]["exact"]], "start with errors": [c for c in C if not self.pick("5+0")[c]["exact"]]}
            gain = L.pair(X[V], X[0.])
            r = ratio([X[V][c]["settled"] for c in C], [X[V][c]["kept"]-X[0.][c]["kept"] for c in C], G)
            f = lambda Y: {c: y for c, y in Y.items() if c not in miss}
            rows.append([lab(V), self.ci(gain), self.ci(L.pair(f(X[V]), f(X[0.]))), self.fewer(X[V], X[0.]), f"{r[0]:,.0f} [{r[1]:,.0f}, {r[2]:,.0f}]" if gain["lo"] > 0 else "gain not shown", *(f"{sum(X[V][c]['settled'] for c in k)/max(1, len(k)):.0f} ({len(k)})" for k in K.values())])
        self.table("P1: gain over NOORD and its price", ["", "MAST, points", f"the same without the {len(miss)} cases in which NOORD's search missed the true tree", "fewer misplaced, % [95%]", "CNY for each more customer placed right [95%]", "settled, all cases", "cases whose start has no error (the truth is needed to know)", "the others"], rows, "p1_gain")
        days = {d: self.pick(f"{d}+0") for d in (6, 8)}
        self.table("P1: five ordinary days and one day at each setting, less ordinary days only", ["", *(f"less {d} ordinary days ({L.total(Y)['n']-L.total(Y)['kept']:.0f} misplaced), MAST, points" for d, Y in days.items())],
                   [[lab(V), *(self.ci(L.pair(X[V], Y)) for Y in days.values())] for V in grid], "p1_ordinary")
        low = next(V for V in grid if V)
        h = [(h["cost"], 4.605170186*h["cost"]/h["worth"]) for z in self.H[5, "PROP", low] for h in z["hours"] if h["kw"] > 0 and h.get("worth")]          # an hour's price, and the V at which its orders would just pay on average
        self.text += [f"Of the money at V = {text(low)}, the share in hours whose orders pay on average at a lower V: "+", ".join(f"V = {low/k:.10g}: {100*sum(c for c, v in h if v <= low/k)/sum(c for c, _ in h):.0f}%" for k in (2, 4, 8, 16))+" (added after the results were seen).", ""]
        out = []
        for limit in (NEAR, NEAR/2):
            near = [V for V in grid if V and (V == 20000. or L.pair(X[V], ref)["lo"] > -limit and L.pair(X[V], ref, "right")["hi"] >= 0)]
            first = next(V for V in grid if V and all(W in near for W in grid if V <= W <= 20000.))
            t = L.total(X[first])
            out.append(first)
            self.text += [f"{'**Lowest setting practically comparable with V = 20,000**' if limit == NEAR else 'With half that limit'} (it and every setting up to 20,000: the MAST interval above -{limit} points, complete paths not shown worse): "
                          f"V = {text(first)}, {t['settled']/len(C):.0f} CNY a day, {t['n']-t['kept']:.0f} misplaced.", ""]
        return out[0]

    def given(self, values, x):
        """The values whose rule days are given; the others are named in the text. A value with only a part of its days is not left out here: `pick` refuses it."""
        there = [V for V in values if any(r["point"] == point(x, V) and r["method"] in RULES and r["seed"] in self.seeds for r in self.R)]
        if len(there) < len(values):
            self.text += [f"Without the days of the rules after {x} ordinary days at V = "+" and ".join(text(V) for V in values if V not in there)+" (not given).", ""]
        return there

    # -------------------------------------------------------------- P2
    def P2(self, values=(20000., 5000., 1250., 312.5), x=5):
        L, diff, cut, miss = self.L, {}, {}, []
        values = self.given(values, x)
        self.text += [MATCHING, ""]
        for V in values:
            P, N = self.at(V, x), self.at(0., x)
            B = {m: self.paired(V, x, m) for m in RULES}
            self.accuracy(f"{x} + 1, V = {text(V)}: PROP and the two rules at its spending (reference: PROP)", [("NOORD", N), ("PROP", P), *((m, B[m]) for m in RULES)], P, f"{x}p1_V{text(V)}_accuracy")
            self.spending(f"{x} + 1, V = {text(V)}: what was bought", [("PROP", x, "PROP", V), *((m, x, m, V) for m in RULES)], f"{x}p1_V{text(V)}_spending")
            rows = []
            for m in RULES:
                days, mean = ratios(P, B[m])
                every = sorted(v for d in days.values() for v in d)
                ok = [c for c, v in mean.items() if MATCH[0] <= v <= MATCH[1]]
                f = lambda X: {c: X[c] for c in ok}
                med = median(every)
                diff[V, m] = {c: dict(P[c], kept=P[c]["kept"]-B[m][c]["kept"]) for c in P}
                own = self.own(B[m], V, x, m)
                F, lost, k = self.found(B[m], own), {q for q, v in own.items() if v > 0}, sum(len(a["all"]) for a in B[m].values())
                cut[V, m] = {c: dict(P[c], kept=P[c]["kept"]-F[c]["kept"]) for c in F}
                miss.append([f"{m}, V = {text(V)}", k, len(own), len(own)-len(lost), len(lost), f"{sum((r['n']-r['kept'])/len(a['all']) for c, a in B[m].items() for r in a['all'] if (c, r.get('rep', 1)) in lost):.1f} of {sum(a['n']-a['kept'] for a in B[m].values()):.1f}",
                             self.ci(L.pair(P, B[m])), self.ci(L.pair({c: P[c] for c in F}, F)), self.ci(L.pair({c: P[c] for c in F}, F, "right")), len(F)])
                rows.append([m, self.ci(L.pair(P, B[m])), self.ci(L.pair(P, B[m], "right")), self.fewer(P, B[m]), f"{med:.3f}", "met" if med >= MATCH[0] else "NOT met", f"{every[0]:.3f}", f"{sum(v < MATCH[0] for v in every)} of {len(every)}",
                             f"{median(mean.values()):.3f}", f"{min(mean.values()):.3f}", f"{sum(v < MATCH[0] for v in mean.values())} of {len(mean)}", len(P)-len(days), len(ok), self.ci(L.pair(f(P), f(B[m]))) if ok else "-"])
            self.table(f"{x} + 1, V = {text(V)}: PROP less each rule, and how well the spending matches", ["rule", "MAST, points", "complete paths, points", "fewer misplaced with PROP, % [95%]", "ratio of a day: median", "registered limit 0.95, on the days", "lowest day", "days below 0.95", "ratio of a case: median", "lowest case", "cases below 0.95",
                       "cases where PROP bought nothing (no ratio)", f"cases with a ratio of {MATCH[0]} to {MATCH[1]}", "MAST in these cases, points"], rows, f"{x}p1_V{text(V)}_pairs")
            self.table(f"{x} + 1, V = {text(V)}: counts of PROP less those of each rule, over all cases [95%] (added 2027-01-02, after two values had been read)", ["rule", "cabinet lines found", "found and certified", "certified wrongly", "trees without error"],
                       [[m, *self.counts(P, B[m])] for m in RULES], f"{x}p1_V{text(V)}_counts")
        self.table(f"{x} + 1: missing evidence or a missed tree? The rules' trees with an error, scored against the true tree on their own readings", ["rule and setting", "days", "with an error", "the readings prefer the wrong tree", "the search missed the true tree",
                   "misplaced in the days with a missed tree (mean of the repetitions)", "PROP less the rule, all days: MAST, points", "without the days with a missed tree: MAST, points", "complete paths, points", "cases left"], miss, f"{x}p1_missed")
        rows = []
        for V in values[1:]:
            for m in RULES:
                C = set(cut[V, m]) & set(cut[values[0], m])
                f = lambda X: {c: X[c] for c in C}
                rows.append([f"{m}: V = {text(V)} against V = {text(values[0])}", self.ci(L.pair(diff[V, m], diff[values[0], m])), self.ci(L.pair(f(cut[V, m]), f(cut[values[0], m])))])
        if rows:
            self.table(f"{x} + 1: is PROP's lead over a rule larger when less is spent?", ["rule and setting", "change of the lead, points", "the same without the days with a missed tree"], rows, f"{x}p1_lead")

    # -------------------------------------------------------------- P3
    def gains(self, values):
        """The gain of the orders after four ordinary days against that after five, at the same V (registered 2027-01-02, "the gain of the orders after four against after five days")."""
        from p0 import ratio
        L, T, room = self.L, [], []
        less = lambda X, Y: {c: dict(X[c], **{k: X[c][k]-Y[c][k] for k in ("kept", "right")}) for c in X}
        none, start = {x: self.at(0., x) for x in (4, 5)}, {x: self.pick(f"{x}+0") for x in (4, 5)}
        for V in values:
            X = {x: self.at(V, x) for x in (4, 5)}
            bad = {c for x in (4, 5) for Y, v in ((X[x], V), (none[x], 0.)) for (c, _), w in self.own(Y, v, x).items() if w > 0}
            part = lambda Y: {c: y for c, y in Y.items() if c not in bad}
            rows = [("PROP x + 1 less NOORD x + 1: the gain of the orders", none, lambda Y: Y), (f"the same without the {len(bad)} cases in which a search of PROP or NOORD missed the true tree", none, part), ("PROP x + 1 less the start x + 0", start, lambda Y: Y),
                    *((f"PROP x + 1 less {m} x + 1", {x: self.paired(V, x, m) for x in (4, 5)}, lambda Y: Y) for m in RULES)]
            for name, Y, f in rows:
                G = {x: f(less(X[x], Y[x])) for x in (4, 5)}
                d = L.pair(G[4], G[5])
                T.append([f"V = {text(V)}: {name}", *(self.ci(L.pair(f(X[x]), f(Y[x]))) for x in (4, 5)), self.ci(d), "larger after four days" if d["lo"] > 0 else "smaller after four days" if d["hi"] < 0 else "no difference shown", self.ci(L.pair(G[4], G[5], "right"))])
            for x in (4, 5):
                C, g = sorted(X[x]), L.pair(X[x], none[x])
                r = ratio([X[x][c]["settled"] for c in C], [X[x][c]["kept"]-none[x][c]["kept"] for c in C], [L.group(X[x][c]) for c in C]) if g["lo"] > 0 else None
                e, p = (sum(Y[c]["n"]-Y[c]["kept"] for c in C) for Y in (none[x], X[x]))
                room.append([f"V = {text(V)}, {x} + 1", f"{sum(start[x][c]['n']-start[x][c]['kept'] for c in C):.0f}", f"{e:.0f}", f"{p:.0f}", self.fewer(X[x], none[x]), f"{sum(X[x][c]['settled'] for c in C)/len(C):.0f}", "gain not shown" if r is None else f"{r[0]:,.0f} [{r[1]:,.0f}, {r[2]:,.0f}]"])
        self.table("P3: does a day with orders gain more after four ordinary days than after five? MAST, points", ["V and gain", "after four days", "after five days", "four less five", "reading", "complete paths: four less five, points"], T, "p3_gain")
        self.table("P3: the room for a gain, and how much of it the orders use", ["setting", "misplaced in the start", "misplaced with a day without orders (NOORD)", "misplaced with PROP's orders", "fewer misplaced with the orders, % [95%]", "settled, CNY a day", "CNY for each more customer placed right [95%]"], room, "p3_room")
        self.text += ["The day with orders is the case's fifth day in 4 + 1 and its sixth in 5 + 1: a difference holds the other day as well as the shorter history.", ""]

    def P3(self, values=(20000., 5000.)):
        L = self.L
        values = self.given(values, 4)
        passive = {d: self.pick(f"{d}+0") for d in (4, 5, 6, 8)}
        new = {V: self.at(V, 4) for V in values}
        rows = [("4 ordinary days", passive[4]), ("NOORD 4 + 1", self.at(0., 4)), *((f"PROP 4 + 1, V = {text(V)}", X) for V, X in new.items()), *((f"{d} ordinary days", passive[d]) for d in (5, 6, 8)), ("NOORD 5 + 1", self.at(0.)), *((f"PROP 5 + 1, V = {text(V)}", self.at(V)) for V in values)]
        self.accuracy("P3: four ordinary days and one day with orders (reference: PROP 4 + 1, V = 20,000)", rows, new[20000.], "p3_accuracy")
        out = []
        for V, X in new.items():
            out += [[f"PROP 4 + 1, V = {text(V)}, less {name}", self.ci(L.pair(X, Y)), self.ci(L.pair(X, Y, "right")), self.fewer(X, Y), "yes" if L.pair(X, Y)["lo"] > -NEAR else "no"] for name, Y in rows if Y is not X and not name.startswith("PROP 4")]
        self.table("P3: what one day with orders after four ordinary days is worth", ["pair", "MAST, points", "complete paths, points", "fewer misplaced, % [95%]", f"practically no worse (interval above -{NEAR})"], out, "p3_pairs")
        self.gains(values)
        self.P2(values, 4)

    def write(self, out, name, head):
        out = Path(out)
        (out/"figdata").mkdir(parents=True, exist_ok=True)
        (out/f"{name}.md").write_text("\n".join([head, "", *self.text]), encoding="utf-8", newline="\n")
        for k, rows in self.csv.items():
            with open(out/"figdata"/f"{name}_{k}.csv", "w", encoding="utf-8", newline="") as g:
                csv.writer(g, lineterminator="\n").writerows(rows)
        print(f"{name}.md", len(self.text), "lines,", len(self.csv), "csv files")


def rehearse(runs, out):
    """The stored settings in the place of the new ones: the numbers of P0 and of the paper must come out."""
    r = Read(runs, [], range(81, 87))
    first = r.P1((0., 5000., 20000., 80000.))
    r.P2((20000.,))
    with open(Path(__file__).resolve().parent/"figdata/p0_accuracy.csv", encoding="utf-8", newline="") as g:
        P = [p for p in csv.DictReader(g) if p["set"] == "M"]
    mine = {**{t[0]: t for t in r.csv["p1_accuracy"][1:]}, **{t[0]: t for t in r.csv["5p1_V20000_accuracy"][1:]}}
    money = {**{t[0]: t for t in r.csv["p1_spending"][1:]}, **{t[0]: t for t in r.csv["5p1_V20000_spending"][1:]}}
    for p in P:
        t, v = mine[p["setting"] if p["setting"] in mine else f"V = {text(float(p['V']))}"], [float(p[k]) for k in ("mast", "lo", "hi")]
        assert t[1] == f"{v[0]:.2f} [{v[1]:.2f}, {v[2]:.2f}]" and t[3:5] == [f"{float(p['paths']):.1f}", f"{float(p['behind']):.1f}"], (p, t)
        if t[0] != "NOORD":
            assert money[t[0]][1] == f"{float(p['settled_cny_a_day']):.0f}", (p, money[t[0]])
    with open(Path(__file__).resolve().parent/"figdata/p0_room.csv", encoding="utf-8", newline="") as g:
        room = {p["compared_with"]: p for p in csv.DictReader(g) if p["set"] == "M"}
    for t in r.csv["5p1_V20000_pairs"][1:]:
        p = [float(room[t[0]][k]) for k in ("diff", "lo", "hi", "fewer", "fewer_lo", "fewer_hi")]
        assert t[1].startswith("{:+.2f} [{:+.2f}, {:+.2f}]".format(*p[:3])) and t[3] == "{:.0f} [{:.0f}, {:.0f}]".format(*p[3:]), (p, t)
    assert first == 5000.
    print("REHEARSAL PASSED:", len(P), "settings and", len(r.csv["5p1_V20000_pairs"])-1, "pairs equal P0's tables")
    r.write(out, "rehearsal", "# Rehearsal on stored days: no new result")


def main(what, *a):
    if what == "collect":
        return collect(a[0], a[1], a[2:])
    if what == "rehearse":
        return rehearse(*a)
    seeds = range(81, 87)
    if "--seeds" in a:
        i = a.index("--seeds")
        seeds, a = [int(s) for s in a[i+1].split(",")], a[:i]+a[i+2:]
    part, runs, out, *files = a
    r = Read(runs, files, seeds)
    getattr(r, part)()
    r.write(out, f"{part}_{'seed81' if list(seeds) == [81] else 'all'}", f"# {part}, M cases, seeds {seeds[0]} to {seeds[-1]}: tables\n\nMade by eff_read.py. Development cases; the text is in the report.")


if __name__ == "__main__":
    main(*sys.argv[1:])
