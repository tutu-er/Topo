"""RF2's reading: 8 / 12 / 16 / 20 passive days on the real feeders (PLAN_RF.md, section 5).

  merge GROUPDIR STORED OUT.jsonl     the new rows and the stored rows whose data are equal (rf2_base.jsonl says which), keys F34|0|20|PROP|0.5
  measure ROWS.jsonl OUT.json         every tree measured (needs the case code; no search)
  show OUT.json                       the tables; the feeder is the unit: a feeder's two draws are averaged first
  tables OUT.json FILE.md             every measure for every feeder and length (means of the two draws), as RESULTS_RF2.md

Measures. MAST accuracy: customers kept by the largest common tree. Right path: customers whose whole path is right. Behind: the same for the customers
behind junction lines. A line is "there" when a line of the tree shares at least half of the joint customers (one found line for one true line). Junction line: a true line with other shared
lines below it; end line: one without. Impedance error: fitted r of an exactly found line against the simulated one."""

import collections
import json
import os
import random
import sys
from pathlib import Path
from statistics import median

sys.path.append(str(Path(__file__).resolve().parents[1]/"certificates"))
import certificates as K  # noqa: E402  (the one definition of a certificate count)

DAYS = (8, 12, 16, 20)
METHODS = ("PROP", "SB", "RG", "RNJ", "best builder")


def merge(group, stored, out):
    import rf2_job as J
    B = J.load(Path(os.environ["RF2_BASE"]))
    old = {r["key"]: r for r in map(json.loads, open(Path(stored)/"rows.jsonl", encoding="utf-8"))}
    tuned = {r["key"]: r["tuned_builders"] for r in map(json.loads, open(Path(stored)/"tuned.jsonl", encoding="utf-8"))}
    new, rows = {}, []
    for p in sorted(Path(group).glob("jobs/*/row.json")):
        r = json.loads(p.read_text())
        new[r["key"]] = r
    n = collections.Counter()
    for x, k, d, ohm in J.cases():
        w = B[J.cid(x, k, d, ohm)]
        for a in ("PROP", "SB"):
            key = J.key(x, k, d, a, ohm)
            if a in w["stored"]:
                r = dict(old[w["stored"][a]], key=key, ohm=ohm, stream=None, truth=w["truth"], stored=True)
                if a == "SB":
                    r["tuned_builders"] = tuned[w["stored"][a]]
                n["stored"] += 1
            elif key in new:
                r = new[key]
                assert r["truth"] == w["truth"], key
                n["new"] += 1
            else:
                n["missing"] += 1
                continue
            rows.append(r)
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.writelines(json.dumps(r)+"\n" for r in rows)
    print(dict(n))


def measure(rows, out):
    import numpy as np

    import rf2_job as J
    import rf_model as M
    from ptid.method.mast import metrics
    from ptid.method.model import Fitter
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import Simulator
    import rf_cases as C
    from rf5_case import pair
    res, memo = [], {}
    for r in map(json.loads, open(rows, encoding="utf-8")):
        x, k, d, arm, ohm = r["key"].split("|")
        k, d, ohm = int(k), int(d), float(ohm)
        if (x, k, d, ohm) not in memo:
            memo.clear()                                                  # the rows come case by case
            f, data = J.fresh(x, k, d, ohm)
            memo[x, k, d, ohm] = (f, M._unit(data), M._unit(C.meter_noise(Simulator(f), random=0., fixed=False).history()))
        f, m, c = memo[x, k, d, ohm]
        n, truth = f.n, canonical(f.truth()[0])
        T0 = [set(t) for t in truth]
        junction = [any(s < t for s in T0) for t in T0]
        behind = sorted({i for t, j in zip(truth, junction) if j for i in t})
        trees = {arm: r["arms"][dict(PROP="WGT", SB="SB")[arm]]["tree"]}
        if arm == "SB":
            trees.update({b.upper(): T for b, T in r["tuned_builders"].items()})
            trees.update({"builder "+b: T for b, T in r["builder_trees"].items()})
        for name, tree in trees.items():
            tree = canonical(tuple(t) for t in tree if 2 <= len(t) < n)
            hit = [t in set(tree) for t in truth]
            near = [g is not None for g in pair(truth, tree)[0]]
            right, _ = mc.right_paths(tree, f)
            rb, nb = mc.right_paths(tree, f, behind)
            q = dict(key=r["key"], feeder=x, draw=k, days=d, ohm=ohm, method=name, n=n, kept=metrics(tree, truth, n)["mast_size"], right=int(right), rb=int(rb), nb=int(nb),
                     true=len(truth), found=sum(hit), lines=len(tree), false=len(tree)-sum(hit), there=sum(near), exact=set(tree) == set(truth),
                     junction=[sum(h for h, j in zip(hit, junction) if j), sum(junction)], end=[sum(h for h, j in zip(hit, junction) if not j), len(truth)-sum(junction)],
                     junction_there=sum(h for h, j in zip(near, junction) if j), end_there=sum(h for h, j in zip(near, junction) if not j))
            if name == "PROP":
                a = r["arms"]["WGT"]
                fit, fc = Fitter(m, tree), Fitter(c, truth)
                fam, ft = canonical([*tree, *fit.base]), canonical([*truth, *fc.base])
                th, tt = fit.rss(tree)[1], fc.rss(truth)[1]
                q["r"] = [(len(t), 800*float(tt[ft.index(t)]), 800*float(th[fam.index(t)])) for t, h in zip(truth, hit) if h]
                L = [s for s in a["solve_log"] if s["kind"] == "node"]
                last = max((s["pass"] for s in L if s["pass"] is not None), default=None)
                end = [s for s in L if s["pass"] == last and s["step"] == "generation"]
                z = K.of_tree(K.facts(f), a["tree"], a["certified"], K.row_check(r["false_cabinets"]))
                q.update(H=r["H"]["found"]-r["H"]["true"], certified=z["certified"], wrong=z["false_cert"], untested=z["untested"], outside=z["outside"], hours=r["wall"]/3600,
                         solves=len(L), stopped=sum(s["status"] != 2 for s in L), last=len(end), last_stopped=sum(s["status"] != 2 for s in end),
                         gap=max((s["incumbent"]-s["bound"] for s in end if s["status"] != 2 and s.get("bound") is not None and s.get("incumbent") is not None), default=0.),
                         shortened=sum(r["budget"]["shortened"].values()), stored=bool(r.get("stored")))
            res.append(q)
    # the best of the nine builders, chosen for each case with the truth
    best = {}
    for q in res:
        if q["method"].startswith("builder "):
            b = best.get(q["key"])
            if b is None or (q["kept"], q["found"]) > (b["kept"], b["found"]):
                best[q["key"]] = q
    res = [q for q in res if not q["method"].startswith("builder ")]+[dict(q, builder=q["method"][8:], method="best builder") for q in best.values()]
    Path(out).write_text(json.dumps(res))
    print(len(res), "trees measured")


mean = lambda v: sum(v)/len(v) if v else float("nan")
ORDER = ("F83", "F101", "F100", "F397", "F34", "F95", "F36")


def interval(D, n=20000):
    g = random.Random(20261225)
    s = sorted(mean([g.choice(D) for _ in D]) for _ in range(n))
    return f"{mean(D):+.1f} [{s[int(.025*n)]:+.1f}, {s[int(.975*n)]:+.1f}], {sum(d > 1e-9 for d in D)} up {sum(d < -1e-9 for d in D)} down"


def show(path):
    R = json.load(open(path))
    A = [q for q in R if q["feeder"] in ORDER and q["ohm"] == .5]
    by = lambda Q, get: [mean([get(q) for q in Q if q["feeder"] == x]) for x in ORDER if any(q["feeder"] == x for q in Q)]
    acc = lambda q: 100*q["kept"]/q["n"]
    print("MAST accuracy, %: feeder by feeder (mean of the two draws)")
    print("        "+"  ".join(f"{m:>27s}" for m in METHODS))
    print("days    "+"  ".join(" ".join(f"{d:6d}" for d in DAYS) for _ in METHODS))
    for x in ORDER+("mean",):
        cells = []
        for m in METHODS:
            Q = [[q for q in A if q["method"] == m and q["days"] == d and x in (q["feeder"], "mean")] for d in DAYS]
            cells.append(" ".join(f"{mean(by(q, acc)):6.1f}" for q in Q))
        print(f"{x:7s} "+"  ".join(cells))
    print("\nseven feeders                 MAST  right path  behind  line F1  precision  recall  recall: junction / end lines  line there: junction / end  false lines a tree  exact trees")
    for m in METHODS:
        for d in DAYS:
            Q = [q for q in A if q["method"] == m and q["days"] == d]
            if Q:
                f = lambda get: mean(by(Q, get))
                print(f"{m:13s} {d:2d} days ({len(Q):2d}) {f(acc):8.1f} {f(lambda q: 100*q['right']/q['n']):11.1f} {f(lambda q: 100*q['rb']/q['nb']):7.1f} {f(lambda q: 200*q['found']/(q['true']+q['lines'])):8.1f} "
                      f"{f(lambda q: 100*q['found']/max(q['lines'], 1)):10.1f} {f(lambda q: 100*q['found']/q['true']):7.1f} {f(lambda q: 100*q['junction'][0]/q['junction'][1]):18.1f} / {f(lambda q: 100*q['end'][0]/q['end'][1]):5.1f} "
                      f"{f(lambda q: 100*q['junction_there']/q['junction'][1]):20.1f} / {f(lambda q: 100*q['end_there']/q['end'][1]):5.1f} {f(lambda q: q['false']):16.2f} {sum(q['exact'] for q in Q):10d}")
    P = {(q["feeder"], q["draw"], q["days"], q["method"]): q for q in A}
    val = lambda x, d, m: [acc(P[x, k, d, m]) for k in (0, 1) if (x, k, d, m) in P]
    for a, b in ((20, 8), (12, 8), (16, 12), (20, 16)):
        D = [mean(val(x, a, "PROP"))-mean(val(x, b, "PROP")) for x in ORDER if val(x, a, "PROP") and val(x, b, "PROP")]
        if D:
            print(f"PROP, {a} less {b} days: {interval(D)} ({len(D)} feeders)")
    for m in METHODS[1:]:
        for d in DAYS:
            D = [mean(val(x, d, "PROP"))-mean(val(x, d, m)) for x in ORDER if val(x, d, "PROP") and val(x, d, m)]
            if D:
                print(f"PROP less {m}, {d} days: {interval(D)}")
    print("\nPROP        certified lines  wrong certificates  hours a run  node MIQPs stopped  last scan stopped  largest gap left (H)  H found less true: median, above 0")
    for d in DAYS:
        Q = [q for q in A if q["method"] == "PROP" and q["days"] == d]
        if Q:
            h = sorted(q["H"] for q in Q if not q["exact"])
            print(f"{d:2d} days {sum(q['certified'] for q in Q):15d} {sum(q['wrong'] for q in Q):17d} {mean([q['hours'] for q in Q]):15.2f} {sum(q['stopped'] for q in Q):12d} of {sum(q['solves'] for q in Q)} "
                  f"{sum(q['last_stopped'] for q in Q):9d} of {sum(q['last'] for q in Q)} {max(q['gap'] for q in Q):16.1f} {median(h) if h else 0:22.1f}, {sum(v > .01 for v in h)}")
    e = collections.defaultdict(list)
    for q in A:
        if q["method"] == "PROP":
            for n, t, g in q["r"]:
                e[q["days"], "below 2.5 mOhm" if t < 2.5 else "2.5 mOhm or more"].append(abs(g-t)/t*100)
    print("fitted r of exactly found lines, median error: "+"; ".join(f"{d} days, {k}: {median(v):.0f}% ({len(v)})" for (d, k), v in sorted(e.items())))
    print("\nF36 with the old and the new threshold (PROP), and FIEEE apart, MAST %")
    for name, x, ohm in (("F36, 1.0 mOhm", "F36", 1.), ("F36, 0.5 mOhm", "F36", .5), ("FIEEE", "FIEEE", .5)):
        for m in ("PROP", "SB"):
            print(f"{name:14s} {m:5s}"+" ".join(f"{mean([acc(q) for q in R if (q['feeder'], q['ohm'], q['method'], q['days']) == (x, ohm, m, d)]):7.1f}" for d in DAYS))


def tables(path, out):
    R = json.load(open(path))
    pick = lambda x, d, m, ohm=.5: [q for q in R if (q["feeder"], q["days"], q["method"], q["ohm"]) == (x, d, m, ohm)]
    avg = lambda Q, get: mean([get(q) for q in Q])
    L = ["# RF2: every feeder and every length", "",
         "Written by `rf2_read.py tables`. Means of the two draws. Passive days from the first hour of the record; lines from 0.5 milliohm on (F36 also with the old rule, 1.0). Measures as in `rf2_read.py`:",
         "a line is *there* when a found line shares at least half of the joint customers with it (one found line for one true line). Junction lines have other shared lines below them, end lines do not.", "",
         "## PROP: the tree", "",
         "| feeder | days | MAST % | right path % | behind % | exact trees | line precision / recall / F1 % | true lines | exact | there | junction lines exact / there / true | end lines exact / there / true | false lines |",
         "|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---|---|---:|"]
    cases = [(x, .5) for x in ORDER]+[("F36", 1.), ("FIEEE", .5)]
    name = lambda x, ohm: x+(" (1.0 mOhm)" if ohm == 1. else "")
    for x, ohm in cases:
        for d in DAYS:
            Q = pick(x, d, "PROP", ohm)
            f = lambda get: avg(Q, get)
            L.append(f"| {name(x, ohm)} | {d} | {f(lambda q: 100*q['kept']/q['n']):.1f} | {f(lambda q: 100*q['right']/q['n']):.1f} | {f(lambda q: 100*q['rb']/max(q['nb'], 1)):.1f} | {sum(q['exact'] for q in Q)} of {len(Q)} "
                     f"| {f(lambda q: 100*q['found']/max(q['lines'], 1)):.0f} / {f(lambda q: 100*q['found']/q['true']):.0f} / {f(lambda q: 200*q['found']/(q['true']+q['lines'])):.0f} | {Q[0]['true']} | {f(lambda q: q['found']):.1f} | {f(lambda q: q['there']):.1f} "
                     f"| {f(lambda q: q['junction'][0]):.1f} / {f(lambda q: q['junction_there']):.1f} / {Q[0]['junction'][1]} | {f(lambda q: q['end'][0]):.1f} / {f(lambda q: q['end_there']):.1f} / {Q[0]['end'][1]} | {f(lambda q: q['false']):.1f} |")
    L += ["", "## PROP: impedances, certificates, time and solver", "",
          "Error of r: exactly found lines only, median over lines and draws. Gap: what the last scan's stopped node problems could still bring at most, in H (largest).", "",
          "| feeder | days | error of r % (lines) | certified junction lines of the found tree | wrong certificates | hours a run | node problems stopped | of these in the last scan | largest gap | H of the found less the true tree |",
          "|---|---:|---|---:|---:|---:|---|---|---:|---|"]
    for x, ohm in cases:
        for d in DAYS:
            Q = pick(x, d, "PROP", ohm)
            e = sorted(abs(g-t)/t*100 for q in Q for _, t, g in q["r"])
            L.append(f"| {name(x, ohm)} | {d} | {median(e):.0f} ({len(e)}) | {sum(q['certified'] for q in Q)} | {sum(q['wrong'] for q in Q)} | {avg(Q, lambda q: q['hours']):.1f} | {sum(q['stopped'] for q in Q)} of {sum(q['solves'] for q in Q)} "
                     f"| {sum(q['last_stopped'] for q in Q)} of {sum(q['last'] for q in Q)} | {max(q['gap'] for q in Q):.1f} | {' / '.join(format(q['H']+0., '.1f') for q in Q)} |")
    L += ["", "## The other methods: MAST accuracy % / right path % / exact lines / line F1 %", "",
          "\"Best builder\" is the best of nine tree builders, chosen for each case with the truth.", "",
          "| feeder | days | PROP | "+" | ".join(METHODS[1:])+" |", "|---|---:|"+"---|"*len(METHODS)]
    for x, ohm in cases:
        for d in DAYS:
            c = []
            for m in METHODS:
                Q = pick(x, d, m, ohm)
                f = lambda get: avg(Q, get)
                c.append(f"{f(lambda q: 100*q['kept']/q['n']):.1f} / {f(lambda q: 100*q['right']/q['n']):.0f} / {f(lambda q: q['found']):.1f} / {f(lambda q: 200*q['found']/(q['true']+q['lines'])):.0f}" if Q else "-")
            L.append(f"| {name(x, ohm)} | {d} | "+" | ".join(c)+" |")
    Path(out).write_text("\n".join(L)+"\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    a = sys.argv[1:]
    dict(merge=merge, measure=measure, show=show, tables=tables)[a[0]](*a[1:])
