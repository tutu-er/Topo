"""Reading of the probing tests at a scaled load. Written before any result of these runs. SF_KIND: S3M (the default, PLAN_X3M.md) or S2M (PLAN_X2M.md).

  measure PIPE OUT.json          every finished case (its start, and each finished day), from the study's groups; needs the case code, no search
  show OUT.json [FILE.md]        the priority cases (S3M), then all, then the feeders' averages and the reading fixed in the plan

MAST accuracy: customers kept by the largest common tree. A line is right when its customers are exactly those of a true line. Files, certificates and solver problems: stored.py."""

import json
import sys
from dataclasses import replace
from pathlib import Path

import sf_read as R
import stored
import x3m_job as J

FIRST, ORDER, METHODS = (("F101", 2), ("F34", 2), ("F95", 1)), ("F101", "F34", "F95"), ("PROP 5+0", "NOORD 5+1", "PROP 5+1")
LOAD = J.KIND[1]
mean = R.mean


def measure(pipe, out):
    from ptid.runs import probe_cert as P
    from ptid.runs.node_study import BASE_KW, Simulator
    Z = []
    for g, cases in J.GROUPS.items():
        G = stored.Group(pipe, g)
        assert not G.problems(), G.problems()[:5]
        for x, k in cases:
            i = f"{x}{J.KIND}_{k}"
            got = lambda q: G.done(f"{q}_{i}")
            c = dict(feeder=x, case=k, group=g)
            if got("start"):
                f = J.case(x, k)
                s = G.row(f"start_{i}", "start.jsonl")["splits"]["1"]
                a = s["start"]
                c["PROP 5+0"] = dict(R.tree_of(f, a["tree"]), hours=s["seconds"]/3600, **stored.start_certificates(f, a, [(G, f"{q}_{i}") for q in ("noord", "proposed")]), **stored.solver(a["solve_log"]))
                first = {tuple(t) for t in map(tuple, c["PROP 5+0"]["missing"])}
                there = {tuple(t) for t in f.truth()[0]}-first
                for q, m in (("noord", "NOORD 5+1"), ("proposed", "PROP 5+1")):
                    if not got(q):
                        continue
                    r = G.row(f"{q}_{i}", "day.jsonl")
                    e, day = G.json(f"{q}_{i}", "end.json")[r["feeder"]], r["splits"]["1"]["days"][0]
                    T = {w: R.tree_of(f, e["trees"][w]) for w in ("D", "N:every", "L:every")}
                    gone = {tuple(t) for t in T["D"]["missing"]}
                    c[m] = dict(T["D"], **stored.day_certificates(f, e, day), path=e["why"]["D"]["path"], kept_new=T["N:every"]["kept"], kept_leader=T["L:every"]["kept"],
                                recovered=[list(t) for t in sorted(first-gone)], lost=[list(t) for t in sorted(there & gone)], hours=G.json(f"{q}_{i}", "done.json")["seconds"]/3600,
                                world=G.json(f"{q}_{i}", "world.json")["sha256"],
                                start=stored.same_tree(r["splits"]["1"]["start"]["tree"], a["tree"]),
                                **stored.solver(e["solve_log"]))
                    if q == "proposed":
                        h = replace(f, hours=120)
                        c[m]["economics"] = R.economics(day, P.order_cap(Simulator(h).history(), h)*BASE_KW)
                if "NOORD 5+1" in c and "PROP 5+1" in c:
                    c["matched"] = c["NOORD 5+1"]["world"] == c["PROP 5+1"]["world"] and c["NOORD 5+1"]["start"] and c["PROP 5+1"]["start"]
            Z.append(c)
    Path(out).write_text(json.dumps(Z))
    print(sum("matched" in c for c in Z), "pairs finished of", len(Z))


acc = lambda q: 100*q["kept"]/q["n"]


def table(C):
    L = ["| case | PROP 5+0 | NOORD 5+1 | PROP 5+1 | PROP less NOORD, points | right lines (of all) / false lines: 5+0; NOORD; PROP | missing after 5+0: recovered by NOORD / PROP | of the lines right after 5+0, lost by NOORD / PROP | CNY committed / settled | kWh delivered | certified junction lines, correct / wrong (full check): 5+0; NOORD; PROP |",
         "|---|---:|---:|---:|---:|---|---|---|---|---:|---|"]
    for c in C:
        a, n, p = (c.get(m) for m in METHODS)
        v = lambda q: f"{acc(q):.1f}" if q else "-"
        l = lambda q: f"{q['found']} ({q['true']}) / {q['false']}" if q else "-"
        w = lambda q, key: str(len(q[key])) if q else "-"
        z = lambda q: stored.certificate_cell(q) if q else "-"
        e = p and p["economics"]
        L.append(f"| {c['feeder']}_{c['case']} | {v(a)} | {v(n)} | {v(p)} | {f'{acc(p)-acc(n):+.1f}' if n and p else '-'} | {l(a)}; {l(n)}; {l(p)} | {w(n, 'recovered')} / {w(p, 'recovered')} of {len(a['missing']) if a else '-'} "
                 f"| {w(n, 'lost')} / {w(p, 'lost')} | " + (f"{e['committed']:.0f} / {e['settled']:.0f} | {e['kwh_delivered']:.1f}" if e else "- | -")+f" | {z(a)}; {z(n)}; {z(p)} |")
    return L


def solver_table(C):
    L = ["| case | tree searches stopped at a limit / all, largest gap: 5+0; NOORD end; PROP end | questions stopped / all (5+0) | certificates stopped / all: 5+0; NOORD; PROP | hours: 5+0; NOORD; PROP | last search kept: N from new trees, L from the day's final Leader (customers kept by the two searches' results): NOORD; PROP | same start, world |", "|---|---|---|---|---|---|---|"]
    for c in C:
        a, n, p = (c.get(m) for m in METHODS)
        s = lambda q: f"{q['stopped']} / {q['solves']}, {q['gap']:.1f}" if q else "-"
        h = lambda q: f"{q['hours']:.1f}" if q else "-"
        o = lambda q, key: "{} / {}".format(*q["other"][key]) if q else "-"
        t = lambda q: f"{q['path']} ({q['kept_new']}, {q['kept_leader']})" if q else "-"
        L.append(f"| {c['feeder']}_{c['case']} | {s(a)}; {s(n)}; {s(p)} | {o(a, 'questions')} | {'; '.join(o(q, 'certificates') for q in (a, n, p))} | {h(a)}; {h(n)}; {h(p)} | {t(n)}; {t(p)} | {dict([(True, 'yes'), (False, 'NO')]).get(c.get('matched'), '-')} |")
    return L


def reading(D):
    """The words fixed in the plans. D: the differences PROP less NOORD, points, by feeder."""
    V, one = [mean(v) for v in D.values()], [v for w in D.values() for v in w]
    d, more = mean(V), sum(v > 1e-9 for v in one) > sum(v < -1e-9 for v in one)
    if J.KIND == "S3M":
        return "promising" if d >= 3 and sum(v > 0 for v in V) >= 2 and more else "no sign of a gain" if d < 1 else "unclear"
    x, i = max(((x, i) for x, v in D.items() for i in range(len(v))), key=lambda q: D[q[0]][q[1]])
    less = mean([mean([v for j, v in enumerate(w) if (y, j) != (x, i)]) for y, w in D.items()])
    word = "the gain also shows at load x 2" if d >= 3 and min(V) > 0 and more and less >= 1 else "no gain at load x 2" if d < 1 else "unclear"
    return f"{word} (without the best case, {x}_{i}, the average is {less:+.1f})"


def show(path, out=None):
    Z = json.load(open(path))
    done = [c for c in Z if "matched" in c]
    assert all(c["matched"] for c in done), "a pair that is not matched"
    first = [next(c for c in Z if (c["feeder"], c["case"]) == q) for q in FIRST] if J.KIND == "S3M" else []
    every = sorted(Z, key=lambda c: (ORDER.index(c["feeder"]), c["case"]))
    L = [f"# X{LOAD}M: active probing on {'three' if first else 'two'} real feeders at load x {LOAD}", "", f"**An exploratory study on selected development feeders** (`PLAN_X{LOAD}M.md`), written by `x3m_read.py`. " + f"{len(done)} of {len(Z)} pairs are finished. MAST accuracy, %; the days' results are the DUAL trees.", ""]
    if first:
        L += ["## The three priority cases", "", "Chosen because the orders helped them at the recorded load: a favourable selection.", "", *table(first), ""]
    L += [f"## All {len(Z)} cases", "", *table(every), ""]
    if done:
        D = {x: [c for c in done if c["feeder"] == x] for x in ORDER}
        D = {x: v for x, v in D.items() if v}
        L += ["## Averages by feeder", "", "| | "+" | ".join(f"{x} ({len(v)} cases)" for x, v in D.items())+" | mean of the feeders |", "|---|"+"---:|"*(len(D)+1)]
        for m in METHODS:
            V = [mean([acc(c[m]) for c in v]) for v in D.values()]
            L.append(f"| {m} | "+" | ".join(f"{v:.1f}" for v in V)+f" | {mean(V):.1f} |")
        diff = {x: [acc(c["PROP 5+1"])-acc(c["NOORD 5+1"]) for c in v] for x, v in D.items()}
        V, one = [mean(v) for v in diff.values()], [v for w in diff.values() for v in w]
        d, better, worse = mean(V), sum(v > 1e-9 for v in one), sum(v < -1e-9 for v in one)
        L += ["| **PROP less NOORD, points** | "+" | ".join(f"{v:+.1f}" for v in V)+f" | **{d:+.1f}** |", "", f"Cases better / worse / equal with orders: {better} / {worse} / {len(one)-better-worse}.", ""]
        if len(done) == len(Z):
            L += [f"**By the reading fixed before the runs: {reading(diff)}.**", ""]
    L += ["## Solver and checks", "", *solver_table(every)]
    text = "\n".join(L)+"\n"
    if out:
        Path(out).write_text(text, encoding="utf-8", newline="\n")
    print(text)


if __name__ == "__main__":
    a = sys.argv[1:]
    dict(measure=measure, show=show)[a[0]](*a[1:])
