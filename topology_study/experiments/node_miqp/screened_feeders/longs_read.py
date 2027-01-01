"""Reading of F34's second and third probing day in scenarios 1 to 3, load x 3 (PLAN_LONGS.md), with the stored first days, and scenario 0 beside them. The rules in `rule` and `show` were written before any of the twelve runs.

  measure PIPE OUT.json          every finished run of the four scenarios; needs the case code, no search. Scenario 0 comes out as in study LONG (checked against LONG/read.json when it is there)
  show OUT.json [FILE.md]        the tables and the answers by the plan's rules

support: how much worse the score of the true tree gets without a line (needs the truth, no certificate). cross: each arm's tree scored on the other arm's readings (reading rule 5).
Added after the results, no rule: `near` (which true line a false line comes from) and `best_known` (the differences when a marked arm is given the other arm's tree)."""

import json
import sys
from dataclasses import replace
from pathlib import Path

import sf_read as R
import stored

FEEDER, KIND, X, LAST = "F34", "S3M", 5, 3
GROUP = {(k, d): g for k in range(4) for d, g in ((1, "X3MA" if k == 2 else "X3MB"), (2, "LONGS2" if k else "LONG5"), (3, "LONGS3" if k else "LONG5"))}
job = lambda q, k, d: f"{q}_{FEEDER}{KIND}_{k}" if d == 1 else f"{q}_{FEEDER}_{k}_{X}p{d}" if k else f"{q}_{FEEDER}_{X}p{d}"
mean = R.mean
acc = lambda q: 100*q["kept"]/q["n"]


def measure(pipe, out, old=None):
    import long_job as J
    import long_tool as L
    import rf_model as RM
    from ptid.method import model as MO
    from ptid.method.model import Fitter
    from ptid.method.sets import canonical
    from ptid.runs import households as hh, probe_cert as P
    from ptid.runs.node_study import BASE_KW, Simulator, join
    Z, gone, G = [], [], {g: stored.Group(pipe, g) for g in sorted(set(GROUP.values())) if (Path(pipe)/g).exists()}
    bad = [z for g in G.values() for z in g.problems()]
    assert not bad, bad[:5]
    order = lambda T: sorted(T, key=lambda C: (-len(C), min(C)))
    for k in range(4):
        case = lambda d: J.S.make(FEEDER+KIND, k, d)
        truth, history, M = canonical(case(5).truth()[0]), Simulator(case(X)).history(), {}
        MO.ETA_HOURS = 24*X

        def model(data):
            m = RM.model(data)

            def score(T, *others):
                T = canonical(tuple(t) for t in T)
                return float(Fitter(m, canonical([*truth, *T])).rss(T)[0]/2+m.beta*len(T))
            h = score(truth)
            return m, score, [round(score([t for t in truth if t != C])-h, 1) for C in order(truth)]

        def add(method, d, tree, data, H=None, **more):
            M[method, d] = m = model(data)
            assert H is None or abs(m[1](tree)-H) < 2e-3, f"not the run's score: {m[1](tree)} and {H}"
            z = dict(**({} if H is None else dict(H=H)), feeder=FEEDER, scenario=k, method=method, X=X, k=d, **R.tree_of(case(X), tree), support=m[2], lead=round(m[1](truth)-m[1](tree), 2), **more)
            z["letters"] = "".join("ABCDEFG"[i] for i, C in enumerate(order(truth)) if sorted(C) not in [sorted(t) for t in z["missing"]])
            z["sizes"] = [len(C) for C in order(truth)]
            Z.append(z)
            return z
        g = G[GROUP[k, 1]]
        s = g.row(f"start_{FEEDER}{KIND}_{k}", "start.jsonl")["splits"]["1"]
        a = s["start"]
        add("PROP", 0, a["tree"], history, hours=s["seconds"]/3600, **stored.start_certificates(case(X), a, [(g, job(q, k, 1)) for q in ("noord", "proposed")]), **stored.solver(a["solve_log"]))
        for q in ("noord", "proposed"):
            f, data = replace(case(X), hours=24*(X+LAST)), history
            sim = Simulator(f)
            w = hh.world(f, sim, 24*X, "battery")
            for d in range(1, LAST+1):
                g = G.get(GROUP[k, d])
                if g is None or not g.done(job(q, k, d)):
                    gone += [f"{job(q, k, e)} (scenario {k})" for e in range(d, LAST+1)]
                    break
                r = g.row(job(q, k, d), "day.jsonl")
                e, D = g.json(job(q, k, d), "end.json")[r["feeder"]], r["splits"]["1"]["days"][0]
                for h in L.one_day(r):
                    dp, dq, _ = w.deliver(24*(d-1)+h["hour"], L.accepted(h, f.n))
                    data = join(data, sim.hours(24*X+24*(d-1)+h["hour"], 1, dp, dq))
                world = g.json(job(q, k, d), "world.json")
                cap = P.order_cap(dict(P=Simulator(case(20)).history()["P"][:24*(X+d-1)]), case(20))*BASE_KW if q == "proposed" else None
                add("NOORD" if q == "noord" else "PROP", d, e["trees"]["D"], data, e["why"]["D"]["H"], **stored.day_certificates(case(X), e, D), path=e["why"]["D"]["path"], world=world["sha256"], charge=world.get("charge"),
                    hours=g.json(job(q, k, d), "done.json")["seconds"]/3600, **({} if q == "noord" else dict(economics=R.economics(D, cap))), **stored.solver(e["solve_log"]))
        T = {(z["method"], z["k"]): z for z in Z if z["scenario"] == k}
        for d in range(1, LAST+1):
            if ("PROP", d) in T and ("NOORD", d) in T:
                p, n = T["PROP", d], T["NOORD", d]
                assert d == 1 or p["world"] == n["world"], "two worlds"
                for z, o in ((p, n), (n, p)):                          # above 0: on its own readings the other arm's tree scores better
                    v = M[z["method"], d][1]
                    z["cross"] = None if stored.same_tree(p["tree"], n["tree"]) else round(v(z["tree"])-v(o["tree"]), 2)
    old = Path(old or Path(pipe).parent/"LONG/read.json")          # the reading of study LONG: rebuild.py gives the one it has just made
    if old.exists():
        O, n = {(z["method"], z["k"]): z for z in json.loads(old.read_text())["records"] if z["feeder"] == FEEDER and z["X"] == X and z["k"] <= LAST and z["method"] in ("PROP", "NOORD")}, 0
        for z in Z:
            if z["scenario"] == 0:
                o = O[z["method"], z["k"]]
                diff = [f for f in o if f not in ("twice", "hours") and f in z and o[f] != z[f]]
                assert not diff and set(o)-set(z) <= {"twice"}, (z["method"], z["k"], diff, set(o)-set(z))
                n += 1
        print("scenario 0:", n, "results as in LONG/read.json")
    Path(out).write_text(json.dumps(dict(records=Z, missing=gone)), encoding="utf-8")
    print(len(Z), "results;", len(gone), "runs not finished", *gone[:3])


# ------------------------------------------------------------------ the plan's rules
word = lambda d: "ahead" if d >= 3 else "behind" if d <= -3 else "no clear difference"


def rule(D):
    """PLAN_LONGS.md, reading 2, on the three differences of scenarios 1 to 3 (points)."""
    m = mean(D)
    if m >= 3 and sum(d >= 3 for d in D) >= 2 and not any(d <= -3 for d in D):
        return "the gain persists"
    return "the gain does not persist" if m < 1 else "mixed"


def near(z):
    """[letter of the closest true line, its customers in the false line, its size, other customers in the false line] for every false line, longest first."""
    wrong = [set(t) for t in z["wrong_lines"]]
    true = sorted([set(t) for t in z["tree"] if set(t) not in wrong]+[set(t) for t in z["missing"]], key=lambda C: (-len(C), min(C)))
    assert [len(t) for t in true] == z["sizes"]
    best = [(i, w) for w in sorted(wrong, key=lambda w: (-len(w), min(w))) for i in [min(range(len(true)), key=lambda i: len(true[i] ^ w))]]
    return [["ABCDEFG"[i], len(w & true[i]), len(true[i]), len(w-true[i])] for i, w in best]


which = lambda z: ", ".join(f"{a} {b} of {c}"+(f" and {e} others" if e else "") for a, b, c, e in near(z)) or "-"


def best_known(get, d, j=LAST):
    """The differences of scenarios 1 to 3 after j probing days when an arm whose tree scores worse than the other arm's, on its own readings, is given the other arm's tree: then both have the same tree."""
    return [0. if any((get[k, m, j]["cross"] or 0) > 1e-3 for m in ("PROP", "NOORD")) else d[k, j] for k in (1, 2, 3)]


def show(path, out=None):
    A = json.loads(Path(path).read_text(encoding="utf-8"))
    Z, gone = A["records"], A["missing"]
    get = {(z["scenario"], z["method"], z["k"]): z for z in Z}
    n = Z[0]["n"]
    d = {(k, j): acc(get[k, "PROP", j])-acc(get[k, "NOORD", j]) for k in range(4) for j in range(1, LAST+1) if (k, "PROP", j) in get and (k, "NOORD", j) in get}
    v = lambda q: f"{acc(q):.1f} ({n-q['kept']})" if q else "-"
    L = ["# LONGS: F34, load x 3, scenarios 1 to 3: two more probing days", "", "One selected illustrative feeder with a real network and scaled recorded load profiles (`PLAN_LONGS.md`; rules fixed before the runs). Written by `longs_read.py`. "
         + ("Every run is finished." if not gone else f"**{len(gone)} runs are not finished: {', '.join(gone[:12])}.**"), "",
         "X+k: X ordinary days, then k probing days, without orders (NOORD) or with them (PROP). Every day ends with the DUAL search. Scenario 0 (study LONG) stands beside the three and is not part of the main answer.", "",
         "## Accuracy", "", "MAST accuracy, % (customers misplaced of 61); PROP less NOORD in points.", "", "| scenario | 5+0 |"+"".join(f" NOORD 5+{j} | PROP 5+{j} | difference |" for j in range(1, LAST+1)), "|---|---:|"+"---:|"*3*LAST]
    for k in (1, 2, 3, 0):
        c = "".join(f" {v(get.get((k, 'NOORD', j)))} | {v(get.get((k, 'PROP', j)))} | {'%+.1f' % d[k, j] if (k, j) in d else '-'} |" for j in range(1, LAST+1))
        L.append(f"| {k}{' (LONG)' if k == 0 else ''} | {v(get[k, 'PROP', 0])} |{c}")
    for K, t in (((1, 2, 3), "**mean of 1 to 3**"), (range(4), "mean of 0 to 3")):
        m = lambda q, j: mean([acc(get[k, q, j]) for k in K]) if all((k, q, j) in get for k in K) else None
        f = lambda x, s="%.1f": "-" if x is None else s % x
        L.append(f"| {t} | {f(m('PROP', 0))} |"+"".join(f" {f(m('NOORD', j))} | {f(m('PROP', j))} | {f(m('PROP', j)-m('NOORD', j), '%+.1f') if m('PROP', j) is not None and m('NOORD', j) is not None else '-'} |" for j in range(1, LAST+1)))
    L.append("")
    if all((k, j) in d for k in range(4) for j in range(1, LAST+1)):
        D3, D23 = [d[k, 3] for k in (1, 2, 3)], [mean([d[k, 2], d[k, 3]]) for k in (1, 2, 3)]
        a, b = rule(D3), rule(D23)
        marks = [f"scenario {k}, {m} 5+3 (NOORD's tree scores {get[k, 'PROP', 3]['cross']:.2f} better)" if m == "PROP" else f"scenario {k}, NOORD 5+3 (PROP's tree scores {get[k, m, 3]['cross']:.2f} better)" for k in (1, 2, 3) for m in ("PROP", "NOORD") if (get[k, m, 3]["cross"] or 0) > 1e-3]
        L += ["## The answers by the rules fixed before the runs", "", "1. **Each scenario at 5+3:** "+"; ".join(f"{k}: {x:+.1f} points, {word(x)}" for k, x in zip((1, 2, 3), D3))+".",
              f"2. **Main answer, scenarios 1 to 3: {a}** (mean {mean(D3):+.1f} points at 5+3).", f"3. With scenario 0, which was chosen because the orders helped there: mean of four {mean([*D3, d[0, 3]]):+.1f} points; scenario 0 alone adds {d[0, 3]/4:+.1f}.",
              f"4. The same rule on the mean of 5+2 and 5+3: {b} ({mean(D23):+.1f} points)"+(", the same answer." if a == b else ": **the result is fragile**."),
              "5. Could the search explain it? "+("In no pair does the other arm's tree score better on an arm's own readings." if not marks else "**Marked:** "+"; ".join(marks)+". There the arm did not find its best known tree."), "",
              "No interval and no test: four related scenarios of one feeder.", ""]
        b = best_known(get, d)
        L += ["**Added after the results, no rule:** with the better scoring tree in the marked arm too, that scenario's difference is 0. The three differences are then "+", ".join(f"{x:+.1f}" for x in b)+f", mean {mean(b):+.1f}: {rule(b)}.", ""] if marks else []
    sizes = Z[0]["sizes"]
    names = [f"{'ABCDEFG'[i]} ({s})" for i, s in enumerate(sizes)]
    L += ["## Lines, support and certificates", "", "Support: what the score of the true tree gets worse by without the line; it needs the truth and is no certificate. Certificates: junction lines of the found tree, with the full check of every false one. "
          "D, F and G hold no other line, so PROP never certifies them. The column \"which\" was added after the results: the true line that a false line comes from, with how many of its customers (and how many others) it holds.", "", "| run | true lines found | false lines | which | complete paths, % | behind junctions, % | F1 | "+" | ".join(names)+" | certified: correct / wrong | score of the true tree less that of the found one | the other arm's tree on these readings | searches stopped / all, largest gap | other problems stopped / all | hours |",
          "|---|---|---:|---|---:|---:|---:|"+"---:|"*len(names)+"---:|---:|---|---:|---|---:|"]
    for k in (1, 2, 3, 0):
        for m, j in [("PROP", 0)]+[(m, j) for j in range(1, LAST+1) for m in ("NOORD", "PROP")]:
            z = get.get((k, m, j))
            if z:
                x = "-" if j == 0 or "cross" not in z else "the same tree" if z["cross"] is None else f"{abs(z['cross']):.2f} {'better' if z['cross'] > 0 else 'worse'}"
                L.append(f"| {k}: {m if j else 'PROP'} {X}+{j} | {z['letters'] or '-'} | {z['false']} | {which(z)} | {100*z['right']/n:.0f} | {100*z['rb']/max(z['nb'], 1):.0f} | {2*z['found']/(z['true']+z['lines']):.2f} | "+" | ".join(f"{s:+.1f}" for s in z["support"])
                         + f" | {stored.certificate_cell(z)} | {z['lead']+0:+.2f} | {x} | {z['stopped']} / {z['solves']}, {z['gap']:.1f} | {stored.add_other([z])} | {z['hours']:.1f} |")
    L += ["", "## Money and energy", "", "| probing day | orders | customers | CNY committed / settled | CNY settled, summed | kWh delivered | kWh, summed | hours at the cap (kW) | order problems by solver state |", "|---|---:|---:|---:|---:|---:|---:|---:|---|"]
    for k in (1, 2, 3, 0):
        c = w = 0.
        for j in range(1, LAST+1):
            z = get.get((k, "PROP", j))
            if z:
                e = z["economics"]
                c, w = c+e["settled"], w+e["kwh_delivered"]
                L.append(f"| {k}: {X}+{j} | {e['orders']} | {e['participants']} | {e['committed']:.0f} / {e['settled']:.0f} | {c:.0f} | {e['kwh_delivered']:.1f} | {w:.1f} | {e['at_cap']} ({e['cap']:.1f}) | {', '.join(f'{a}: {b}' for a, b in sorted(e['status'].items()))} |")
    text = "\n".join(L)+"\n"
    if out:
        Path(out).write_text(text, encoding="utf-8", newline="\n")
    print(text)


if __name__ == "__main__":
    a = sys.argv[1:]
    dict(measure=measure, show=show)[a[0]](*a[1:])
