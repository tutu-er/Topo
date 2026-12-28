"""Reading of the longer tests of F101 and F34, scenario 0, load x 3 (PLAN_LONG.md). Tables and rules written before any result of these runs; added after the last one: `lead` (does the true tree
score better than the found one?), `twice` (the same readings read by two runs) and the figure.

  measure PIPE OUT.json [FEEDER]          every finished run, with how well its readings support each true line; needs the case code, no search
  show OUT.json[,OUT2.json] [FILE.md]     the tables and the reading fixed in the plan
  figure OUT.json[,OUT2.json] FILE.png    accuracy against days

MAST accuracy: customers kept by the largest common tree. A line is found when its customers are exactly those of a true line. Files, certificates and solver problems: stored.py."""

import json
import sys
from dataclasses import replace
from pathlib import Path

import sf_read as R
import stored

FEEDERS, LONG = ("F101", "F34"), {5: 5, 10: 3}
ORDINARY = (5, 6, 7, 8, 9, 10, 11, 12, 13, 16, 20)
mean = R.mean
acc = lambda q: 100*q["kept"]/q["n"]


def measure(pipe, out, *feeders):
    import long_job as J
    import long_tool as L
    import rf_model as RM
    from ptid.method import model as MO
    from ptid.method.model import Fitter
    from ptid.method.sets import canonical
    from ptid.runs import probe_cert as P
    from ptid.runs.node_study import BASE_KW, Simulator, join
    from ptid.runs import households as hh
    Z, gone, G = [], [], {g: stored.Group(pipe, g) for g in ("X3MB", "LONGP", "LONG5", "LONG10")}
    bad = [z for g in G.values() for z in g.problems()]
    assert not bad, bad[:5]

    def support(data, truth, days=None, run=None):
        """The model of the readings, and what the score gets worse by when each true line (largest first) is taken out of the true tree. days: the ordinary days before a chain, whose information ratio the penalty keeps (None: all
        days). run: (tree, H) of the run on these readings, whose score must come out again."""
        MO.ETA_HOURS = days and 24*days
        m = RM.model(data)
        F = Fitter(m, truth if run is None else canonical([*truth, *run[0]]))
        if run:
            h = F.rss(run[0])[0]/2+m.beta*len(run[0])
            assert abs(h-run[1]) < 2e-3, f"not the run's score: {h} and {run[1]}"
        H = lambda T: F.rss(T)[0]/2+m.beta*len(T)
        h = H(truth)
        return m, [round(float(H([t for t in truth if t != C])-h), 1) for C in sorted(truth, key=lambda C: (-len(C), min(C)))]

    def less(m, A, B):
        """The score of tree A less that of tree B on the readings of model m (above 0: B is the better one)."""
        A, B = ([tuple(t) for t in T] for T in (A, B))
        F = Fitter(m, canonical([*A, *B]))
        H = lambda T: F.rss(canonical(T))[0]/2+m.beta*len(T)
        return round(float(H(A)-H(B)), 2)
    for x in feeders or FEEDERS:
        case = lambda d: J.S.make(x+J.KIND, 0, d)
        truth = canonical(case(5).truth()[0])
        history = {d: Simulator(case(d)).history() for d in ORDINARY}
        M, S = {}, {}
        for d, h in history.items():
            M["PROP", d, 0], S[d] = support(h, truth)

        def add(g, job, load, **q):
            if not g.done(job):
                gone.append(job)
                return
            for method, tree, more in load(g, job):
                Z.append(dict(feeder=x, method=method, **q, **R.tree_of(case(5), tree), **more))

        def passive(g, job):
            r = g.json(job, "row.json")
            assert r["test"] is None or "smoke" in str(pipe), "a short test"
            a, sb = r["arms"].get("WGT") or r["arms"]["SB"], "SB" in r["arms"]
            yield "SB" if sb else "PROP", a["tree"], dict(support=S[r["days"]], hours=r["wall"]/3600, **stored.passive_certificates(case(5), a, r["false_cabinets"]), **stored.solver(a["solve_log"]))
            if sb:
                for b, T in r["tuned_builders"].items():
                    yield b.upper(), T, {}
                yield "best builder", max(r["builder_trees"].values(), key=lambda T: R.tree_of(case(5), T)["kept"]), {}

        def start(g, job):
            s = g.row(job, "start.jsonl")["splits"]["1"]
            a = s["start"]
            X = a["hours"]//24
            after = [(g, f"{q}_{x}{J.KIND}_0" if X == 5 else f"{q}_{x}_{X}p1") for q in ("noord", "proposed")]
            yield "PROP", a["tree"], dict(support=S[X], hours=s["seconds"]/3600, **stored.start_certificates(case(5), a, after), **stored.solver(a["solve_log"]))

        def day(g, job):
            r = g.row(job, "day.jsonl")
            e, D = g.json(job, "end.json")[r["feeder"]], r["splits"]["1"]["days"][0]
            w = g.json(job, "world.json")
            H = r["splits"]["1"]["hours"]-24
            cap = P.order_cap(dict(P=history[20]["P"][:H]), case(20))*BASE_KW
            yield "NOORD" if r.get("noord") else "PROP", e["trees"]["D"], dict(**stored.day_certificates(case(5), e, D), path=e["why"]["D"]["path"], world=w["sha256"], charge=w.get("charge"),
                H=e["why"]["D"]["H"], hours=g.json(job, "done.json")["seconds"]/3600, **({} if r.get("noord") else dict(economics=R.economics(D, cap))), **stored.solver(e["solve_log"]))
        for d in ORDINARY:
            if d == 5:
                add(G["X3MB"], f"start_{x}{J.KIND}_0", start, X=5, k=0)
            elif d == 10:
                add(G["LONG10"], f"start_{x}", start, X=10, k=0)
            else:
                add(G["LONGP"], f"PROP{d}_{x}{J.KIND}_0", passive, X=d, k=0)
            add(G["LONGP"], f"SB{d}_{x}{J.KIND}_0", passive, X=d, k=0)
        for X, last in LONG.items():
            for q in ("noord", "proposed"):
                f, data = replace(case(X), hours=24*(X+last)), history[X]
                sim, w = Simulator(f), None
                w = hh.world(f, sim, 24*X, "battery")
                for k in range(1, last+1):
                    g, job = (G["X3MB"], f"{q}_{x}{J.KIND}_0") if (X, k) == (5, 1) else (G[f"LONG{X}"], f"{q}_{x}_{X}p{k}")
                    add(g, job, day, X=X, k=k)
                    if not g.done(job):
                        break                                         # the later days need this one
                    for e in L.one_day(g.row(job, "day.jsonl")):
                        h = 24*(k-1)+e["hour"]
                        dp, dq, _ = w.deliver(h, L.accepted(e, f.n))
                        data = join(data, sim.hours(24*X+h, 1, dp, dq))
                    M[Z[-1]["method"], X, k], Z[-1]["support"] = support(data, truth, X, (canonical(tuple(t) for t in Z[-1]["tree"]), Z[-1]["H"]))
        T = {(z["method"], z["X"], z["k"]): z for z in Z if z["feeder"] == x and z["method"] in ("PROP", "NOORD")}
        for (q, X, k), z in T.items():
            z["lead"] = less(M[q, X, k], truth, z["tree"])
            if q == "NOORD" and ("PROP", X+k, 0) in T:                # the same readings, read by two runs
                a = T["PROP", X+k, 0]
                z["twice"] = None if canonical(tuple(t) for t in a["tree"]) == canonical(tuple(t) for t in z["tree"]) else [less(M[w], z["tree"], a["tree"]) for w in ((q, X, k), ("PROP", X+k, 0))]
        sizes = [len(C) for C in sorted(truth, key=lambda C: (-len(C), min(C)))]
        for z in Z:
            if z["feeder"] == x:
                T = [sorted(C) for C in sorted(truth, key=lambda C: (-len(C), min(C)))]
                z["letters"] = "".join("ABCDEFG"[i] for i, C in enumerate(T) if C not in [sorted(t) for t in z["missing"]])
                z["sizes"] = sizes
    P2 = {}
    for z in Z:
        if "world" in z and (z["X"], z["k"]) != (5, 1):
            assert P2.setdefault((z["feeder"], z["X"], z["k"]), z["world"]) == z["world"], "two worlds"
    Path(out).write_text(json.dumps(dict(records=Z, missing=sorted(set(gone)), unfinished=[g.name for g in G.values() if not g.complete])))
    print(len(Z), "results;", len(set(gone)), "runs not finished", *sorted(set(gone))[:6])


word = lambda d: "ahead" if d >= 3 else "no clear difference" if d > -3 else "behind"


def show(path, out=None):
    A = [json.load(open(p)) for p in path.split(",")]
    Z, gone = sum((a["records"] for a in A), []), sum((a["missing"] for a in A), [])
    get = {(z["feeder"], z["method"], z["X"], z["k"]): z for z in Z}
    L = ["# LONG: more days of readings and more probing days on F101 and F34, scenario 0, load x 3", "", "**Two selected illustrative cases** (`PLAN_LONG.md`): nothing here holds for feeders in general. Written by `long_read.py`. "
         + ("Every run is finished." if not gone else f"**{len(gone)} runs are not finished: {', '.join(gone[:12])}.**"), "", *([f"The groups {' and '.join(sorted({g for a in A for g in a['unfinished']}))} still run: their finished jobs are checked against each job's own list of checksums. A start says \"not verified\" until a probing day from it, which holds the full check of its certificates, is finished.", ""] if any(a["unfinished"] for a in A) else []),
          "MAST accuracy, % (customers kept). X+0: X ordinary days. X+k: then k probing days, without orders (NOORD) or with them (PROP).", ""]
    for x in [x for x in FEEDERS if any(z["feeder"] == x for z in Z)]:
        g = lambda m, X, k: get.get((x, m, X, k))
        v = lambda z: f"{acc(z):.1f} ({z['kept']})" if z else "-"
        some = next(z for z in Z if z["feeder"] == x)
        L += [f"## {x}, {some['n']} customers", "", "| days in all | PROP, ordinary days only | NOORD 5+k | PROP 5+k | NOORD 10+k | PROP 10+k | SB | RNJ | RG | best builder (chosen with the truth) |", "|---:|"+"---:|"*9]
        for d in ORDINARY:
            c = lambda m, X: g(m, X, d-X) if d > X else None
            L.append(f"| {d} | {v(g('PROP', d, 0))} | {v(c('NOORD', 5))} | {v(c('PROP', 5))} | {v(c('NOORD', 10))} | {v(c('PROP', 10))} | {v(g('SB', d, 0))} | {v(g('RNJ', d, 0))} | {v(g('RG', d, 0))} | {v(g('best builder', d, 0))} |")
        names = [f"{'ABCDEFG'[i]} ({s})" for i, s in enumerate(some["sizes"])]
        L += ["", f"True lines found exactly and false lines; how well the readings support each true line (what the score of the true tree gets worse by without it; needs the truth, and is no certificate). Lines: {', '.join(names)} customers.", "",
              "| run | found | false lines | certified junction lines: correct / wrong (full check) | "+" | ".join(names)+" | score of the true tree less that of the found one | tree searches stopped / all, largest gap | other problems stopped / all | hours |", "|---|---|---:|---:|"+"---:|"*len(names)+"---:|---:|---|---:|"]
        for m, X, k in [("PROP", d, 0) for d in ORDINARY]+[(m, X, k) for X in LONG for m in ("NOORD", "PROP") for k in range(1, LONG[X]+1)]:
            z = g(m, X, k)
            if z:
                L.append(f"| {m} {X}+{k} | {z['letters'] or '-'} | {z['false']} | {stored.certificate_cell(z)} | "+" | ".join(f"{s:+.1f}" for s in z["support"])+f" | {z['lead']+0:+.2f} | {z['stopped']} / {z['solves']}, {z['gap']:.1f} | {stored.add_other([z])} | {z['hours']:.1f} |")
        E = [(z["X"], z["k"], z["economics"]) for z in Z if z["feeder"] == x and "economics" in z]
        L += ["", "| probing day | orders | customers | CNY committed / settled | kWh delivered | hours at the cap (kW) | order problems by solver state |", "|---|---:|---:|---:|---:|---:|---|"]
        L += [f"| {X}+{k} | {e['orders']} | {e['participants']} | {e['committed']:.0f} / {e['settled']:.0f} | {e['kwh_delivered']:.1f} | {e['at_cap']} ({e['cap']:.1f}) | {', '.join(f'{a}: {b}' for a, b in sorted(e['status'].items()))} |" for X, k, e in sorted(E, key=lambda q: q[:2])]
        twice = [(f"{X}+{k}", g("NOORD", X, k), g("PROP", X+k, 0)) for X in LONG for k in range(1, LONG[X]+1) if g("NOORD", X, k) and g("PROP", X+k, 0)]
        L += ["", f"**The same readings twice.** A chain of probing days without orders has the readings of as many ordinary days, so NOORD X+k and PROP on X+k ordinary days answer the same question from another start. The same tree: {sum(a['twice'] is None for _, a, _ in twice)} of {len(twice)}."
              + "".join(f" NOORD {t} ends at {acc(a):.1f}%, PROP {d['X']}+0 at {acc(d):.1f}%; NOORD's tree scores {-a['twice'][0]:+.2f} better (with the penalty of the ordinary run {-a['twice'][1]:+.2f})." for t, a, d in twice if a["twice"])]
        L.append("")
        need = [("PROP", d, 0) for d in ORDINARY]+[(m, X, k) for X in LONG for m in ("NOORD", "PROP") for k in range(1, LONG[X]+1)]
        if all((x, *q) in get for q in need):
            A1, W = acc(g("PROP", 5, 1)), {d: acc(g("PROP", d, 0)) for d in ORDINARY}
            enough = [d for d in ORDINARY if all(W[e] >= A1-1e-9 for e in ORDINARY if e >= d)]
            late = mean([acc(g("PROP", 5, k)) for k in (4, 5)])-A1
            order = {X: mean([acc(g("PROP", X, k))-acc(g("NOORD", X, k)) for k in range(2 if X == 5 else 1, LONG[X]+1)]) for X in LONG}
            plain = {X: mean([acc(g("PROP", X, k))-W[X+k] for k in range(2 if X == 5 else 1, LONG[X]+1)]) for X in LONG}
            L += [f"**The reading fixed before the runs, {x}:**", "",
                  f"1. Ordinary days that do as well as five days and one with orders ({A1:.1f}%), at every longer length too: **{enough[0] if enough else 'not within 20'}**.",
                  f"2. Four and five days with orders against one: {late:+.1f} points, **{word(late)}**.",
                  f"3. Orders against the same days without orders: {order[5]:+.1f} points after 5 ordinary days (5+2 to 5+5), **{word(order[5])}**; {order[10]:+.1f} after 10 (10+1 to 10+3), **{word(order[10])}**.",
                  f"4. Orders against PROP on as many ordinary days: {plain[5]:+.1f} points after 5, **{word(plain[5])}**; {plain[10]:+.1f} after 10, **{word(plain[10])}**.", ""]
    text = "\n".join(L)+"\n"
    if out:
        Path(out).write_text(text, encoding="utf-8", newline="\n")
    print(text)


def figure(path, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from sf_figures import BLUE, INK, ORANGE, PALE, SOFT
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
    Z = [z for p in path.split(",") for z in json.load(open(p))["records"]]
    fig, ax = plt.subplots(1, 2, figsize=(9.2, 3.9), sharey=True)
    for a, x in zip(ax, FEEDERS):
        V = {(z["method"], z["X"], z["k"]): acc(z) for z in Z if z["feeder"] == x}
        a.plot(ORDINARY, [V["SB", d, 0] for d in ORDINARY], color=SOFT, lw=1.3, ls=(0, (2, 2)), label="SB, ordinary days only")
        a.plot(ORDINARY, [V["PROP", d, 0] for d in ORDINARY], color=INK, lw=1.8, marker="s", ms=4.5, label="PROP, ordinary days only")
        for X, c, m in ((5, BLUE, "o"), (10, ORANGE, "D")):
            k = range(1, LONG[X]+1)
            a.plot([X, *[X+i for i in k]], [V["PROP", X, 0], *[V["PROP", X, i] for i in k]], color=c, lw=2, marker=m, ms=6, mec="white", mew=.8, zorder=4, label=f"PROP, {X} ordinary days, then days with orders")
            a.plot([X+i for i in k], [V["NOORD", X, i] for i in k], color=c, ls="", marker=m, ms=9, mfc="none", mew=1.2, zorder=3, label=f"the same days after {X}, without orders")
        a.set(xticks=[5, 6, 7, 8, 9, 10, 11, 12, 13, 16, 20], ylim=(0, 104), xlabel="days of readings in all")
        a.set_title(f"{x}, {next(z['n'] for z in Z if z['feeder'] == x)} customers", loc="left", fontweight="bold", color=INK)
        a.grid(axis="y", color=PALE, lw=.5)
        a.set_axisbelow(True)
        a.tick_params(length=0)
    ax[0].set_ylabel("MAST accuracy, % of customers")
    h, l = ax[0].get_legend_handles_labels()
    fig.tight_layout(rect=(0, 0, 1, .86))
    o = (1, 0, 2, 3, 4, 5)
    fig.legend([h[i] for i in o], [l[i] for i in o], loc="upper center", ncol=3, frameon=False, fontsize=8)
    fig.savefig(out, dpi=200, metadata={"Software": None})


if __name__ == "__main__":
    a = sys.argv[1:]
    dict(measure=measure, show=show, figure=figure)[a[0]](*a[1:])
