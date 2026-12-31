"""The figures of the evidence package.

    python -B figures.py data RUNS OUT         the plotted numbers -> OUT/figdata/*.csv, and the trees with their customers -> OUT/figdata/trees_*.json (needs ptid on the path, no solver)
    python -B figures.py draw OUT              OUT/figdata -> OUT/figures/*.pdf, *.png and OUT/FIGURES.md (needs matplotlib only: change a figure here, or its numbers there, and draw again)

Colours, names and sizes: style.py. The trees with customer numbers are kept on the author's PC, their checksums in the repository."""

import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE)]
import style as S  # noqa: E402

load = lambda p: json.loads(Path(p).read_text(encoding="utf-8"))
acc = lambda q: 100*q["kept"]/q["n"]
# figure: feeder, days in all of the widest panel ... (title, method, ordinary days, probing days); an ordinary-day panel or NOORD comes before the panels with orders
TREES = dict(fig1_f34_trees=("F34", [("PROP, 8 ordinary days", "PROP", 8, 0), ("NOORD 5+3: three days without orders", "NOORD", 5, 3), ("PROP 5+3: three days with orders", "PROP", 5, 3), ("PROP 5+5: five days with orders", "PROP", 5, 5)]),
             fig5_f101_trees=("F101", [("PROP, 5 ordinary days", "PROP", 5, 0), ("NOORD 5+1: a sixth day without orders", "NOORD", 5, 1), ("PROP 5+1: a sixth day with orders", "PROP", 5, 1)]))


# ------------------------------------------------------------------ data
def write(p, head, rows):
    with open(p, "w", encoding="utf-8", newline="") as g:
        csv.writer(g, lineterminator="\n").writerows([head, *rows])


def read(p):
    with open(p, encoding="utf-8", newline="") as g:
        return list(csv.DictReader(g))


def data(runs, out):
    from ptid.method.mast import agreement
    from ptid.method.sets import canonical
    import evidence as E
    runs, D = Path(runs), Path(out)/"figdata"
    D.mkdir(parents=True, exist_ok=True)
    R = load(runs/"LONG/read.json")["records"]
    facts = load(runs/"EVID/facts/screened.json")
    get = {(q["feeder"], q["method"], q["X"], q["k"]): q for q in R}
    for name, (x, P) in TREES.items():
        n = get[x, "PROP", 5, 0]["n"]
        truth = canonical(tuple(t) for t in facts[f"main_edp_feeder_{x}S3M_0_n{n}_s81"]["truth"])
        order = sorted(truth, key=lambda T: (-len(T), min(T)))
        panels, rows = [], []
        for title, m, X, k in P:
            q = get[x, m, X, k]
            T = canonical(tuple(t) for t in q["tree"])
            kept = sorted(int(i) for i in agreement(T, truth, n)[2] if i < n)
            assert len(kept) == q["kept"], (x, m, X, k)
            panels.append(dict(title=title, orders=m == "PROP" and k > 0, tree=[sorted(t) for t in T], counted=kept, accuracy=round(acc(q), 1)))
            for L in sorted(T, key=lambda T: (-len(T), min(T))):
                U = max(order, key=lambda U: len(set(L) & set(U))/len(set(L) | set(U)))
                rows.append([title, f"{acc(q):.1f}", S.LETTERS[order.index(U)], len(L), len(U), "yes" if L in truth else "no: a part of the true line" if set(L) < set(U) else "no"])
            rows += [[title, f"{acc(q):.1f}", S.LETTERS[order.index(U)], 0, len(U), "missing"] for U in order if U not in T]
        (D/f"{name}.json").write_text(json.dumps(dict(feeder=x, n=n, truth=[sorted(t) for t in order], panels=panels))+"\n", encoding="utf-8", newline="\n")
        write(D/f"{name}.csv", ["panel", "MAST accuracy, %", "line", "customers in the found line", "customers in the true line", "true"], rows)
    write(D/"fig2_days.csv", ["feeder", "method", "ordinary days", "probing days", "days in all", "MAST accuracy, %", "customers counted", "customers"],
          [[x, m if k or m == "SB" else "ordinary", X, k, X+k, f"{acc(q):.4f}", q["kept"], q["n"]] for (x, m, X, k), q in sorted(get.items()) if m in ("PROP", "NOORD") and X+k <= 13])
    rows = []
    for k in range(6):
        for m in ("NOORD", "PROP") if k else ("ordinary",):
            q = get["F34", "PROP" if m == "ordinary" else m, 5, k]
            for L in "DFG":
                rows.append([m, 5, k, 5+k, L, q["sizes"][S.LETTERS.index(L)], q["support"][S.LETTERS.index(L)], "yes" if L in q["letters"] else "no"])
    write(D/"fig3_support.csv", ["method", "ordinary days", "probing days", "days in all", "line", "customers", "support", "line in the found tree"], rows)
    if (runs/"LONGS/read.json").exists():
        A, B = [], []
        for q in sorted(load(runs/"LONGS/read.json")["records"], key=lambda q: (q["scenario"], q["k"], q["method"])):
            m = q["method"] if q["k"] else "ordinary"
            A.append([q["scenario"], m, 5, q["k"], 5+q["k"], f"{acc(q):.4f}", q["kept"], q["n"], q["found"], q["false"]])
            B += [[q["scenario"], m, 5, q["k"], 5+q["k"], L, q["sizes"][S.LETTERS.index(L)], q["support"][S.LETTERS.index(L)], "yes" if L in q["letters"] else "no"] for L in "DFG"]
        write(D/"fig6_f34_scenarios.csv", ["scenario", "method", "ordinary days", "probing days", "days in all", "MAST accuracy, %", "customers counted", "customers", "true lines found", "false lines"], A)
        write(D/"fig7_f34_support.csv", ["scenario", "method", "ordinary days", "probing days", "days in all", "line", "customers", "support", "line in the found tree"], B)
    ev, rows = E.Evidence(runs, out), []
    for s in (1, 2, 3):
        for c in ev.rf2_cases(s):
            for m in ("PROP 5+0", "NOORD 5+1", "PROP 5+1"):
                rows.append([c["feeder"], s, c["case"], "ordinary" if m == "PROP 5+0" else m.split()[0], m.split()[1], f"{acc(c[m]):.4f}"])
    write(D/"fig4_load.csv", ["feeder", "load", "scenario", "method", "days", "MAST accuracy, %"], rows)
    print("figdata:", ", ".join(sorted(p.name for p in D.iterdir())))


# ------------------------------------------------------------------ figures 1 and 5: trees
def runs_of(I):
    """0, 1, 2, 5 -> 0-2, 5"""
    out = []
    for i in sorted(I):
        if out and out[-1][1] == i-1:
            out[-1][1] = i
        else:
            out.append([i, i])
    return ", ".join(f"{a}" if a == b else f"{a}, {b}" if b == a+1 else f"{a}-{b}" for a, b in out)


def trees(plt, out, name, shape, size, legend):
    from matplotlib.lines import Line2D
    from matplotlib.patheffects import withStroke
    c = load(Path(out)/"figdata"/f"{name}.json")
    n, truth, panels = c["n"], [frozenset(T) for T in c["truth"]], c["panels"]
    letter = lambda T: S.LETTERS[truth.index(T)]
    inner = {i: min((T for T in truth if i in T), key=len, default=None) for i in range(n)}
    over = lambda T, W: min((U for U in W if T < U), key=len, default=None)
    like = lambda T: max(truth, key=lambda U: len(T & U)/len(T | U))
    # one place for every customer in all panels: the customers of one innermost line side by side, those that a tree puts elsewhere next to where they go
    middle = lambda T: sum(T)/len(T) if T else n/2
    moved = {i for q in panels for T in map(frozenset, q["tree"]) for i in like(T)-T}
    group = lambda i: min(inner[i])
    side = {i: (i in moved) == (middle(inner[i]) < middle(over(inner[i], truth))) for i in range(n) if inner[i]}
    order, x, at = sorted(side, key=lambda i: (group(i), side[i], i)), {}, 0.
    for a, b in zip([None]+order[:-1], order):
        at += 0 if a is None else 1. if inner[a] == inner[b] else 1.9
        x[b] = at
    width, deep = at, max(sum(T < U for U in truth) for T in truth)
    mid = lambda T: (min(x[i] for i in T)+max(x[i] for i in T))/2
    P = {T: (mid(T), deep+1.-sum(T < U for U in truth)) for T in truth}
    HEAD = (width/2, deep+2.)
    dot = {i: (x[i], 0.) if i in x else (HEAD[0]-.12*width, HEAD[1]) for i in range(n)}        # a customer at the head itself stays there
    before = {frozenset(T) for q in panels if not q["orders"] for T in q["tree"]}
    fig, axs = plt.subplots(*shape, figsize=size, gridspec_kw=dict(hspace=.17, wspace=.05, left=.005, right=.995, top=legend["top"], bottom=legend["bottom"]))
    ms, up_, dx = 3.3 if n < 50 else 2.6, deep+2, width/38

    def name_it(ax, T, words, **k):                                            # beside the line's end, on the side away from the line above it; at the left edge above it, straight under the head below it
        u, (a, b) = over(T, truth), P[T]
        free = a-(P[u][0] if u else HEAD[0])
        a, b, ha, va = (a, b-.05*up_, "center", "top") if abs(free) < .02*width and "missing" in words else (a, b+.055*up_, "center", "bottom") if a < .12*width else (a-dx, b+.04*up_, "right", "bottom") if free < 0 else (a+dx, b+.04*up_, "left", "bottom")
        ax.text(a, b, words, ha=ha, va=va, fontsize=7.5, zorder=8, path_effects=[withStroke(linewidth=2.2, foreground="white")], **k)
    for ax, tag, q in zip(axs.flat, "abcdef", [None, *panels]):
        tree = truth if q is None else [frozenset(T) for T in q["tree"]]
        counted = set(range(n)) if q is None else set(q["counted"])
        place = {T: P[like(T)] for T in tree}
        assert len(set(place.values())) == len(tree), "two lines at one place"
        xy, off = lambda T: HEAD if T is None else place[T], {}
        for i in range(n):                                                     # service cables
            u = over(frozenset([i]), tree)
            wrong = q is not None and (None if u is None else like(u)) != inner[i]
            ax.plot(*zip(xy(u), dot[i]), color=S.WRONG if wrong else S.PALE, lw=.7 if wrong else .45, alpha=.7 if wrong else 1, zorder=3 if wrong else 1, solid_capstyle="round")
            ax.plot(*dot[i], "o", ms=ms, mfc=S.ORDINARY if i in counted else "white", mec=S.ORDINARY if i in counted else S.GRAY, mew=.6, zorder=5)
            if wrong:
                off.setdefault(inner[i], []).append(i)
        for I in off.values():
            ax.text(sum(x[i] for i in I)/len(I), -.05*up_, runs_of(I), ha="center", va="top", fontsize=6.2, color=S.WRONG)
        for T in tree:
            exact, U = T in truth, like(T)
            gained = q is not None and exact and T not in before
            col, (a, b) = S.ORDERS if gained else S.ORDINARY if exact else S.WRONG, place[T]
            ax.plot(*zip(xy(over(T, tree)), (a, b)), color=col, lw=2.8 if gained else 1.5, zorder=4 if gained else 2, solid_capstyle="round")
            ax.plot(a, b, "s" if exact else "D", ms=6.2 if gained else 4.6, mfc=col if exact else "white", mec=col, mew=1.3, zorder=6)
            name_it(ax, U, letter(U)+(f": {len(T)}" if q is None else "" if exact else f": {len(T)} of {len(U)}"), fontweight="bold" if gained else "normal", color=S.ORDINARY if exact else S.WRONG)
        for T in truth:                                                        # a true line that is not there
            if T not in [like(U) for U in tree]:
                u = over(T, truth)
                ax.plot(*P[T], "s", ms=5.6, mfc="white", mec=S.WRONG, mew=1.1, zorder=6)
                ax.plot(*zip(xy(u) if u in place else HEAD, P[T]), color=S.WRONG, lw=1.3, ls=(0, (2, 1.6)), zorder=4)
                name_it(ax, T, f"{letter(T)} missing", color=S.WRONG)
        ax.plot(*HEAD, "^", ms=6.5, color=S.ORDINARY, zorder=6)
        ax.text(HEAD[0]+dx, HEAD[1]+.005*up_, "feeder head", ha="left", va="center", fontsize=6.6, color=S.GRAY)
        S.title(ax, tag, "Ground truth" if q is None else q["title"])
        ax.text(width+.06*width, HEAD[1]-.07*up_, f"{n} customers, {len(truth)} lines" if q is None else f"{q['accuracy']:.1f}%", ha="right", va="center", fontsize=7.5 if q is None else 12, fontweight="normal" if q is None else "bold")
        if q is not None:
            ax.text(width+.06*width, HEAD[1]-.175*up_, f"{len(counted)} of {n} customers", ha="right", va="center", fontsize=6.6, color=S.GRAY)
        ax.set(xlim=(-.03*width, 1.065*width), ylim=(-.155*up_, HEAD[1]+.075*up_))
        ax.axis("off")
    line = lambda **k: Line2D([], [], **k)
    H = [line(color=S.ORDERS, lw=2.8, marker="s", ms=6, label="true line, found only with orders"), line(color=S.ORDINARY, lw=1.5, marker="s", ms=4.6, label="true line, found exactly"),
         line(color=S.WRONG, lw=1.5, marker="D", mfc="white", mew=1.3, ms=4.6, label="false line: only a part of a true line"), line(color=S.WRONG, lw=1.3, ls=(0, (2, 1.6)), marker="s", mfc="white", ms=5.6, label="true line not found"),
         line(color=S.WRONG, lw=.8, marker="o", mfc="white", mec=S.GRAY, mew=.6, ms=3.3, label="customer at the wrong junction (number)"), line(color=S.ORDINARY, ls="", marker="o", ms=3.3, label="customer counted by MAST"),
         line(color=S.GRAY, ls="", marker="o", mfc="white", mew=.6, ms=3.3, label="customer not counted")]
    if len(axs.flat) > len(panels)+1:
        axs.flat[-1].axis("off")
        axs.flat[-1].legend(handles=H, loc="center", ncol=1, frameon=False, fontsize=7, labelspacing=.75, handlelength=2.6)
    else:
        fig.legend(handles=H, loc="lower center", ncol=4, frameon=False, fontsize=6.8, handletextpad=.6, columnspacing=1.5, handlelength=2.2, labelspacing=.45, bbox_to_anchor=(.5, -.005))
    S.save(fig, Path(out)/"figures", name)
    plt.close(fig)


# ------------------------------------------------------------------ figure 2: accuracy against days
def days(plt, out, name="fig2_days"):
    from matplotlib.lines import Line2D
    R = read(Path(out)/"figdata"/f"{name}.csv")
    fig, axs = plt.subplots(1, 2, figsize=(S.WIDTH, 2.75), sharey=True, gridspec_kw=dict(left=.062, right=.985, top=.80, bottom=.145, wspace=.07))
    for ax, tag, x in zip(axs, "ab", ("F101", "F34")):
        V = {(r["method"], int(r["ordinary days"]), int(r["probing days"])): float(r["MAST accuracy, %"]) for r in R if r["feeder"] == x}
        o = sorted(X for m, X, k in V if m == "ordinary")
        ax.plot(o, [V["ordinary", d, 0] for d in o], zorder=3, lw=1.1, ms=3.6, **{k: v for k, v in S.METHODS["ordinary"].items() if k != "label"})
        for X in (5, 10):
            for m, z in (("NOORD", 2), ("PROP", 4)):
                k = sorted(k for a, b, k in V if (a, b) == (m, X))
                new = X == 10
                ax.plot([X, *(X+i for i in k)], [V["ordinary", X, 0], *(V[m, X, i] for i in k)], color=S.METHODS[m]["color"], lw=1.4 if new else 2.2, ls=(0, (3, 1.6)) if new else "-", zorder=z)
                ax.plot([X+i for i in k], [V[m, X, i] for i in k], S.METHODS[m]["marker"], color=S.METHODS[m]["color"], mfc="white" if new else S.METHODS[m]["color"], mec=S.METHODS[m]["color"] if new else "white", mew=1.2 if new else .7,
                        ms=(7.4 if m == "NOORD" else 5.6) if not new else 5, zorder=z+.5)
        n = next(r["customers"] for r in R if r["feeder"] == x)
        S.title(ax, tag, f"{x}, {n} customers")
        ax.set(xticks=range(5, 14), xlim=(4.7, 13.4), ylim=(0, 104), yticks=range(0, 101, 20), xlabel="days of readings in all")
        ax.grid(axis="y")
        e = V["PROP", 5, 5]
        ax.annotate(f"{e:.1f}", (10, e), (0, 6), textcoords="offset points", ha="center", fontsize=7, color=S.ORDINARY)
        e = V["NOORD", 5, 5]
        ax.annotate(f"{e:.1f}", (10, e), (3, -11 if x == "F101" else 8), textcoords="offset points", ha="left" if x == "F101" else "center", fontsize=7, color=S.ORDINARY)
        if x == "F34":
            ax.annotate(f"{V['ordinary', 10, 0]:.1f}", (10, V["ordinary", 10, 0]), (0, -11), textcoords="offset points", ha="center", fontsize=7, color=S.ORDINARY)
    axs[0].set_ylabel("MAST accuracy, % of customers")
    g = lambda m, new=False: Line2D([], [], color=S.METHODS[m]["color"], marker=S.METHODS[m]["marker"], lw=1.4 if new else 2.2, ls=(0, (3, 1.6)) if new else "-", mfc="white" if new else S.METHODS[m]["color"], ms=5)
    H = [(g("PROP"), "PROP: 5 ordinary days, then days with orders"), (g("PROP", True), "the same after 10 ordinary days"), (g("NOORD"), "NOORD: the same days without orders"), (g("NOORD", True), "the same after 10 ordinary days"),
         (Line2D([], [], color=S.ORDINARY, marker="s", lw=1.1, ms=3.6), "PROP: ordinary days only")]
    fig.legend([h for h, _ in H], [t for _, t in H], loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(.5, 1.01), columnspacing=1.8, handlelength=2.8)
    S.save(fig, Path(out)/"figures", name)
    plt.close(fig)


# ------------------------------------------------------------------ figure 3: the support of D, F, G
def support(plt, out, name="fig3_support"):
    from matplotlib.lines import Line2D
    R = read(Path(out)/"figdata"/f"{name}.csv")
    fig, axs = plt.subplots(1, 3, figsize=(S.WIDTH, 2.6), sharey=True, gridspec_kw=dict(left=.083, right=.985, top=.79, bottom=.15, wspace=.08))
    for ax, tag, L in zip(axs, "abc", "DFG"):
        Q = [r for r in R if r["line"] == L]
        s, = [r for r in Q if r["method"] == "ordinary"]
        ax.axhline(0, color=S.ORDINARY, lw=.8)
        for m in ("NOORD", "PROP"):
            P = [s, *sorted((r for r in Q if r["method"] == m), key=lambda r: int(r["days in all"]))]
            a = [(int(r["days in all"]), float(r["support"]), r["line in the found tree"] == "yes") for r in P]
            ax.plot([p[0] for p in a], [p[1] for p in a], color=S.METHODS[m]["color"], lw=2, zorder=3)
            for d, v, f in a[1:]:
                ax.plot(d, v, S.METHODS[m]["marker"], ms=6, mfc=S.METHODS[m]["color"] if f else "white", mec=S.METHODS[m]["color"], mew=1.3, zorder=4)
            ax.annotate(f"{a[-1][1]:+.1f}", (a[-1][0], a[-1][1]), (0, 7 if m == "PROP" else -12), textcoords="offset points", ha="center", fontsize=7)
        ax.plot(5, float(s["support"]), "s", ms=5, mfc=S.ORDINARY if s["line in the found tree"] == "yes" else "white", mec=S.ORDINARY, mew=1.2, zorder=5)
        S.title(ax, tag, f"line {L}, {s['customers']} customers")
        ax.set(xticks=range(5, 11), xlim=(4.6, 10.5), ylim=(-16, 56), yticks=range(-10, 51, 10), xlabel="days of readings in all")
        ax.grid(axis="y")
    axs[2].text(7.5, 35, "above 0: the readings favour the true line\nbelow 0: the score is better without it", ha="center", va="center", fontsize=6.8, color=S.GRAY, linespacing=1.5, bbox=dict(fc="white", ec="none", pad=1.5))
    axs[0].set_ylabel("support of the true line\n(score without it, less with it)")
    k = lambda m, f: Line2D([], [], color=S.METHODS[m]["color"], marker=S.METHODS[m]["marker"], lw=2, ms=6, mew=1.3, mfc=S.METHODS[m]["color"] if f else "white")
    H = [(k("PROP", False), "PROP, days with orders after 5 ordinary days"), (k("NOORD", False), "NOORD, the same days without orders"), (Line2D([], [], color=S.GRAY, marker="o", ls="", ms=6, mfc=S.GRAY), "filled: the line is in the found tree"),
         (Line2D([], [], color=S.GRAY, marker="o", ls="", ms=6, mfc="white", mew=1.3), "open: it is not"), (Line2D([], [], color=S.ORDINARY, marker="s", ls="", ms=5, mfc="white", mew=1.2), "after 5 ordinary days")]
    fig.legend([h for h, _ in H], [t for _, t in H], loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(.5, 1.015), columnspacing=1.8, handlelength=2.6)
    S.save(fig, Path(out)/"figures", name)
    plt.close(fig)


# ------------------------------------------------------------------ figure 4: load x 1, x 2, x 3
def scales(plt, out, name="fig4_load"):
    from matplotlib.lines import Line2D
    R = read(Path(out)/"figdata"/f"{name}.csv")
    M, dx = ("ordinary", "NOORD", "PROP"), 1.
    fig, axs = plt.subplots(1, 2, figsize=(S.WIDTH, 2.75), sharey=True, gridspec_kw=dict(left=.062, right=.985, top=.85, bottom=.085, wspace=.07))
    for ax, tag, x in zip(axs, "ab", ("F101", "F34")):
        for s in (1, 2, 3):
            V = {(r["method"], int(r["scenario"])): float(r["MAST accuracy, %"]) for r in R if (r["feeder"], int(r["load"])) == (x, s)}
            at = [(s-1)*4+j*dx for j in range(3)]
            for k in range(4):
                y = [V[m, k] for m in M]
                ax.plot(at, y, color=S.PALE, lw=.9, zorder=1)
                for a, m, v in zip(at, M, y):
                    ax.plot(a, v, S.METHODS[m]["marker"], ms=4.4, mfc="white", mec=S.METHODS[m]["color"], mew=1.1, zorder=3)
            for a, m in zip(at, M):
                v = sum(V[m, k] for k in range(4))/4
                ax.plot([a-.4, a+.4], [v, v], color=S.METHODS[m]["color"], lw=2.6, zorder=2, solid_capstyle="butt")
                ax.text(a, 5, f"{v:.1f}", ha="center", va="center", fontsize=7)
        ax.text(-.75, 11.5, "average", ha="left", va="center", fontsize=6.6, color=S.GRAY)
        S.title(ax, tag, f"{x}, {dict(F101=39, F34=61)[x]} customers")
        ax.set(xticks=[1, 5, 9], xticklabels=["load x 1", "load x 2", "load x 3"], xlim=(-.8, 10.8), ylim=(0, 104), yticks=range(0, 101, 20))
        ax.tick_params(axis="x", length=0)
        ax.grid(axis="y")
    axs[0].set_ylabel("MAST accuracy, % of customers")
    t = dict(ordinary="PROP after 5 ordinary days", NOORD="NOORD 5+1: a sixth day without orders", PROP="PROP 5+1: a sixth day with orders")
    H = [Line2D([], [], color=S.METHODS[m]["color"], marker=S.METHODS[m]["marker"], lw=3.2, ms=5, mfc="white", mew=1.1, label=t[m]) for m in M]+[Line2D([], [], color=S.PALE, lw=.9, marker="o", ms=4.4, mfc="white", mec=S.GRAY, label="one scenario")]
    fig.legend(handles=H, loc="upper center", ncol=4, frameon=False, bbox_to_anchor=(.5, 1.01), columnspacing=1.5, handlelength=2.4)
    S.save(fig, Path(out)/"figures", name)
    plt.close(fig)


# ------------------------------------------------------------------ figures 6 and 7: F34's four scenarios, three probing days
def scenarios(plt, out, name="fig6_f34_scenarios"):
    from matplotlib.lines import Line2D
    R = read(Path(out)/"figdata"/f"{name}.csv")
    fig, axs = plt.subplots(1, 4, figsize=(S.WIDTH, 2.35), sharey=True, gridspec_kw=dict(left=.062, right=.985, top=.80, bottom=.165, wspace=.09))
    for ax, tag, k in zip(axs, "abcd", (1, 2, 3, 0)):
        V = {(r["method"], int(r["days in all"])): float(r["MAST accuracy, %"]) for r in R if int(r["scenario"]) == k}
        end = {}
        for m, z in (("NOORD", 3), ("PROP", 4)):
            a = [(5, V["ordinary", 5]), *sorted((d, v) for (q, d), v in V.items() if q == m)]
            ax.plot(*zip(*a), color=S.METHODS[m]["color"], lw=2.2, zorder=z)
            ax.plot(*zip(*a[1:]), S.METHODS[m]["marker"], color=S.METHODS[m]["color"], mec="white", mew=.7, ms=7.4 if m == "NOORD" else 5.6, zorder=z+.5)
            end[m] = a[-1]
        ax.plot(5, V["ordinary", 5], "s", color=S.ORDINARY, ms=4.6, zorder=6)
        up = end["PROP"][1] >= end["NOORD"][1]
        for m in ("PROP", "NOORD") if end["PROP"][1] != end["NOORD"][1] else ("PROP",):
            ax.annotate(f"{end[m][1]:.1f}", end[m], (0, 7 if (m == "PROP") == up else -13), textcoords="offset points", ha="center", fontsize=7)
        S.title(ax, tag, f"scenario {k}")
        ax.set(xticks=range(5, 9), xlim=(4.7, 8.5), ylim=(0, 104), yticks=range(0, 101, 20), xlabel="days of readings in all")
        ax.grid(axis="y")
    axs[0].set_ylabel("MAST accuracy, % of customers")
    H = [Line2D([], [], color=S.METHODS[m]["color"], marker=S.METHODS[m]["marker"], lw=2.2, ms=5, label=t) for m, t in (("PROP", "PROP: 5 ordinary days, then days with orders"), ("NOORD", "NOORD: the same days without orders"))]
    fig.legend(handles=[*H, Line2D([], [], color=S.ORDINARY, marker="s", ls="", ms=4.6, label="after 5 ordinary days")], loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(.5, 1.01), columnspacing=1.8, handlelength=2.8)
    S.save(fig, Path(out)/"figures", name)
    plt.close(fig)


def supports(plt, out, name="fig7_f34_support"):
    from matplotlib.lines import Line2D
    R = read(Path(out)/"figdata"/f"{name}.csv")
    top = 10*(max(float(r["support"]) for r in R)//10+1)+4
    fig, axs = plt.subplots(3, 4, figsize=(S.WIDTH, 4.9), sharex=True, sharey=True, gridspec_kw=dict(left=.083, right=.985, top=.885, bottom=.085, wspace=.08, hspace=.12))
    for i, L in enumerate("DFG"):
        for j, k in enumerate((1, 2, 3, 0)):
            ax, Q = axs[i][j], [r for r in R if r["line"] == L and int(r["scenario"]) == k]
            s, = [r for r in Q if r["method"] == "ordinary"]
            ax.axhline(0, color=S.ORDINARY, lw=.8)
            for m in ("NOORD", "PROP"):
                a = [(int(r["days in all"]), float(r["support"]), r["line in the found tree"] == "yes") for r in [s, *sorted((r for r in Q if r["method"] == m), key=lambda r: int(r["days in all"]))]]
                ax.plot([p[0] for p in a], [p[1] for p in a], color=S.METHODS[m]["color"], lw=1.8, zorder=3)
                for d, v, f in a[1:]:
                    ax.plot(d, v, S.METHODS[m]["marker"], ms=5.4, mfc=S.METHODS[m]["color"] if f else "white", mec=S.METHODS[m]["color"], mew=1.2, zorder=4)
            ax.plot(5, float(s["support"]), "s", ms=4.6, mfc=S.ORDINARY if s["line in the found tree"] == "yes" else "white", mec=S.ORDINARY, mew=1.1, zorder=5)
            if i == 0:
                ax.set_title(f"scenario {k}", loc="left", fontsize=8, fontweight="bold", pad=4)
            if j == 0:
                ax.set_ylabel(f"line {L} ({s['customers']} customers)\nsupport")
            if i == 2:
                ax.set_xlabel("days of readings in all")
            ax.set(xticks=range(5, 9), xlim=(4.6, 8.5), ylim=(-14, top))
            ax.grid(axis="y")
    k = lambda m: Line2D([], [], color=S.METHODS[m]["color"], marker=S.METHODS[m]["marker"], lw=1.8, ms=5.4, mew=1.2, mfc="white")
    g = lambda c: Line2D([], [], color=S.GRAY, marker="o", ls="", ms=5.4, mfc=c, mew=1.2)
    H = [(k("PROP"), "PROP, days with orders after 5 ordinary days"), (k("NOORD"), "NOORD, the same days without orders"), (g(S.GRAY), "filled: the line is in the found tree"), (g("white"), "open: it is not"), (Line2D([], [], color=S.ORDINARY, marker="s", ls="", ms=4.6, mfc="white", mew=1.1), "after 5 ordinary days")]
    fig.legend([h for h, _ in H], [t for _, t in H], loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(.5, 1.005), columnspacing=1.8, handlelength=2.6)
    S.save(fig, Path(out)/"figures", name)
    plt.close(fig)


def text(out):
    D = Path(out)/"figdata"
    V = {(r["feeder"], r["method"], int(r["ordinary days"]), int(r["probing days"])): float(r["MAST accuracy, %"]) for r in read(D/"fig2_days.csv")}
    L = ["# The figures", "", "Written by `figures.py`. Vector PDF and PNG (300 dpi) in `figures/`; the plotted numbers in `figdata/`; colours and names in `style.py`. To change a figure, edit its function or its CSV and run `python figures.py draw .` in this folder "
         "(figures 1 and 5 also need the two tree files with customer numbers, which are kept on the author's PC; their checksums are in `package.sha256`).", "",
         "All figures show **selected illustrative simulations** based on real feeder topologies and historical load profiles, load x 3 where nothing else is said, one draw of demand and noise, PROP's earlier probing settings.", ""]
    for name, head, body in (
        ("fig1_f34_trees", "1. F34: the tree after passive and probing days", f"Scenario 0, load x 3. Every customer has the same place in all panels. Without orders D is not found, F only in part and G not at all, after eight ordinary days and after NOORD 5+3 (the same tree). With orders F and D are found; after 5+3 only G is missing "
         f"({V['F34', 'PROP', 5, 3]:.1f}%), after 5+5 a line with eight of G's ten customers appears, which counts as a false line ({V['F34', 'PROP', 5, 5]:.1f}%). G itself is never found."),
        ("fig2_days", "2. Accuracy against days: F101 and F34", f"Scenario 0, load x 3. PROP on ordinary days only has the same readings as NOORD, so where these two differ the search made the difference (F34, ten days: {V['F34', 'ordinary', 10, 0]:.1f} and {V['F34', 'NOORD', 5, 5]:.1f}%). "
         "On F101 the orders are one day earlier; on F34 the gain stays."),
        ("fig3_support", "3. F34: how well the readings support D, F and G", "Scenario 0, load x 3. The support of a true line is how much worse the score of the true tree gets without it. **It is no certificate**: it needs the truth, which the method does not have. PROP certifies junction lines only; D, F and G hold no other line, so they are never certified. "
         "D is found in some trees and not in others at like support: the found tree also depends on every other line. Ordinary days have NOORD's readings and so its curve."),
        ("fig4_load", "4. The load scale: x 1, x 2, x 3", "F101 and F34, four scenarios each, the same cases at every load. Thin lines join the three results of one scenario, thick bars are averages. The scale also changes the size of the microgrids and the hour's cap."),
        ("fig5_f101_trees", "5. F101: the long line A one day earlier", f"Scenario 0, load x 3. With orders the line A (38 customers) is found on the sixth day ({V['F101', 'PROP', 5, 1]:.1f}% against {V['F101', 'NOORD', 5, 1]:.1f}%). A second day without orders finds it too ({V['F101', 'NOORD', 5, 2]:.1f}%, figure 2). "
         "Over the twelve cases of figure 4 with F101 this happens once: at x 3 scenarios 1 and 3 have A without orders on the sixth day, scenario 2 after five ordinary days.")):
        L += [f"## {head}", "", f"![{name}](figures/{name}.png)", "", body, ""]
    if (D/"fig6_f34_scenarios.csv").exists():
        import longs_read as LS
        W = {(int(r["scenario"]), r["method"], int(r["probing days"])): float(r["MAST accuracy, %"]) for r in read(D/"fig6_f34_scenarios.csv")}
        last = [W[k, "PROP", 3]-W[k, "NOORD", 3] for k in (1, 2, 3, 0)]
        L += ["## 6. F34: three probing days in four scenarios", "", "![fig6_f34_scenarios](figures/fig6_f34_scenarios.png)", "", f"Load x 3, study LONGS. PROP less NOORD after 5+3: {', '.join(f'{d:+.1f}' for d in last[:3])} points in scenarios 1 to 3 and {last[3]:+.1f} in scenario 0, which was chosen because the orders helped there. "
              f"By the rule fixed before the runs, for scenarios 1 to 3: **{LS.rule(last[:3])}** (mean {sum(last[:3])/3:+.1f}). There the gain is a more complete line F and comes on the third day; no further line is found exactly. In scenario 1 part of it can be the search (`../screened_feeders/RESULTS_LONGS.md`).", "",
              "## 7. F34: the support of D, F and G in four scenarios", "", "![fig7_f34_support](figures/fig7_f34_support.png)", "", "As figure 3. Support needs the truth and is no certificate. With orders the readings speak for F in all four scenarios after three days, without orders in none by more than 5. G stays unsupported.", ""]
    (Path(out)/"FIGURES.md").write_text("\n".join(L).rstrip()+"\n", encoding="utf-8", newline="\n")


def draw(out):
    plt = S.begin()
    trees(plt, out, "fig1_f34_trees", (3, 2), (S.WIDTH, 6.0), dict(top=.965, bottom=.0))
    trees(plt, out, "fig5_f101_trees", (2, 2), (S.WIDTH, 4.1), dict(top=.95, bottom=.10))
    days(plt, out)
    support(plt, out)
    scales(plt, out)
    if (Path(out)/"figdata/fig6_f34_scenarios.csv").exists():
        scenarios(plt, out)
        supports(plt, out)
    text(out)
    print("figures:", ", ".join(sorted(p.name for p in (Path(out)/"figures").glob("*.pdf"))))


if __name__ == "__main__":
    dict(data=data, draw=draw)[sys.argv[1]](*sys.argv[2:])
