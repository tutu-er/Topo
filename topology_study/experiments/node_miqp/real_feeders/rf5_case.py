"""RF5: one real feeder in detail (PLAN_RF.md, section 6). No search.

  data ROWS.jsonl FEEDER OUT.json    networks, true and found trees, impedances, score differences and search stages of the feeder's PROP runs
  draw OUT.json FOLDER               three figures: rf5_FEEDER_networks.png, _trees.png, _scores.png
  text OUT.json                      the numbers

The lines carry letters, A, B, ... from the head of the feeder on. A found line is "exact" when its customers are a true line's, "customers wrong" when it
shares at least half of the joint customers with a true line that is not found exactly, and false otherwise."""

import json
import math
import sys
from pathlib import Path

ONE = .5                                                   # a line of the tree is a true line's version from this similarity on
like = lambda a, b: len(set(a) & set(b))/len(set(a) | set(b))
LETTERS = "ABCDEFGHIJKLMNOP"


def pair(truth, tree):
    """For every true line: the found line that stands for it (exact, or at least half of the joint customers shared) or None; and the false lines.
    A found line stands for one true line only: the most similar pairs first."""
    truth, tree = [tuple(t) for t in truth], [tuple(t) for t in tree]
    out = {t: t for t in truth if t in tree}
    for v, t, g in sorted(((like(t, g), t, g) for t in truth if t not in out for g in tree if g not in truth), reverse=True):
        if v >= ONE and t not in out and g not in out.values():
            out[t] = g
    return [out.get(t) for t in truth], [g for g in tree if g not in out.values()]


def physical(x):
    """The feeder's own cable tree below its head: [[bus, parent, metres, customers at the bus]], the parent first."""
    import rf0_network as N
    import rf_cases as C
    from ptid.cases import edp_feeder as E
    C.make(x, 0, 8, 0)                                      # registers the feeder
    return N.raw(E.FEEDERS[N.NAME[x]]["head"], E.FEEDERS[N.NAME[x]]["pcc"])[2]["tree"]


def stages(row, truth):
    """[(name, H or None, true lines exactly there, true lines there)] along the run: builders, start, and each pass's steps."""
    a, out = row["arms"]["WGT"], []

    def add(name, T, H=None):
        p, false = pair(truth, T)
        out.append([name, H, sum(tuple(t) == g for t, g in zip(truth, p)), sum(g is not None for g in p), len(false), [None if g is None else tuple(t) == g for t, g in zip(truth, p)]])
    best = max(row["builder_trees"].items(), key=lambda bT: sum(g is not None for g in pair(truth, bT[1])[0]))
    add(f"best builder ({best[0]})", best[1])
    for i, p in enumerate(a["passes"]):
        for s, H in p["log"]["H"].items():
            if s == "start" and i:
                continue
            add(f"pass {i+1}: "+dict(start="start tree", price="scans + Re-selection", swap="exchanges", polish="polish").get(s, s), p["log"]["trees"][s], H)
    add("final tree", a["tree"], row["H"]["found"])
    return out


def data(rows, x, out):
    import rf3_events as V
    import rf_cases as C
    import rf_model as M
    from ptid.method.model import Fitter
    from ptid.method.sets import canonical
    from ptid.runs.node_study import Simulator
    R = [r for r in map(json.loads, open(rows, encoding="utf-8")) if r["arm"] == "PROP" and not r["key"].startswith("same") and r["layout"] == x and not r["key"].endswith("|1")]
    f = C.make(x, 0, 8, R[0]["feeder"]["start"], R[0].get("ohm", 1.)*1e-3)
    truth = sorted(canonical(f.truth()[0]), key=lambda c: (-len(c), c))
    # every error of any run is a competing structure; so is every true line taken out
    E = [((t,), ()) for t in truth]
    for r in R:
        E += [(tuple(m), tuple(g)) for m, g in V.events(canonical(f.truth()[0]), canonical(tuple(c) for c in r["arms"]["WGT"]["tree"]))]
    E = list(dict.fromkeys(E))
    res = dict(feeder=x, n=f.n, truth=truth, physical=physical(x), errors=E, runs=[])
    for r in sorted(R, key=lambda r: (r["draw"], r["days"])):
        g, dat, m = M.of_row(r)
        c = M.on(m, V.readings(g, None, random=0., fixed=False))
        tree = canonical(tuple(t) for t in r["arms"]["WGT"]["tree"])
        every = canonical([*truth, *tree, *(t for e in E for t in e[1])])
        fit, clean, own = Fitter(m, every), Fitter(c, every), Fitter(m, tree)
        fam, th = canonical([*tree, *own.base]), own.rss(tree)[1]
        ft = Fitter(c, canonical(truth))
        true_r = dict(zip(canonical([*truth, *ft.base]), ft.rss(canonical(truth))[1]))
        half = lambda F, T: F.rss(T)[0]/2+m.beta*len(T)
        T = canonical(truth)
        p, false = pair(truth, tree)
        res["runs"].append(dict(
            draw=r["draw"], days=r["days"], beta=m.beta, tree=tree, kept=V._kept(tree, T, g.n), H=r["H"]["found"]-r["H"]["true"], paired=p, false=false,
            r_true=[800*float(true_r[t]) for t in truth], r_found=[None if q is None else 800*float(th[fam.index(q)]) for q in p],
            # H of the true tree with this one error, less H of the true tree: above 0 the truth scores better
            seen=[half(fit, V.swapped(T, *e))-half(fit, T) for e in E], clean=[half(clean, V.swapped(T, *e))-half(clean, T) for e in E],
            moved=[[sorted(set(t)-set(q)), sorted(set(q)-set(t))] if q else None for t, q in zip(truth, p)], stages=stages(r, truth), hours=r["wall"]/3600))
        print(r["key"], res["runs"][-1]["kept"], "of", g.n, flush=True)
    Path(out).write_text(json.dumps(res))


def name(D, e):
    """An error in words: 'no C', 'C: 2 customers wrong', 'no C, D'."""
    m, g = e
    L = {tuple(t): LETTERS[i] for i, t in enumerate(D["truth"])}
    m, g = [tuple(t) for t in m], [tuple(t) for t in g]
    if not g:
        return "without "+", ".join(L[t] for t in m)
    if len(m) == len(g) == 1:
        d = len(set(m[0]) ^ set(g[0]))
        return f"{L[m[0]]}: {d} customer{'s' if d > 1 else ''} wrong"
    return ", ".join(L[t] for t in m)+f": {len(g)} other line{'s' if len(g) > 1 else ''}"


def text(path):
    D = json.load(open(path))
    print(f"{D['feeder']}: {D['n']} customers, {len(D['truth'])} lines")
    days = sorted({q["days"] for q in D["runs"]})
    print("line  customers  r mOhm    fitted r (draw 1 / draw 2; * = customers wrong, - = missing) at "+", ".join(map(str, days))+" days")
    for i, t in enumerate(D["truth"]):
        cell = []
        for d in days:
            z = []
            for q in D["runs"]:
                if q["days"] == d:
                    g = q["paired"][i]
                    z.append("-" if g is None else f"{q['r_found'][i]:.2f}"+("" if g == t else "*"))
            cell.append(" / ".join(z))
        print(f"{LETTERS[i]:4s} {len(t):10d} {D['runs'][0]['r_true'][i]:7.2f}    "+"   ".join(f"{c:>15s}" for c in cell))
    for q in D["runs"]:
        wrong = {i for m in q["moved"] if m for s in m for i in s}
        print(f"\ndraw {q['draw']+1}, {q['days']} days: {q['kept']} of {D['n']} kept, H found less true {q['H']:+.2f}, {q['hours']:.2f} h, false lines {len(q['false'])}, customers out of a line's place {len(wrong)}")
        for s in q["stages"]:
            print(f"   {s[0]:34s} H less final "+("      -" if s[1] is None else f"{s[1]-q['stages'][-1][1]:7.1f}")+f"   lines exact {s[2]}, there {s[3]} of {len(D['truth'])}, others {s[4]}")
    print("\nH with one error less H of the true tree (above 0: the truth scores better): readings / error-free readings, draw 1; draw 2")
    for k, e in enumerate(D["errors"]):
        z = ["  ".join(f"{q['seen'][k]:6.1f}/{q['clean'][k]:5.1f}" for q in D["runs"] if q["draw"] == w) for w in sorted({q["draw"] for q in D["runs"]})]
        print(f"{name(D, e):28s} "+"  |  ".join(z))


BLUE, ORANGE, AQUA, INK, SOFT, PALE = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#d9d9d9"


def style():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 9, "axes.edgecolor": SOFT, "axes.labelcolor": INK,
                         "xtick.color": SOFT, "ytick.color": SOFT, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .7, "savefig.dpi": 170, "text.color": INK})
    return plt


def order(truth, n):
    """The customers in the order of the true tree, so that every true line is one unbroken stretch."""
    T = [set(t) for t in truth]
    return sorted(range(n), key=lambda i: tuple(i not in t for t in T)+(i,))


def draw_networks(D, plt, out):
    P = D["physical"]
    kids, at = {}, {b: (p, m, c) for b, p, m, c in P}
    for b, p, m, c in P:
        kids.setdefault(p, []).append(b)
    x, y, count = {}, {}, {}
    for b, p, m, c in P:
        x[b] = x.get(p, 0.)+m
    for b, p, m, c in reversed(P):
        count[b] = c+sum(count[k] for k in kids.get(b, []))
    row = [0]

    def place(b):
        K = sorted(kids.get(b, []), key=lambda k: (count[k] == 0, count[k]))
        if not K:
            y[b] = row[0]
            row[0] += 1
        else:
            for k in K:
                place(k)
            y[b] = y[K[0]] if len(K) == 1 else (y[K[0]]+y[K[-1]])/2
    sys.setrecursionlimit(10000)
    head = P[0][0]
    place(head)
    fig, (a, c) = plt.subplots(1, 2, figsize=(11.5, 4.2), gridspec_kw=dict(wspace=.08, width_ratios=(1, 1.25)))
    for b, p, m, w in P[1:]:
        a.plot([x[p], x[p], x[b]], [y[p], y[b], y[b]], color=SOFT if count[b] else PALE, lw=1.4 if count[b] else .8, solid_capstyle="round", zorder=1)
    for b, p, m, w in P:
        if w:
            a.scatter([x[b]], [y[b]], s=26+3*w, color=BLUE, edgecolor="white", lw=1, zorder=3)
            up_ = p in y and y[p] < y[b]                    # the cable comes from below: the number goes above the dot
            a.annotate(f"{w}", (x[b], y[b]), xytext=(0, 8 if up_ else -9), textcoords="offset points", va="bottom" if up_ else "top", ha="center", fontsize=8.5)
    a.scatter([x[head]], [y[head]], marker="s", s=40, color=INK, zorder=3)
    a.set(yticks=[], xlabel="cable length from the feeder's head, m", title=f"{D['feeder']}: cables as installed ({len(P)} buses)")
    # the reduced network: resistance to scale along x
    T = [tuple(t) for t in D["truth"]]
    r = D["runs"][0]["r_true"]
    up = [min((j for j, s in enumerate(T) if set(t) < set(s)), key=lambda j: len(T[j]), default=None) for t in T]
    X, Y, leaf = {}, {}, [0]

    def put(i):
        X[i] = (X[up[i]] if up[i] is not None else 0.)+r[i]
        K = sorted((j for j in range(len(T)) if up[j] == i), key=lambda j: len(T[j]))
        for j in K:
            put(j)
        if K:
            Y[i] = sum(Y[j] for j in K)/len(K)
        else:
            Y[i] = leaf[0]
            leaf[0] += 1
    for i in sorted((i for i in range(len(T)) if up[i] is None), key=lambda i: len(T[i])):
        put(i)
    root = sum(Y[i] for i in range(len(T)) if up[i] is None)/sum(u is None for u in up)
    own = lambda i: len(set(T[i])-set().union(*(T[j] for j in range(len(T)) if up[j] == i)))
    for i in range(len(T)):
        x0, y0 = (X[up[i]], Y[up[i]]) if up[i] is not None else (0., root)
        c.plot([x0, x0, X[i]], [y0, Y[i], Y[i]], color=SOFT, lw=1.6, zorder=1)
        c.annotate(f"{LETTERS[i]}\n{r[i]:.2f} mΩ", (x0, Y[i]), xytext=(5, 8 if own(i) else 3), textcoords="offset points", fontsize=7.5, linespacing=1.05)
        if own(i):
            c.scatter([X[i]], [Y[i]], s=26+3*own(i), color=BLUE, edgecolor="white", lw=1, zorder=3)
            c.annotate(f"{own(i)}", (X[i], Y[i]), xytext=(0, -9), textcoords="offset points", va="top", ha="center", fontsize=8.5)
        else:
            c.scatter([X[i]], [Y[i]], s=16, color=INK, zorder=3)
    rest = D["n"]-len(set().union(*map(set, T)))
    c.scatter([0], [root], marker="s", s=40, color=INK, zorder=3)
    if rest:
        c.annotate(f"{rest}", (0, root), xytext=(-8, 0), textcoords="offset points", va="center", ha="right", fontsize=8.5)
    c.set(yticks=[], xlabel="resistance after the trunk, mΩ", title=f"The network to be found ({len(T)} lines)")
    c.margins(y=.18, x=.12)
    a.margins(x=.08, y=.13)
    for z in (a, c):
        z.spines["left"].set_visible(False)
    fig.text(.5, -.03, "Blue dots: customers (number at the dot). Black square: head of the feeder. Pale cables feed no customer.", ha="center", fontsize=8.5, color=SOFT)
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)


def draw_trees(D, plt, out):
    T, n = [tuple(t) for t in D["truth"]], D["n"]
    where = {i: k for k, i in enumerate(order(T, n))}
    days, draws = sorted({q["days"] for q in D["runs"]}), sorted({q["draw"] for q in D["runs"]})
    level = lambda L, t: sum(set(t) < set(s) for s in L)
    deep = 1+max(max(level(L, t) for t in L) for L in [T]+[[tuple(t) for t in q["tree"]] for q in D["runs"]] if L)
    fig, axs = plt.subplots(1+len(days), len(draws), figsize=(5.4*len(draws), .55+.24*deep*(1+len(days))+.35*len(days)), sharex=True, sharey=True, squeeze=False, gridspec_kw=dict(hspace=.5, wspace=.06))

    def bar(ax, L, t, color, label=None, hatch=None):
        k = sorted(where[i] for i in t)
        y, a, wide = level(L, t), k[0], (0, 0)
        for u, v in zip(k, k[1:]+[None]):
            if v != u+1:
                ax.add_patch(plt.Rectangle((a, y+.12), u-a+1, .76, facecolor=color, edgecolor="white", lw=.6, hatch=hatch))
                wide = max(wide, (u-a+1, a))
                a = v
        ax.plot([k[0], k[-1]+1], [y+.5]*2, color=color, lw=.8, zorder=0, solid_capstyle="butt")
        if label:
            ax.text(wide[1]+wide[0]/2, y+.5, label, ha="center", va="center", fontsize=7.5, color="white", fontweight="bold")
    for c, w in enumerate(draws):
        ax = axs[0][c]
        for i, t in enumerate(T):
            bar(ax, T, t, SOFT, LETTERS[i])
        ax.set_title(f"True lines  (noise draw {w+1})", loc="left", fontsize=9)
        for k, d in enumerate(days):
            ax = axs[k+1][c]
            q = next((q for q in D["runs"] if q["draw"] == w and q["days"] == d), None)
            if q is None:
                continue
            L = [tuple(t) for t in q["tree"]]
            lost = []
            for i, (t, g) in enumerate(zip(T, q["paired"])):
                if g is None:
                    lost.append(LETTERS[i])
                else:
                    bar(ax, L, tuple(g), BLUE if tuple(g) == t else ORANGE, LETTERS[i])
            for g in q["false"]:
                bar(ax, L, tuple(g), AQUA)
            ax.set_title(f"{d} days: {q['kept']} of {n} customers"+(f"; missing: {', '.join(lost)}" if lost else "")+(f"; {len(q['false'])} other" if q["false"] else ""), loc="left", fontsize=9)
    for ax in axs.ravel():
        ax.set(xlim=(0, n), ylim=(deep, 0), yticks=[])
        for s in ("left", "bottom"):
            ax.spines[s].set_visible(False)
        ax.tick_params(length=0)
        ax.set_facecolor("#f7f7f7")
    for ax in axs[-1]:
        ax.set_xlabel("customers, in the order of the true tree")
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(color=SOFT, label="true line"), Patch(color=BLUE, label="found exactly"), Patch(color=ORANGE, label="found, some customers wrong"), Patch(color=AQUA, label="other line")],
               loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(.5, .88+.24/fig.get_figheight()), fontsize=8.5)
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)


def draw_scores(D, plt, out):
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(13, 3.5), gridspec_kw=dict(wspace=.78, width_ratios=(1, 1.15, 1.15)))
    days, last = sorted({q["days"] for q in D["runs"]}), max(q["days"] for q in D["runs"])
    top = 0.
    for q in D["runs"]:
        for t, g, u, v in zip(D["truth"], q["paired"], q["r_true"], q["r_found"]):
            if g is not None:
                same = tuple(g) == tuple(t)
                a.scatter([u], [v], s=18+(16 if q["days"] == last else 0), facecolor=(BLUE if same else ORANGE) if q["days"] == last else "white", edgecolor=BLUE if same else ORANGE, lw=1.1, zorder=3)
                top = max(top, u, v)
    a.plot([0, 1.08*top], [0, 1.08*top], color=PALE, lw=1, zorder=1)
    a.set(xlim=(0, 1.08*top), ylim=(0, 1.08*top), xlabel="true resistance, mΩ", ylabel="fitted resistance, mΩ", title="Line resistances")
    a.text(0, -.2, f"filled: {last} days; hollow: shorter\nblue: exact line; orange: customers wrong", transform=a.transAxes, va="top", fontsize=7.5, color=SOFT)
    # what each true line explains (rise of RSS/2 without it) against its price
    mean = lambda get, d: (lambda v: sum(v)/len(v))([get(q) for q in D["runs"] if q["days"] == d])
    price = [mean(lambda q: q["beta"], d) for d in days]
    ends = []
    for i in range(len(D["truth"])):
        line = [mean(lambda q: q["clean"][i]+q["beta"], d) for d in days]
        color = BLUE if line[-1] > price[-1] else ORANGE
        b.plot(days, line, color=color, lw=1.8, zorder=3)
        for q in D["runs"]:
            b.scatter([q["days"]], [q["seen"][i]+q["beta"]], s=16, facecolor="white", edgecolor=color, lw=1, zorder=4)
        ends.append((math.log10(line[-1]), f"{LETTERS[i]} ({len(D['truth'][i])})"))
    b.plot(days, price, color=INK, lw=1.2, ls=(0, (4, 3)), zorder=2)
    b.annotate("price", (days[0], price[0]), xytext=(-4, 0), textcoords="offset points", ha="right", va="center", fontsize=8)
    b.set_yscale("log")
    b.set(xticks=days, xlabel="days", ylabel="what the line explains (RSS/2)", title="Does each true line pay its price?")
    b.margins(x=.2, y=.08)
    lo, hi = (math.log10(v) for v in b.get_ylim())
    at = None
    for v, s in sorted(ends):                              # the labels keep a distance from one another
        at = v if at is None else max(v, at+.055*(hi-lo))
        b.annotate(s, (days[-1], 10**at), xytext=(7, 0), textcoords="offset points", va="center", fontsize=8)
    b.text(0, -.2, "lines: error-free readings; dots: the runs. Orange: does not pay at the longest record.", transform=b.transAxes, va="top", fontsize=7.5, color=SOFT)
    q = max((q for q in D["runs"]), key=lambda q: (q["days"], -q["draw"]))
    S = [s for i, s in enumerate(q["stages"][:-1]) if i == 0 or s[1] is None or q["stages"][i-1][1] is None or abs(s[1]-q["stages"][i-1][1]) > .005 or s[2:] != q["stages"][i-1][2:]]
    S.append(q["stages"][-1])                              # only the steps that change something
    y = range(len(S))
    c.barh(y, [s[2] for s in S], color=BLUE, height=.62)
    c.barh(y, [s[3]-s[2] for s in S], left=[s[2] for s in S], color=ORANGE, height=.62, edgecolor="white", lw=1.2)
    for i, s in enumerate(S):
        c.text(s[3]+.12, i, f"and {s[4]} other lines" if s[1] is None else f"H {abs(s[1]-S[-1][1]):.1f} above the end" if s is not S[-1] else "end", va="center", fontsize=7.5, color=SOFT)
    c.set(yticks=list(y), yticklabels=[s[0] for s in S], xlim=(0, 1.55*len(D["truth"])+.6), xlabel=f"true lines there (of {len(D['truth'])})", title=f"The search, {q['days']} days, draw {q['draw']+1}")
    c.set_xticks(range(len(D["truth"])+1))
    c.invert_yaxis()
    c.tick_params(axis="y", labelsize=7.5, length=0)
    fig.suptitle(D["feeder"], x=.09, ha="left", fontsize=11, y=1.03)
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)


def draw(path, folder):
    plt, D = style(), json.load(open(path))
    for kind, how in (("networks", draw_networks), ("trees", draw_trees), ("scores", draw_scores)):
        how(D, plt, Path(folder)/f"rf5_{D['feeder']}_{kind}.png")


if __name__ == "__main__":
    a = sys.argv[1:]
    dict(data=data, draw=draw, text=text)[a[0]](*a[1:])
