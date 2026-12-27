"""The eight figures of the screened real feeders (the user's plan, section 8). No search and no fit; every number comes from the readings of sf_read.py, sf_lines.py and sf_audit.py.

  networks OUT.json                                        cables, customers (kept and left out) and the reduced networks of F101, F397, F34, from the dataset (needs the case code)
  draw READ.json NETWORKS.json AUDIT.json LINES.json CAUSES.json[,CAUSES.json ...] FOLDER     sf1 to sf8; a figure without data is left out and said so

What is shown, fixed before the closed-loop results: feeder means are means over its draws or scenarios; single trees, days and lines are always draw or scenario 0, the registered choice.
Sources in every figure: the EDP network and consumption data (original), the screened network (our representation), meter readings (simulated), microgrids (assumed, M-Adaptive)."""

import collections
import json
import sys
from pathlib import Path

import rf5_case as Q

ORDER, PROBE, SHOWN = ("F83", "F101", "F100", "F397", "F34", "F95", "F36"), ("F101", "F34", "F397", "F95"), ("F101", "F397", "F34")
BLUE, ORANGE, AQUA, YELLOW, INK, SOFT, PALE = "#257de0", "#f47230", "#00b894", "#f2a600", "#191919", "#666666", "#d9d9d9"
CAUSES = (("random noise", "random noise", BLUE), ("structural price", "price of a line", ORANGE), ("limited excitation", "too little load variation", AQUA), ("search", "search", YELLOW))
mean = lambda v: sum(v)/len(v) if len(v) else float("nan")
acc = lambda q: 100*q["kept"]/q["n"]


# ------------------------------------------------------------------ networks
def networks(out):
    import rf0_network as N
    import sf_tool
    sf_tool.install()
    from ptid.cases import edp_feeder as E
    from ptid.runs import feeder_case as FC, screened_case as SC
    SC.register()
    res = {}
    for x in SHOWN:
        head = SC.BASES[x]
        left = {c[0] for c in E.customers(head+"s")}
        tree = N.raw(E.FEEDERS[head]["head"], E.FEEDERS[head]["pcc"])[2]["tree"]
        at = E.loads_at("edp")
        cables = [[b, p, m, sum(c[0] in left for c in at.get(b, [])), sum(c[0] not in left for c in at.get(b, []))] for b, p, m, w in tree]
        assert all(k+o == w for (*_, k, o), (*_, w) in zip(cables, tree)) and sum(c[3] for c in cables) == len(left), x
        f, feeder = SC.make(x+"S", 81, 0), head+"s"
        sp, lines = E.spec(feeder), {}
        for (inside, a, b, _), t in zip(sp["roots"], f.root_lines()):
            lines[tuple(sorted(t))] = 1e3*E.path(feeder, a, b)[0]
        for j, ((b, a), m) in enumerate(zip(sp["kids"], f.kid_meters())):
            if f.kept(j) and len(m) > 1:
                lines[tuple(sorted(m))] = 1e3*E.path(feeder, a, b)[0]
        truth = sorted((tuple(t) for t in f.truth()[0]), key=lambda c: (-len(c), c))
        assert set(lines) == set(truth), x
        res[x] = dict(feeder=x, n=f.n, truth=truth, r=[lines[t] for t in truth], cables=cables)
        print(x, f.n, "customers,", len(truth), "lines,", len(tree), "buses")
    Path(out).write_text(json.dumps(res))


# ------------------------------------------------------------------ drawing
class Say(Exception):
    """No data for a figure."""


def pick(R, kind, point, method, feeder=None, case=None):
    return [q for q in R if (q["kind"], q["point"], q["method"]) == (kind, point, method) and feeder in (None, q["feeder"]) and case in (None, q["case"])]


def by(R, kind, point, method, feeders):
    """{feeder: mean accuracy}, only if every feeder has a run."""
    V = {x: [acc(q) for q in pick(R, kind, point, method, x)] for x in feeders}
    return {x: mean(v) for x, v in V.items()} if all(V.values()) else None


def note(fig, text, y=-.04):
    fig.text(.5, y, text, ha="center", va="top", fontsize=8, color=SOFT, linespacing=1.4)


def dumbbell(ax, rows, A, B, ca, cb, title):
    """One row a feeder and their mean: A hollow, B filled, a grey bar between them."""
    names = list(rows)+["mean"]
    for i, x in enumerate(names):
        a, b = (mean(A.values()), mean(B.values())) if x == "mean" else (A[x], B[x])
        ax.plot([a, b], [i, i], color=PALE, lw=3, zorder=1, solid_capstyle="round")
        ax.scatter([a], [i], s=46, facecolor="white", edgecolor=ca, lw=1.8, zorder=3)
        ax.scatter([b], [i], s=46, facecolor=cb, edgecolor="white", lw=1, zorder=4)
        lo, hi = sorted((a, b))
        ax.annotate(f"{lo:.0f}", (lo, i), xytext=(-7, 0), textcoords="offset points", ha="right", va="center", fontsize=8, fontweight="bold" if x == "mean" else None)
        ax.annotate(f"{hi:.0f}", (hi, i), xytext=(7, 0), textcoords="offset points", ha="left", va="center", fontsize=8, fontweight="bold" if x == "mean" else None)
    ax.axhline(len(names)-1.5, color=PALE, lw=.8)
    ax.set(yticks=range(len(names)), yticklabels=names, xlim=(0, 108), xticks=range(0, 101, 20), xlabel="MAST accuracy, %", title=title)
    ax.invert_yaxis()
    ax.tick_params(axis="y", length=0, labelcolor=INK)
    ax.spines["left"].set_visible(False)
    ax.grid(axis="x", color=PALE, lw=.5)
    ax.set_axisbelow(True)


def two(plt, pairs, names, colors, out, foot, rows=ORDER):
    pairs = [(t, A, B) for t, A, B in pairs if A and B]
    if not pairs:
        raise Say
    fig, axs = plt.subplots(1, len(pairs), figsize=(5.2*len(pairs), 3.5), squeeze=False, gridspec_kw=dict(wspace=.18))
    for ax, (t, A, B) in zip(axs[0], pairs):
        dumbbell(ax, rows, A, B, *colors, t)
    h = [plt.Line2D([], [], marker="o", ls="", ms=7, mfc="white", mec=colors[0], mew=1.8, label=names[0]), plt.Line2D([], [], marker="o", ls="", ms=7, mfc=colors[1], mec="white", label=names[1])]
    fig.legend(handles=h, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(.5, .96), fontsize=8.5)
    note(fig, foot)
    fig.savefig(out, bbox_inches="tight")


def sf1(plt, Z, out):
    A = Z["audit"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.2), gridspec_kw=dict(wspace=.2, width_ratios=(1.6, 1)))
    for i, x in enumerate(ORDER):
        u, k = A[x]["use"], A[x]["use"]["kept"]
        gone = u["customers"]-k
        a.barh(i, k, color=BLUE, height=.6)
        a.barh(i, gone, left=k, color=ORANGE, height=.6, edgecolor="white", lw=1.5)
        a.text(k/2, i, f"{k}", ha="center", va="center", color="white", fontsize=8.5, fontweight="bold")
        a.text(k+gone+1, i, f"{gone} left out ({100*(1-u['kept_energy']/u['energy']):.1f}% of the energy)", va="center", fontsize=8, color=INK)
        o, n = A[x]["old"]["shared"], A[x]["new"]["shared"]
        b.plot([o, n], [i, i], color=PALE, lw=3, zorder=1)
        b.scatter([o], [i], s=70, facecolor="white", edgecolor=ORANGE, lw=1.8, zorder=2)
        b.scatter([n], [i], s=30, color=BLUE, zorder=3)
        b.annotate(f"{n}" if n == o else f"{o} to {n}", (max(o, n), i), xytext=(9, 0), textcoords="offset points", va="center", fontsize=8)
    a.set(yticks=range(7), yticklabels=ORDER, xlim=(0, 112), xlabel="customers", title="Customers kept and left out")
    b.set(yticks=range(7), yticklabels=ORDER, xlim=(0, 8.6), xticks=range(0, 9, 2), xlabel="lines to be found", title="Lines before (hollow) and after (filled)")
    for z in (a, b):
        z.invert_yaxis()
        z.spines["left"].set_visible(False)
        z.tick_params(axis="y", length=0, labelcolor=INK)
    note(fig, "Left out: mean recorded load under 0.05 kW in the first five days. Original EDP networks and consumption; lines of at least 0.5 mΩ that feed two or more customers.")
    fig.savefig(out, bbox_inches="tight")


def sf2(plt, Z, out):
    R = Z["read"]
    two(plt, [(f"{d} passive days", by(R, "S", f"{d}+0", "SB", ORDER), by(R, "S", f"{d}+0", "PROP", ORDER)) for d in (8, 20)], ("SB, the best other method on average", "PROP"), (ORANGE, BLUE), out,
        "Screened networks, recorded consumption (x 1), simulated meters. Each feeder: mean of two draws. No resources.")


def sf3(plt, Z, out):
    R = Z["read"]
    two(plt, [(f"{d} passive days", by(R, "S", f"{d}+0", "PROP", ORDER), by(R, "S3", f"{d}+0", "PROP", ORDER)) for d in (8, 20)], ("recorded load (x 1)", "three times the load (x 3)"), (ORANGE, BLUE), out,
        "PROP on the same screened networks, customers and meter errors; only the load differs. x 3 is a reference, not recorded data. Each feeder: mean of two draws.")


def sf4(plt, Z, out, x):
    D, R = Z["net"][x], Z["read"]
    P, T = D["cables"], [tuple(t) for t in D["truth"]]
    show = [("Without resources, draw 0", [("8 days, load x 1", pick(R, "S", "8+0", "PROP", x, 0)), ("20 days, load x 1", pick(R, "S", "20+0", "PROP", x, 0)), ("8 days, load x 3", pick(R, "S3", "8+0", "PROP", x, 0)), ("20 days, load x 3", pick(R, "S3", "20+0", "PROP", x, 0))]),
            ("With microgrids, load x 1, scenario 0", [("5 passive days", pick(R, "SM", "5+0", "PROP", x, 0)), ("5 days and a day without orders", pick(R, "SM", "5+1", "NOORD", x, 0)), ("5 days and one probing day", pick(R, "SM", "5+1", "PROP", x, 0)), ("20 passive days", pick(R, "SM", "20+0", "PROP", x, 0))])]
    where = {i: k for k, i in enumerate(Q.order(T, D["n"]))}
    rows_of = lambda L: rows(L, where)
    trees = [[tuple(t) for t in q["tree"]] for _, c in show for _, v in c for q in v]
    deep = 1+max(v for L in [T]+trees for v in rows_of(L).values())
    fig = plt.figure(figsize=(11.5, 3.9+.62*5+.17*deep*5))
    top, low = fig.add_gridspec(2, 1, height_ratios=(3.6, .62*5+.17*deep*5), hspace=.32)
    a, c = (fig.add_subplot(g) for g in top.subgridspec(1, 2, wspace=.08, width_ratios=(1, 1.25)))
    cables(a, P)
    a.set(yticks=[], xlabel="cable length from the feeder's head, m", title=f"{x}: cables as installed ({len(P)} buses)")
    reduced(c, D, T)
    axs = low.subgridspec(5, 2, hspace=.62, wspace=.06).subplots(sharex=True, sharey=True)
    for col, (head, cases) in enumerate(show):
        for i, t in enumerate(T):
            bar(plt, axs[0][col], where, rows_of(T)[t], t, SOFT, Q.LETTERS[i])
        axs[0][col].set_title(f"{head}: true lines", loc="left", fontsize=8.5)
        for k, (name, q) in enumerate(cases):
            ax = axs[k+1][col]
            if not q:
                ax.set_title(f"{name}: not run", loc="left", fontsize=8.5, color=SOFT)
                continue
            L = [tuple(t) for t in q[0]["tree"]]
            (p, false), at = Q.pair(T, L), rows_of(L)
            for i, (t, g) in enumerate(zip(T, p)):
                if g is not None:
                    bar(plt, ax, where, at[tuple(g)], g, BLUE if tuple(g) == t else ORANGE, Q.LETTERS[i])
            for g in false:
                bar(plt, ax, where, at[tuple(g)], g, AQUA)
            lost = [Q.LETTERS[i] for i, g in enumerate(p) if g is None]
            ax.set_title(f"{name}: {q[0]['kept']} of {D['n']} customers ({acc(q[0]):.0f}%)"+(f"; missing {', '.join(lost)}" if lost else "")+(f"; {len(false)} other" if false else ""), loc="left", fontsize=8.5)
    for ax in axs.ravel():
        ax.set(xlim=(0, D["n"]), ylim=(deep, 0), yticks=[], facecolor="#f7f7f7")
        for s in ("left", "bottom"):
            ax.spines[s].set_visible(False)
        ax.tick_params(length=0)
    for ax in axs[-1]:
        ax.set_xlabel("customers, in the order of the true tree")
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(color=SOFT, label="true line"), Patch(color=BLUE, label="found exactly"), Patch(color=ORANGE, label="found, some customers wrong"), Patch(color=AQUA, label="other line")], loc="upper center", ncol=4, frameon=False,
               bbox_to_anchor=(.5, .075), fontsize=8.5)
    note(fig, "Above: original EDP cables (left; at each dot: customers kept + left out) and the screened network (right). Below: trees found from simulated readings; microgrids are assumed.\n"
         f"{x} is one of three feeders chosen for illustration; the draw and the scenario are always number 0.", y=.045)
    fig.savefig(out, bbox_inches="tight")


def rows(L, where):
    """The row of every line: under the lines that contain it, and never beside a line whose customers lie between its own."""
    at, span = {}, {}
    for t in sorted(L, key=lambda t: (-len(t), min(where[i] for i in t))):
        a, b = min(where[i] for i in t), max(where[i] for i in t)
        r = 1+max((at[s] for s in at if set(t) < set(s)), default=-1)
        while any(at[s] == r and span[s][0] <= b and a <= span[s][1] for s in at):
            r += 1
        at[t], span[t] = r, (a, b)
    return at


def cables(a, P):
    kids, x, y, count, row = {}, {}, {}, {}, [0]
    for b, p, m, k, o in P:
        kids.setdefault(p, []).append(b)
        x[b] = x.get(p, 0.)+m
    for b, p, m, k, o in reversed(P):
        count[b] = k+o+sum(count[j] for j in kids.get(b, []))

    def place(b):
        K = sorted(kids.get(b, []), key=lambda k: (count[k] == 0, count[k]))
        for k in K:
            place(k)
        y[b] = (y[K[0]]+y[K[-1]])/2 if K else row[0]
        row[0] += not K
    sys.setrecursionlimit(10000)
    head = P[0][0]
    place(head)
    for b, p, m, k, o in P[1:]:
        a.plot([x[p], x[p], x[b]], [y[p], y[b], y[b]], color=SOFT if count[b] else PALE, lw=1.4 if count[b] else .8, solid_capstyle="round", zorder=1)
    wide, said = max(x.values()), []
    for b, p, m, k, o in P:
        if k+o:
            a.scatter([x[b]], [y[b]], s=26+3*(k+o), color=BLUE if k else "#a9a9a9", edgecolor="white", lw=1, zorder=3)
            text, near = f"{k}"+(f" + {o}" if o else ""), any(y[b] == v and abs(x[b]-u) < .12*wide for u, v in said)
            if b not in kids:                               # an end: the numbers go to the right of the dot
                a.annotate(text, (x[b], y[b]), xytext=(9, 0), textcoords="offset points", va="center", ha="left", fontsize=8)
            else:                                           # below the dot, or above it when a neighbour's number is below
                a.annotate(text, (x[b], y[b]), xytext=(0, 8 if near else -9), textcoords="offset points", va="bottom" if near else "top", ha="center", fontsize=8)
            said += [] if near else [(x[b], y[b])]
    a.scatter([x[head]], [y[head]], marker="s", s=40, color=INK, zorder=3)
    a.margins(x=.08, y=.13)
    a.spines["left"].set_visible(False)


def reduced(c, D, T):
    r, X, Y, leaf = D["r"], {}, {}, [0]
    up = [min((j for j, s in enumerate(T) if set(t) < set(s)), key=lambda j: len(T[j]), default=None) for t in T]

    def put(i):
        X[i] = (X[up[i]] if up[i] is not None else 0.)+r[i]
        K = sorted((j for j in range(len(T)) if up[j] == i), key=lambda j: len(T[j]))
        for j in K:
            put(j)
        Y[i] = mean([Y[j] for j in K]) if K else leaf[0]
        leaf[0] += not K
    roots = sorted((i for i in range(len(T)) if up[i] is None), key=lambda i: len(T[i]))
    for i in roots:
        put(i)
    root = mean([Y[i] for i in roots])
    own = lambda i: len(set(T[i])-set().union(*(T[j] for j in range(len(T)) if up[j] == i)))
    for i in range(len(T)):
        x0, y0 = (X[up[i]], Y[up[i]]) if up[i] is not None else (0., root)
        c.plot([x0, x0, X[i]], [y0, Y[i], Y[i]], color=SOFT, lw=1.6, zorder=1)
        short = r[i] < .13*max(X.values()) and up.count(i) > 1            # its name would cross the branches at its end
        c.annotate(f"{Q.LETTERS[i]}  {r[i]:.1f} mΩ", (X[i] if short else x0, Y[i]), xytext=(-4 if short else 5, 7 if own(i) or short else 4), textcoords="offset points", ha="right" if short else "left", fontsize=7.5)
        c.scatter([X[i]], [Y[i]], s=26+3*own(i) if own(i) else 16, color=BLUE if own(i) else INK, edgecolor="white" if own(i) else INK, lw=1, zorder=3)
        if own(i):
            c.annotate(f"{own(i)}", (X[i], Y[i]), xytext=(0, -9), textcoords="offset points", va="top", ha="center", fontsize=8)
    rest = D["n"]-len(set().union(*map(set, T)))
    c.scatter([0], [root], marker="s", s=40, color=INK, zorder=3)
    if rest:
        c.annotate(f"{rest}", (0, root), xytext=(-8, 0), textcoords="offset points", va="center", ha="right", fontsize=8)
    c.set(yticks=[], xlabel="resistance after the trunk, mΩ", title=f"The screened network to be found ({D['n']} customers, {len(T)} lines)")
    c.margins(y=.18, x=.12)
    c.spines["left"].set_visible(False)


def bar(plt, ax, where, y, t, color, label=None):
    k = sorted(where[i] for i in t)
    a, wide = k[0], (0, 0)
    for u, v in zip(k, k[1:]+[None]):
        if v != u+1:
            ax.add_patch(plt.Rectangle((a, y+.1), u-a+1, .8, facecolor=color, edgecolor="white", lw=.6))
            wide, a = max(wide, (u-a+1, a)), v
    ax.plot([k[0], k[-1]+1], [y+.5]*2, color=color, lw=.8, zorder=0, solid_capstyle="butt")
    if label:
        ax.text(wide[1]+wide[0]/2, y+.5, label, ha="center", va="center", fontsize=7, color="white", fontweight="bold")


ARMS = (("SB\n6 + 0", "6+0", "SB", ORANGE), ("5 + 0", "5+0", "PROP", SOFT), ("6 + 0", "6+0", "PROP", SOFT), ("5 + 1\nno\norders", "5+1", "NOORD", SOFT), ("5 + 1\nPROP", "5+1", "PROP", BLUE), ("8 + 0", "8+0", "PROP", SOFT), ("20 + 0", "20+0", "PROP", SOFT))


def sf5(plt, Z, out):
    R = Z["read"]
    if not pick(R, "SM", "5+1", "PROP"):
        raise Say
    fig, axs = plt.subplots(1, 5, figsize=(13.5, 3.3), sharey=True, gridspec_kw=dict(wspace=.07))
    for ax, x in zip(axs, PROBE+("mean",)):
        for i, (_, point, method, color) in enumerate(ARMS):
            if x == "mean":
                M = by(R, "SM", point, method, PROBE)
                v = mean(M.values()) if M else None
            else:
                V = [acc(q) for q in pick(R, "SM", point, method, x)]
                v = mean(V) if V else None
                ax.scatter([i+(j-(len(V)-1)/2)*.14 for j in range(len(V))], V, s=13, facecolor="white", edgecolor=color, lw=.9, zorder=3)
            if v is not None:
                ax.plot([i-.32, i+.32], [v, v], color=color, lw=2.6, zorder=4, solid_capstyle="round")
                ax.annotate(f"{v:.0f}", (i, max([v]+(V if x != "mean" else []))), xytext=(0, 5), textcoords="offset points", ha="center", fontsize=8, fontweight="bold" if color == BLUE else None)
        ax.set(xticks=range(len(ARMS)), title=x if x != "mean" else "mean of the four", ylim=(0, 100), xlim=(-.6, len(ARMS)-.4))
        ax.set_xticklabels([a[0] for a in ARMS], fontsize=6.8)
        ax.grid(axis="y", color=PALE, lw=.5)
        ax.set_axisbelow(True)
        ax.tick_params(axis="x", length=0)
    axs[0].set_ylabel("MAST accuracy, %")
    note(fig, "Lines: means; dots: the four scenarios. a + b: a passive days and b days with probing (or the same day without orders). PROP unless named. Load x 1, simulated meters, assumed microgrids (M-Adaptive).", y=-.06)
    fig.savefig(out, bbox_inches="tight")


def sf6(plt, Z, out):
    D = {x: q[0]["economics"] for x in PROBE if (q := pick(Z["read"], "SM", "5+1", "PROP", x, 0))}
    if not D:
        raise Say
    fig, axs = plt.subplots(3, len(D), figsize=(3.3*len(D)+.6, 6.2), sharex=True, sharey="row", squeeze=False, gridspec_kw=dict(hspace=.22, wspace=.1))
    h = range(24)
    for k, (x, e) in enumerate(D.items()):
        a, b, c = axs[:, k]
        up, down = zip(*(v or (float("nan"),)*2 for v in e["offered_kw"]))
        a.plot(h, up, color=BLUE, lw=1.8)
        a.plot(h, [-v for v in down], color=ORANGE, lw=1.8)
        b.bar(h, [v[0] for v in e["hourly_kw"]], color=BLUE, width=.75)
        b.bar(h, [-v[1] for v in e["hourly_kw"]], color=ORANGE, width=.75)
        c.plot(h, [float("nan") if v is None else v for v in e["soc"]], color=INK, lw=1.8)
        for z in (a, b):
            z.axhline(0, color=SOFT, lw=.7)
        a.set_title(f"{x}: cap {e['cap']:.1f} kW, {e['orders']} orders, {e['settled']:.0f} CNY", fontsize=9)
        c.set(xlabel="hour of the probing day", xticks=range(0, 25, 6), xlim=(-.8, 23.8))
        for z in (a, b, c):
            z.grid(axis="y", color=PALE, lw=.5)
            z.set_axisbelow(True)
    axs[2, 0].set_ylim(bottom=0)               # after the last feeder: the row shares its axis
    for ax, s in zip(axs[:, 0], ("available, kW", "ordered, kW", "energy in all batteries, kWh")):
        ax.set_ylabel(s)
    fig.legend(handles=[plt.Line2D([], [], color=BLUE, lw=5, label="more import"), plt.Line2D([], [], color=ORANGE, lw=5, label="less import")], loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(.5, .92), fontsize=8.5)
    note(fig, "Scenario 0 of each feeder. The cap limits one hour's orders, both directions together. Microgrids are assumed (M-Adaptive); their batteries follow their own control and the orders.", y=.03)
    fig.savefig(out, bbox_inches="tight")


STEPS = (("5 days", "5 + 0"), ("6 days", "6 + 0"), ("NOORD 5 + 1", "5 + 1\nno orders"), ("PROP 5 + 1", "5 + 1\nPROP"), ("20 days", "20 + 0"))


def sf7(plt, Z, out):
    import sf_lines
    L = sf_lines.representative(Z["lines"]) if Z["lines"] else []
    X = [x for x in PROBE if any(q["feeder"] == x for q in L)]
    if not X:
        raise Say
    fig, axs = plt.subplots(1, len(X), figsize=(3.2*len(X)+.5, 3.2), squeeze=False, gridspec_kw=dict(wspace=.3))
    for ax, x in zip(axs[0], X):
        curve = lambda q: [(i, q["residual"][n]+q["price"][n]) for i, (n, _) in enumerate(STEPS) if n in q["residual"]]
        Y = [q for q in L if q["feeder"] == x]
        if len(Y) == 2 and curve(Y[0]) == curve(Y[1]):                     # two lines of one error have one curve
            Y = [dict(Y[0], customers=f"{Y[0]['customers']} and of {Y[1]['customers']} (one error)")]
        for q, color in zip(Y, (BLUE, ORANGE)):
            at, y = zip(*curve(q))
            ax.plot(at, y, color=color, lw=1.6, marker="o", ms=6, mec="white", mew=1, zorder=3, label=f"line of {q['customers']}")
        ax.axhline(0, color=INK, lw=.9, ls=(0, (4, 3)), zorder=2)
        ax.set(xticks=range(len(STEPS)), xlim=(-.3, len(STEPS)-.7))
        ax.set_title(x, pad=22)
        ax.set_xticklabels([s for _, s in STEPS], fontsize=7.5)
        ax.margins(y=.15)
        ax.legend(frameon=False, fontsize=8, loc="lower center", bbox_to_anchor=(.5, .98), ncol=2, columnspacing=1.2, handlelength=1.4)
        ax.grid(axis="y", color=PALE, lw=.5)
        ax.set_axisbelow(True)
    axs[0][0].set_ylabel("score of the wrong tree less the true tree, ΔH")
    note(fig, "Above 0 the readings prefer the true tree. The wrong tree: the true one with the one error that PROP makes there after 5 days; both refitted on each record. Scenario 0; the missed lines with most and with fewest customers.\n"
         "The true tree is known in simulation only.", y=-.06)
    fig.savefig(out, bbox_inches="tight")


def sf8(plt, Z, out):
    F = collections.defaultdict(list)
    for r in {r["key"]: r for r in Z["causes"]}.values():
        x, _, d = r["key"].split("|")[:3]
        base = x.split("S")[0]
        w, c = [max(e["lost"], 1) for e in r["events"]], collections.Counter()
        for e, v in zip(r["events"], w):
            c[e["cause"]] += 100*(r["n"]-r["kept"])/r["n"]*v/sum(w)
        F[x[len(base):], int(d), base].append(c)
    group = [("All seven feeders", ORDER, (("S", 8, "x 1\n8 days"), ("S", 20, "x 1\n20 days"), ("S3", 8, "x 3\n8 days"), ("S3", 20, "x 3\n20 days"))),
             ("The four feeders with microgrids", PROBE, (("S", 8, "homes\n8 days"), ("S", 20, "homes\n20 days"), ("SM", 8, "microgrids\n8 days"), ("SM", 20, "microgrids\n20 days")))]
    group = [(t, X, [b for b in B if all((b[0], b[1], x) in F for x in X)]) for t, X, B in group]
    if not any(B for *_, B in group):
        raise Say
    known = {c for c, *_ in CAUSES}
    assert all(set(c) <= known for v in F.values() for c in v), "a cause without a colour"
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 3.9), sharey=True, gridspec_kw=dict(wspace=.08))
    for ax, (title, X, B) in zip(axs, group):
        for i, (kind, d, name) in enumerate(B):
            y = 0.
            for key, _, color in CAUSES:
                v = mean([mean([c[key] for c in F[kind, d, x]]) for x in X])
                ax.bar(i, v, bottom=y, color=color, width=.6, edgecolor="white", lw=1.6)
                if v > 3:
                    ax.text(i, y+v/2, f"{v:.0f}", ha="center", va="center", fontsize=8.5, color=INK if key == "search" else "white")
                y += v
            ax.text(i, y+1, f"{y:.0f}", ha="center", fontsize=9, fontweight="bold")
        ax.set(xticks=range(len(B)), title=title, ylim=(0, 85))
        ax.set_xticklabels([b[2] for b in B])
        ax.tick_params(axis="x", length=0)
    axs[0].set_ylabel("points of MAST accuracy lost (PROP)")
    axs[1].legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c, label=s) for _, s, c in CAUSES[::-1]], frameon=False, fontsize=8.5, loc="center left", bbox_to_anchor=(1., .5))
    note(fig, "Lost points of each run shared among its errors by the customers they move. Load x 1 on the right. The causes use the true tree and error-free readings, known in simulation only.")
    fig.savefig(out, bbox_inches="tight")


def draw(read, net, audit, lines, causes, folder):
    plt = Q.style()
    load = lambda p: json.load(open(p, encoding="utf-8")) if Path(p).exists() else None
    Z = dict(read=load(read)["records"], net=load(net), audit=load(audit), lines=load(lines), causes=[r for p in causes.split(",") for r in load(p) or ()])
    jobs = [("sf1_screening", sf1), ("sf2_passive", sf2), ("sf3_load", sf3)]+[(f"sf4_{x}", lambda p, z, o, x=x: sf4(p, z, o, x)) for x in SHOWN]+[("sf5_probing", sf5), ("sf6_hours", sf6), ("sf7_evidence", sf7), ("sf8_causes", sf8)]
    for name, how in jobs:
        try:
            how(plt, Z, Path(folder)/f"{name}.png")
            print(name)
        except Say:
            print(name, "NO DATA YET")
        plt.close("all")


if __name__ == "__main__":
    a = sys.argv[1:]
    dict(networks=networks, draw=draw)[a[0]](*a[1:])
