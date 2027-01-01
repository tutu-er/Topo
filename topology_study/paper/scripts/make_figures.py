"""The paper's figures (figures/*.pdf, vector) from the collected records, the cases and two stored probing-day logs.

    PYTHONPATH=<this folder> python -B make_figures.py DATA RUNS FIGURES [PNG folder for a visual check] [names...]

Diagrams (workflow, feeder, refinement) draw the method and one case's network; every other figure is computed from
paper_data.json. The probing-day figures use the selection rule stated in `chosen_days`.
"""
import json
import os
import statistics
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

from lib import SETS, interval, load, pair, pick, total

BLUE, ORANGE, INK, GRAY, LIGHT, GRID = "#257de0", "#f47230", "#191919", "#666666", "#b4b4b0", "#e4e4e0"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 8,
                     "axes.edgecolor": GRAY, "axes.linewidth": .6, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": GRAY, "ytick.color": GRAY, "xtick.labelcolor": INK, "ytick.labelcolor": INK,
                     "xtick.major.width": .6, "ytick.major.width": .6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                     "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "axes.titlesize": 8,
                     "axes.titlelocation": "left", "legend.frameon": False, "legend.fontsize": 7.5, "mathtext.fontset": "dejavusans",
                     "axes.titlepad": 6})
RULES = ("RAND-H", "EXC", "RAND-F")


def save(fig, name):
    fig.savefig(os.path.join(OUT, name+".pdf"), bbox_inches="tight", pad_inches=.02, metadata={"CreationDate": None})
    if PNG:
        fig.savefig(os.path.join(PNG, name+".png"), dpi=170, bbox_inches="tight", pad_inches=.02)
    plt.close(fig)
    print("saved", name)


def grid(ax, axis="y"):
    ax.grid(axis=axis, color=GRID, lw=.5)
    ax.set_axisbelow(True)


# ------------------------------------------------------------------------------------------------------- diagrams
def box(ax, x, y, w, h, text, fc="#ffffff", ec=GRAY, bold=None, size=7, lw=.8):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=.06", fc=fc, ec=ec, lw=lw))
    if bold:
        ax.text(x+w/2, y+h-.13, bold, ha="center", va="top", fontsize=size+.3, fontweight="bold")
        ax.text(x+w/2, y+(h-.27)/2, text, ha="center", va="center", fontsize=size, linespacing=1.25)
    else:
        ax.text(x+w/2, y+h/2, text, ha="center", va="center", fontsize=size, linespacing=1.25)


def arrow(ax, a, b, style="-|>", color=INK, rad=0., lw=.9, ls="-"):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle=style, mutation_scale=7, color=color, lw=lw, ls=ls,
                                 connectionstyle=f"arc3,rad={rad}", shrinkA=0, shrinkB=0))


def path(ax, pts, color=INK, lw=.9):
    for a, b in zip(pts[:-2], pts[1:-1]):
        ax.plot([a[0], b[0]], [a[1], b[1]], color=color, lw=lw, solid_capstyle="round")
    arrow(ax, pts[-2], pts[-1], color=color, lw=lw)


def workflow():
    fig, ax = plt.subplots(figsize=(7.1, 3.75))
    ax.set_xlim(0, 7.1), ax.set_ylim(0, 3.75), ax.axis("off")
    P, A = "#eaf2fc", "#fdeee6"
    ax.add_patch(Rectangle((0, 1.98), 7.1, 1.77, fc=P, ec="none"))
    ax.add_patch(Rectangle((0, 0), 7.1, 1.77, fc=A, ec="none"))
    ax.text(.08, 3.66, "Algorithm 1: passive topology identification", va="top", fontweight="bold", fontsize=8)
    ax.text(.76, 1.68, "Algorithm 2: one day of cost-aware active probing", va="top", fontweight="bold", fontsize=8)
    y, h = 2.42, .82
    box(ax, .08, y, .92, h, "$P,Q,V$ at the\nmeters, $V_0$\nat the PCC", bold="Readings")
    box(ax, 1.18, y, .98, h, "nine builders;\nlines with\n$\\geq 3$ votes", bold="Candidates")
    box(ax, 2.34, y, .84, h, "first tree\nfrom the\nvoted pool", bold="Tree MIQP")
    ax.add_patch(FancyBboxPatch((3.34, y-.14), 2.62, h+.28, boxstyle="round,pad=0,rounding_size=.06", fc="none", ec=BLUE, lw=1.))
    ax.text(4.65, y+h+.19, "pass: repeat until the tree does not change", ha="center", va="bottom", fontsize=7, color=INK)
    w = .57
    for k, (t, b) in enumerate((("new lines\n(node\nMIQP)", "Generate"), ("tree MIQP\nwith width\nprice", "Re-select"), ("one line\nfor its best\nrival", "Swap"),
                                ("single\nmeters\nmove", "Polish"))):
        box(ax, 3.42+k*(w+.073), y, w, h, t, bold=b, size=6.3)
        if k:
            arrow(ax, (3.42+k*(w+.073)-.073, y+h/2), (3.42+k*(w+.073), y+h/2))
    path(ax, [(5.64, y), (5.64, y-.08), (3.70, y-.08), (3.70, y)], color=BLUE)
    box(ax, 6.12, y, .9, h, "and its local\ncertificates", bold="Tree $T$")
    for a, b in ((1., 1.18), (2.16, 2.34), (3.18, 3.34), (5.96, 6.12)):
        arrow(ax, (a, y+h/2), (b, y+h/2))
    y, h = .38, .86
    xs = [(.08, 1.12, "Questions", "leader $\\ell$ and the\ntrees one edit\naway"), (1.38, 1.12, "Refit", "gaps $H(R)-H(\\ell)$,\nfeedback $\\kappa_R$,\nleader update"),
          (2.68, 1.18, "Predict", "separation $q_R(u)$\nof each offered\norder"), (4.04, 1.02, "Order MIQP", "evidence value\nminus price,\nwithin limits"),
          (5.24, .78, "Hour $h$", "delivery\nand new\nreadings")]
    for x, w, b, t in xs:
        box(ax, x, y, w, h, t, bold=b, size=6.6)
    for (x, w, *_), (x2, *_) in zip(xs[:-1], xs[1:]):
        arrow(ax, (x+w, y+h/2), (x2, y+h/2))
    path(ax, [(5.63, y), (5.63, y-.17), (1.94, y-.17), (1.94, y)], color=ORANGE)
    ax.text(3.8, y-.19, "every hour, 24 hours", ha="center", va="top", fontsize=7)
    box(ax, 6.2, y, .82, h, "passes from\ntwo starts;\nlower $H$", bold="Day end", size=6.6)
    arrow(ax, (6.02, y+h/2), (6.2, y+h/2))
    path(ax, [(6.57, 2.42), (6.57, 1.875), (.64, 1.875), (.64, y+h)])
    ax.text(3.6, 1.895, "tree after the passive days", ha="center", va="bottom", fontsize=7)
    save(fig, "fig1_workflow")


def feeder():
    c = CASES["main_edp_dev_M2p_0_n74_s81"]
    mg = set(c["microgrids"])
    inside = {j: k for k, q in enumerate(c["cabinets"]) for j in q["children"]}
    order = [j for k in range(len(c["cabinets"])) for j in c["cabinets"][k]["children"]]
    order += [j for j in range(len(c["kids"])) if j not in inside]
    single = lambda j: c["kids"][j] == [1]            # a home on its own cable: drawn in the middle of its cabinet
    parts = [[j for j in order if inside.get(j) == k] for k in list(range(len(c["cabinets"])))+[None]]
    order = []
    for q in parts:
        lat, one = [j for j in q if not single(j)], [j for j in q if single(j)]
        order += lat[:(len(lat)+1)//2]+one+lat[(len(lat)+1)//2:]
    fig, ax = plt.subplots(figsize=(7.1, 2.75))
    x, pos, kid_x, seg = 0., {}, {}, []
    for a, j in enumerate(order):
        if a and inside.get(j) != inside.get(order[a-1]):
            x += 2.2
        m = c["meters"][j]
        for i in m:
            pos[i] = x
            x += 1.
        kid_x[j] = np.mean([pos[i] for i in m])
        x += .45
    Y = dict(pcc=5.3, board=4.45, cab=3.45, lat=2.3, sub=1.35, meter=.35)
    mid = np.mean(list(pos.values()))
    line = lambda a, b, **k: ax.plot([a[0], b[0]], [a[1], b[1]], **dict(dict(color=GRAY, lw=.7, zorder=1), **k))
    node = []
    line((mid, Y["pcc"]), (mid, Y["board"]), lw=1.4, color=INK)
    cx = []
    for k, q in enumerate(c["cabinets"]):
        xx = np.mean([kid_x[j] for j in q["children"]])
        cx.append(xx)
        line((mid, Y["board"]), (xx, Y["cab"]), color=ORANGE, lw=2.2, zorder=2)
        n = sum(len(c["meters"][j]) for j in q["children"])
        ax.text(xx-2.6, Y["cab"]+(.12 if k == 0 else -.02), f"cabinet {k+1}: {len(q['children'])} branches,\n{n} meters", ha="right", va="center", fontsize=7,
                linespacing=1.15)
    for j in order:
        m, kind = c["meters"][j], c["kids"][j]
        top = (cx[inside[j]], Y["cab"]) if j in inside else (mid, Y["board"])
        if kind == [1]:
            line(top, (pos[m[0]], Y["meter"]))
            continue
        lat = (kid_x[j], Y["lat"])
        line(top, lat), node.append(lat)
        a = kind[0] if len(kind) == 2 else 0
        if a:
            sub = (np.mean([pos[i] for i in m[:a]]), Y["sub"])
            line(lat, sub), node.append(sub)
        for t, i in enumerate(m):
            line(sub if t < a else lat, (pos[i], Y["meter"]))
    ax.scatter(*zip(*node), s=9, marker="s", color=INK, zorder=3, label="junction without a meter")
    ax.scatter(cx, [Y["cab"]]*len(cx), s=46, marker="s", color=ORANGE, zorder=4, label="street cabinet (not metered)")
    ax.scatter([mid], [Y["board"]], s=46, marker="s", color=INK, zorder=4)
    ax.scatter([mid], [Y["pcc"]], s=36, marker="^", color=INK, zorder=4)
    ax.text(mid+1.2, Y["pcc"], "PCC, metered", va="center", fontsize=7)
    ax.text(mid+1.6, Y["board"]+.18, "LV board", va="center", fontsize=7)
    a = [i for i in pos if i in mg]
    b = [i for i in pos if i not in mg]
    ax.scatter([pos[i] for i in b], [Y["meter"]]*len(b), s=13, facecolor="white", edgecolor=INK, lw=.7, zorder=3, label="metered home")
    ax.scatter([pos[i] for i in a], [Y["meter"]]*len(a), s=14, color=BLUE, zorder=3, label="metered microgrid, can take orders")
    ax.set_ylim(-.35, 5.65), ax.set_xlim(-1.5, x+.6), ax.axis("off")
    h, l = ax.get_legend_handles_labels()
    ax.legend(h, l, loc="upper center", bbox_to_anchor=(.5, .02), ncol=4, handletextpad=.2, columnspacing=1.4)
    save(fig, "fig2_feeder")


def refinement():
    fig, axs = plt.subplots(1, 4, figsize=(7.1, 1.95))
    fig.subplots_adjust(wspace=.08)
    sizes = [2, 3, 2, 2, 3, 2]
    names = ["$A_1$", "$A_2$", "$A_3$", "$A_4$", "$A_5$", "$A_6$"]

    def tree(ax, groups, title, note, moved=None, dashed=(), new=()):
        ax.set_xlim(-.8, 17.3), ax.set_ylim(-2.7, 5.2), ax.axis("off")
        x, xs, leaf = 0., [], []
        for k, s in enumerate(sizes):
            L = [x+i for i in range(s)]
            leaf.append(L), xs.append(np.mean(L))
            x += s+.45
        root = (np.mean(xs), 4.5)
        up = {}
        for g in groups:
            q = (np.mean([xs[k] for k in g]), 3.2)
            col, ls = (BLUE, "-") if g in new else (INK, "-")
            if g in dashed:
                col, ls = ORANGE, (0, (2, 1.4))
            ax.plot([root[0], q[0]], [root[1], q[1]], color=col, lw=1.8, ls=ls, zorder=2)
            ax.scatter(*q, s=12, marker="s", color=col, zorder=3)
            up.update({k: (q, col, ls) for k in g})
        for k in range(len(sizes)):
            p, col, ls = up.get(k, (root, GRAY, "-"))
            ax.plot([p[0], xs[k]], [p[1], 1.6], color=GRAY if ls == "-" else col, lw=.8, ls=ls, zorder=1)
            for i, u in enumerate(leaf[k]):
                here = moved is None or (k, i) != moved[0]
                ax.plot([xs[k], u], [1.6, .3], color=GRAY if here else LIGHT, lw=.8, ls="-" if here else (0, (2, 1.4)), zorder=1)
                ax.scatter(u, .3, s=11, facecolor="white" if here else BLUE, edgecolor=INK if here else BLUE, lw=.7, zorder=3)
            ax.scatter(xs[k], 1.6, s=8, marker="s", color=INK, zorder=3)
            ax.text(xs[k], -.35, names[k], ha="center", va="top", fontsize=6.5)
        if moved:
            (k, i), t = moved
            ax.plot([xs[t], leaf[k][i]], [1.6, .3], color=BLUE, lw=1.3, zorder=2)
        ax.scatter(*root, s=20, marker="s", color=INK, zorder=4)
        ax.set_title(title, fontsize=7.5, pad=2)
        ax.text(8.2, -1.35, note, ha="center", va="top", fontsize=6.5, linespacing=1.25)

    S1, S2 = (0, 1, 2), (3, 4)
    tree(axs[0], [], "(a) Current tree", "a node $v$ with six children:\n56 unions of two to five")
    tree(axs[1], [S1, S2], "(b) Generation", "best union, then the best in the\ngrown tree; gains 9.3 and 0.8", new=(S1, S2))
    tree(axs[2], [S1, S2], "(c) Re-selection", "prices $w(6)=2.0$, $w(4)=1.2$:\n9.3 kept, 0.8 dropped", new=(S1,), dashed=(S2,))
    tree(axs[3], [S1], "(d) Swaps and polish", "each line against its best rival;\nthen one meter moves", new=(S1,), moved=((3, 0), 2))
    save(fig, "fig3_refinement")


# ------------------------------------------------------------------------------------------------------- results
def passive():
    fig, axs = plt.subplots(1, 2, figsize=(7.1, 2.55), gridspec_kw=dict(width_ratios=(1.25, 1), wspace=.42))
    ax = axs[0]
    days, D = (5, 6, 8), ("5+0", "6+0", "8+0")
    lab = {"SB": ("SB (node MIQP off)", 0), "RNJ-t": ("RNJ, tuned", 0), "RG-t": ("RG, tuned", 0), "Flynn": ("Flynn et al.", 2.2),
           "best builder": ("best of nine builders", -2.8), "PROP": ("PROP", 0)}
    mk = {"SB": "s", "RNJ-t": "^", "RG-t": "v", "Flynn": "D", "best builder": "P", "PROP": "o"}
    for m, (name, dy) in lab.items():
        y = [interval(P(d, m)) for d in D]
        col = BLUE if m == "PROP" else GRAY
        v = np.array(y)
        ax.errorbar(days, v[:, 0], yerr=[v[:, 0]-v[:, 1], v[:, 2]-v[:, 0]], color=col, lw=2 if m == "PROP" else 1.1, marker=mk[m],
                    ms=5.5 if m == "PROP" else 4.5, mec="white", mew=.7, elinewidth=.8, capsize=1.5, zorder=4 if m == "PROP" else 3)
        ax.text(8.18, v[2, 0]+dy, name, va="center", fontsize=7, fontweight="bold" if m == "PROP" else None)
    ax.set(xlim=(4.7, 10.6), ylim=(0, 104), xticks=days, xlabel="Passive days", ylabel="MAST accuracy (%)",
           title="(a) All 96 cases")
    ax.spines["bottom"].set_bounds(4.7, 8.2)
    grid(ax)
    ax = axs[1]
    for s, col, name, ls in (("A", BLUE, "A: homes", "-"), ("M", ORANGE, "M: microgrids", "-")):
        v = np.array([interval(P(d, "PROP", s)) for d in D])
        ax.errorbar(np.array(days)+(.05 if s == "M" else -.05), v[:, 0], yerr=[v[:, 0]-v[:, 1], v[:, 2]-v[:, 0]], color=col, lw=2, marker="o" if s == "A" else "s",
                    ms=5.5, mec="white", mew=.7, elinewidth=.8, capsize=1.5)
        ax.text(5.1 if s == "A" else 6.5, 99.35 if s == "A" else 96.5, name, fontsize=7, ha="left", va="center")
    ax.set(xlim=(4.7, 8.3), ylim=(91, 100.3), xticks=days, xlabel="Passive days", ylabel="MAST accuracy (%)",
           title="(b) PROP by case set (note the scale)")
    grid(ax)
    save(fig, "fig4_passive")


def active():
    fig, axs = plt.subplots(1, 2, figsize=(7.1, 2.5), sharey=True, gridspec_kw=dict(wspace=.08))
    steps = (("5+0", "PROP"), ("6+0", "PROP"), ("5+1", "NOORD"), ("5+1", "PROP"))
    rng = np.random.default_rng(1)
    for ax, s, t in zip(axs, ("A", "M"), ("(a) A: homes, 48 cases", "(b) M: microgrids, 48 cases")):
        X = [P(d, m, s) for d, m in steps]
        for c in X[0]:
            y = [100*(1-x[c]["kept"]/x[c]["n"]) for x in X]
            ax.plot(np.arange(4)+rng.uniform(-.05, .05), y, color=LIGHT, lw=.6, marker="o", ms=1.8, alpha=.75, zorder=1)
        v = np.array([interval(x) for x in X])
        e = 100-v[:, 0]
        ax.errorbar(range(4), e, yerr=[v[:, 2]-v[:, 0], v[:, 0]-v[:, 1]], color=BLUE, lw=2, marker="o", ms=5.5, mec="white", mew=.7,
                    elinewidth=.9, capsize=2, zorder=3)
        for k in range(4):
            ax.annotate(f"{e[k]:.1f}", (k, e[k]), textcoords="offset points", xytext=(7, 5), fontsize=7.5, fontweight="bold",
                        bbox=dict(fc="white", ec="none", pad=.4, alpha=.85), zorder=5)
        ax.set_xticks(range(4), ["5 days", "6 days", "5 + 1,\nno orders", "5 + 1,\norders"])
        ax.set(title=t, xlim=(-.25, 3.4), ylim=(-.6, 30.5))
        grid(ax)
    axs[0].set_ylabel("Meters outside the\nagreement subtree (%)")
    save(fig, "fig5_active")


def matched():
    fig, axs = plt.subplots(1, 2, figsize=(7.1, 2.5), gridspec_kw=dict(width_ratios=(1.5, 1), wspace=.28))
    ax, bx = axs
    y, ticks = 0, []
    for s in ("M", "A", "A+M"):
        X = P("5+1", "PROP", s)
        T = total(X)
        for m in RULES:
            q = pair(X, P("5+1", m, s))
            ax.errorbar(q["diff"], y, xerr=[[q["diff"]-q["lo"]], [q["hi"]-q["diff"]]], fmt="o", color=BLUE, ms=5.5, mec="white", mew=.7,
                        elinewidth=1.4, capsize=2)
            ax.text(2.32, y, f"{q['better']}/{q['worse']}/{q['tied']}", va="center", fontsize=7)
            t = total(P("5+1", m, s))
            bx.scatter(t["settled"]/T["settled"], y, s=30, color=GRAY, marker="s", edgecolor="white", lw=.7, zorder=3,
                       label="settled spend" if not ticks else None)
            bx.scatter(t["kwh_delivered"]/T["kwh_delivered"], y, s=34, color=ORANGE, marker="D", edgecolor="white", lw=.7, zorder=3,
                       label="delivered energy" if not ticks else None)
            ticks.append((y, m))
            y -= 1
        ax.text(-1.24, y+3.85, dict(M="M: microgrids", A="A: homes").get(s, "A + M"), fontsize=7.5, fontweight="bold", va="center", ha="left")
        y -= 1.1
    for a in axs:
        a.set_yticks([t[0] for t in ticks], [t[1] for t in ticks])
        a.set_ylim(y+1.4, 1.3), a.tick_params(axis="y", length=0)
        a.spines["left"].set_visible(False)
        grid(a, "x")
    ax.axvline(0, color=INK, lw=.8)
    ax.set(xlim=(-.55, 3.), xticks=(-.5, 0, .5, 1, 1.5, 2), xlabel="PROP minus the rule, MAST points (95% interval)", title="(a) Accuracy")
    ax.text(2.32, .95, "better/worse/tied", fontsize=7, va="center")
    bx.axvline(1, color=INK, lw=.8)
    bx.set(xlim=(.87, 1.16), xlabel="Ratio to PROP", title="(b) Spend and energy")
    bx.legend(loc="lower right", bbox_to_anchor=(1.02, .98), ncol=2, handletextpad=.1, columnspacing=.8)
    bx.set_title("")
    ax.set_title("")
    ax.text(-.02, 1.06, "(a) Accuracy", transform=ax.transAxes, fontsize=8)
    bx.text(-.22, 1.06, "(b)", transform=bx.transAxes, fontsize=8)
    save(fig, "fig6_matched")


def tradeoff():
    fig, axs = plt.subplots(1, 2, figsize=(7.1, 2.35), sharey=True, gridspec_kw=dict(wspace=.1))
    for ax, s, t, off in zip(axs, ("A", "M"), ("(a) A: homes", "(b) M: microgrids"),
                             ({"RAND-H": (-6, 5), "RAND-F": (-6, -11), "EXC": (6, 5), "PROP": (0, 27)},
                              {"RAND-H": (6, -10), "RAND-F": (6, 5), "EXC": (6, 5), "PROP": (6, 5)})):
        for m in ("RAND-H", "RAND-F", "EXC", "PROP"):
            X = P("5+1", m, s)
            v, x = interval(X), total(X)
            e = x["kwh_delivered"]/x["N"]
            col = BLUE if m == "PROP" else GRAY
            ax.errorbar(e, v[0], yerr=[[v[0]-v[1]], [v[2]-v[0]]], fmt=dict(PROP="o", EXC="D").get(m, "s"), color=col, ms=6.5 if m == "PROP" else 5.5,
                        mec="white", mew=.7, elinewidth=1., capsize=2, zorder=4 if m == "PROP" else 3)
            ax.annotate(f"{m} ({x['settled']/x['N']:.0f} CNY)", (e, v[0]), textcoords="offset points", xytext=off[m], fontsize=7,
                        ha="right" if off[m][0] < 0 else "left" if off[m][0] else "center", fontweight="bold" if m == "PROP" else None,
                        bbox=dict(fc="white", ec="none", pad=.3, alpha=.8), zorder=5)
        ax.set(title=t, xlabel="Delivered energy (kWh per probing day)", ylim=(96.9, 100.1),
               xlim=(112, 222) if s == "A" else (212, 272))
        grid(ax)
    axs[0].set_ylabel("MAST accuracy (%)")
    save(fig, "fig8_tradeoff")


def chosen_days():
    """The two days shown. Representative: of the microgrid days on feeders with cabinets in which the leader changed,
    the one whose five-day tree has the (lower) median number of wrong lines, false plus missing; ties go to the lowest
    seed, then the layout and draw. Contrast: of the same days, the one whose final tree has the most wrong lines (the
    same tie rule)."""
    st, en = P("5+0", "PROP", "M"), P("5+1", "PROP", "M")
    D = [(c, st[c]["false"]+st[c]["missed"], en[c]["false"]+en[c]["missed"]) for c in en
         if en[c]["all"][0]["leader_changes"] and en[c]["cabs"]]
    key = lambda c: (en[c]["seed"], ("M1", "M2s", "M2p").index(en[c]["layout"]), en[c]["draw"])
    med = statistics.median_low([x[1] for x in D])
    a = min((x[0] for x in D if x[1] == med), key=key)
    top = max(x[2] for x in D)
    b = min((x[0] for x in D if x[2] == top), key=key)
    for c in (a, b):
        r = en[c]["all"][0]
        print(f"day {c}: of {len(D)} days, median {med}; start false {st[c]['false']} missed {st[c]['missed']} kept {st[c]['kept']}/{st[c]['n']}; "
              f"end false {en[c]['false']} missed {en[c]['missed']} kept {en[c]['kept']}; leader changes {r['leader_changes']}; "
              f"leader kept {r['kept_leader']}; settled {r['settled']:.0f} spent after {r['spent_after']:.0f} of {r['committed']:.0f}")
    return a, b


def chosen_feeder():
    """The real-feeder example: of the 14 cases with one probing day, the one with the (lower) median share of meters kept by PROP."""
    en = P("5+1 real", "PROP", "R")
    return sorted(en, key=lambda c: (en[c]["kept"]/en[c]["n"], en[c]["layout"], en[c]["draw"]))[(len(en)-1)//2]


def day_folder(name):
    """PROP's probing day of a case with the adopted settings (groups CLN81, CLN8286)."""
    _, _, _, layout, draw, _, s = name.split("_")
    return os.path.join(RUNS, "PIPE", "CLN81" if s == "s81" else "CLN8286", "jobs", f"new_{layout}_{draw}_{s}")


def day_log(name):
    r, = (json.loads(x) for x in open(os.path.join(day_folder(name), "day.jsonl"), encoding="utf-8") if x.strip())
    assert r["feeder"] == name
    return r["splits"]["1"]["days"][0]


def day_figure(name, out):
    d, r = day_log(name), P("5+1", "PROP")[name]["all"][0]
    H = d["hourly"]
    fig, axs = plt.subplots(3, 1, figsize=(7.1, 4.6), sharex=True, gridspec_kw=dict(height_ratios=(1.7, 1.1, .8), hspace=.34))
    ax = axs[0]
    asked = [h["hour"] for h in H if h["asked"]]
    seg = np.cumsum([h["asked"] for h in H])
    tracks = {}
    for h, s in zip(H, seg):
        for q, g in {**h["open"], **h["closed"]}.items():
            tracks.setdefault((s, q), []).append((h["hour"], g))
    for (s, q), v in tracks.items():
        v = np.array(v, float)
        ax.plot(v[:, 0]+.5, np.clip(v[:, 1], -8, 14), color=LIGHT, lw=.8, marker="o", ms=2.6, mfc=GRAY, mec="none", zorder=2)
    neg = [(h["hour"]+.5, g) for h in H for g in h["open"].values() if g < 0]
    if neg:
        ax.scatter(*zip(*[(a, max(b, -8)) for a, b in neg]), s=15, color=ORANGE, zorder=4, label="scores better than the leader")
    ax.axhline(4.6, color=BLUE, lw=1.2, zorder=3)
    ax.text(24.1, 4.6, "target\n$m=4.6$", va="center", fontsize=7)
    ax.axhline(0, color=GRAY, lw=.6)
    for k, a in enumerate(asked):
        for b in axs:
            b.axvline(a+.03, color=INK, lw=.9, ls=(0, (3, 2)), zorder=1, label="leader changes" if b is ax and k == 0 else None)
    lo, hi = min([0]+[g for _, g in neg]), max(g for v in tracks.values() for _, g in v)
    ax.set(ylim=(max(lo, -8)-1.2, min(hi, 14)+1), ylabel="Score gap of each\nquestion, $H(R)-H(\\ell)$")
    ax.legend(loc="lower right", bbox_to_anchor=(1., .99), ncol=2, handletextpad=.5)
    ax.text(0, 1.04, "(a) Competing trees", transform=ax.transAxes, fontsize=8)
    grid(ax)
    ax = axs[1]
    up = [sum(u for u in h["order"].values() if u > 0) if h.get("order") else 0 for h in H]
    dn = [sum(u for u in h["order"].values() if u < 0) if h.get("order") else 0 for h in H]
    x = np.arange(len(H))+.5
    ax.bar(x, up, .72, color=BLUE, label="demand raised")
    ax.bar(x, dn, .72, color=ORANGE, label="demand reduced")
    cap = r["cap_kw"]
    ax.axhline(0, color=GRAY, lw=.6)
    for v in (cap, -cap):
        ax.axhline(v, color=INK, lw=.7, ls=":")
    ax.text(24.1, cap, "cap", va="center", fontsize=7)
    ax.set(ylabel="Ordered\npower (kW)", ylim=(-1.12*cap, 1.12*cap))
    ax.legend(loc="lower right", bbox_to_anchor=(1., .98), ncol=2, handlelength=1., handletextpad=.4)
    ax.text(0, 1.05, "(b) Orders", transform=ax.transAxes, fontsize=8)
    grid(ax)
    ax = axs[2]
    s = np.concatenate([[0], np.cumsum([(h.get("delivery") or {}).get("settled") or 0. for h in H])])
    ax.plot(range(len(s)), s, color=BLUE, lw=2)
    ax.text(24.1, s[-1], f"{s[-1]:.0f}", va="center", fontsize=7)
    ax.set(ylabel="Settled spend\n(CNY)", xlabel="Hour of the probing day", xlim=(0, 24), xticks=range(0, 25, 3), ylim=(0, 1.12*s[-1]))
    ax.text(0, 1.07, "(c) Cumulative cost", transform=ax.transAxes, fontsize=8)
    grid(ax)
    print(name, "settled", s[-1], r["settled"], "open at hour 0", len(H[0]["open"]), "last", len(H[-1]["open"]))
    save(fig, out)


CAUSES = (("information", "too little information", "#1f5fa8"), ("fixed meter errors", "fixed meter errors", "#eda100"), ("noise", "random noise", "#8a8a86"),
          ("search", "better tree missed by the search", "#b3261e"))


def feeders():
    """Real feeders: accuracy by record length, by feeder, and the meters lost by the cause of the wrong tree."""
    fig, axs = plt.subplots(1, 3, figsize=(7.1, 2.65), gridspec_kw=dict(width_ratios=(1.35, 1.05, 1), wspace=.42))
    days = (8, 12, 16)
    ax = axs[0]
    lab = {"PROP": ("PROP", 0, "o"), "SB": ("SB", 0, "s"), "RNJ-t": ("RNJ, tuned", 0, "^"), "RG-t": ("RG, tuned", 0, "v"), "best builder": ("best of nine", 0, "P")}
    end = {m: interval(P("16+0 real", m, "R"))[0] for m in lab}
    y0 = dict(end)
    for a, b in zip(sorted(end, key=end.get)[:-1], sorted(end, key=end.get)[1:]):      # labels at least 5 points apart
        y0[b] = max(y0[b], y0[a]+5.5)
    for m, (name, _, mark) in lab.items():
        v = np.array([interval(P(f"{d}+0 real", m, "R")) for d in days])
        big = m == "PROP"
        ax.errorbar(np.array(days)+(.25 if m == "SB" else 0), v[:, 0], yerr=[v[:, 0]-v[:, 1], v[:, 2]-v[:, 0]] if m in ("PROP", "SB") else None, color=BLUE if big else GRAY, lw=2 if big else 1.1,
                    marker=mark, ms=5.5 if big else 4.5, mec="white", mew=.7, elinewidth=.8, capsize=1.5, zorder=4 if big else 3)
        ax.text(16.5, y0[m], name, va="center", fontsize=7, fontweight="bold" if big else None)
    ax.axhline(80, color=LIGHT, lw=.8, ls=(0, (4, 3)), zorder=1)
    ax.set(xlim=(7.3, 21.5), ylim=(0, 104), xticks=days, xlabel="Passive days", ylabel="MAST accuracy (%)", title="(a) Seven real feeders")
    ax.spines["bottom"].set_bounds(7.3, 16.5)
    grid(ax)
    ax = axs[1]
    by = lambda d: {x: total({c: r for c, r in P(f"{d}+0 real", "PROP", "R").items() if r["layout"] == x})["mast"] for x in ("F83", "F101", "F100", "F397", "F34", "F95", "F36")}
    V = {d: by(d) for d in days}
    order = sorted(V[16], key=lambda x: (V[16][x], V[8][x]))
    for i, x in enumerate(order):
        ax.plot([V[d][x] for d in days], [i]*3, color=LIGHT, lw=1.2, zorder=2)
        for d, col, size in zip(days, ("#a9cdf5", "#5fa0ea", "#1f5fa8"), (7.5, 5.8, 4.2)):
            ax.plot(V[d][x], i, "o", color=col, ms=size, mec="white", mew=.7, zorder=3+d/100, label=f"{d} days" if not i else None)
    ax.set(yticks=range(len(order)), yticklabels=order, xlim=(25, 104), ylim=(-.6, 7.9), xlabel="MAST accuracy of PROP (%)", title="(b) By feeder")
    ax.legend(loc="upper left", ncols=3, handletextpad=0., columnspacing=.7, borderaxespad=0., fontsize=6.8)
    grid(ax, "x")
    ax = axs[2]
    low = np.zeros(3)
    for key, name, col in CAUSES:
        v = np.array([100*sum(r["n"]-r["kept"] for r in P(f"{d}+0 real", "PROP", "R").values() if not r["exact"] and r["all"][0]["why"]["cause"] == key)
                      / total(P(f"{d}+0 real", "PROP", "R"))["n"] for d in days])
        if v.any():
            ax.bar(range(3), v, bottom=low, width=.58, color=col, ec="white", lw=1.2, label=name, zorder=3)
            for i, q in enumerate(v):
                if q >= 2.5:
                    ax.text(i, low[i]+q/2, f"{q:.0f}", ha="center", va="center", fontsize=7, color="white" if col != "#eda100" else INK, zorder=4)
        low += v
    ax.set(xticks=range(3), xticklabels=days, xlabel="Passive days", ylabel="Meters lost (% of all)", ylim=(0, 46), title="(c) Why meters are lost")
    ax.legend(loc="upper right", fontsize=6.8, handlelength=1., handletextpad=.5, borderaxespad=0.)
    grid(ax)
    save(fig, "fig9_feeders")


def feeder_days():
    """Real feeders: one, two and three probing days beside passive days: accuracy, paired differences, and where the difference lies."""
    fig, axs = plt.subplots(1, 3, figsize=(7.1, 2.5), gridspec_kw=dict(width_ratios=(1.25, 1.05, 1), wspace=.38))
    at = lambda q, m="PROP": {c: r for c, r in P(f"{q} real", m, "R").items()}
    ax = axs[0]
    for q, m, col, mark, name in (([(d, f"{d}+0") for d in (5, 6, 7, 8, 12, 16)], "PROP", INK, "D", "passive days only"),
                            ([(5, "5+0")]+[(5+d, f"5+{d}") for d in (1, 2, 3)], "NOORD", GRAY, "s", "5 + probing days, no orders"),
                            ([(5, "5+0")]+[(5+d, f"5+{d}") for d in (1, 2, 3)], "PROP", BLUE, "o", "5 + probing days, orders")):
        v = [total(at(p, "PROP" if p == "5+0" else m))["mast"] for _, p in q]
        ax.plot([d for d, _ in q], v, color=col, lw=2 if col == BLUE else 1.1, marker=mark, ms=5.5 if col == BLUE else 4.2, mec="white", mew=.7, zorder=4 if col == BLUE else 3, label=name)
    h, w = ax.get_legend_handles_labels()
    ax.legend(h[::-1], w[::-1], loc="lower right", fontsize=6.8, handlelength=1.6, borderaxespad=0.)
    ax.set(xlim=(4.6, 16.6), ylim=(57, 86), xticks=(5, 6, 7, 8, 12, 16), xlabel="Days of data", ylabel="MAST accuracy (%)", title="(a) Accuracy of PROP")
    grid(ax)
    ax = axs[1]
    for i, (m, col, mark, name) in enumerate(((None, INK, "D", "less passive days only"), ("NOORD", GRAY, "s", "less no orders"))):
        for d in (1, 2, 3):
            q = pair(at(f"5+{d}"), at(f"5+{d}", m) if m else at(f"{5+d}+0"))
            ax.errorbar(d+(i-.5)*.24, q["diff"], yerr=[[q["diff"]-q["lo"]], [q["hi"]-q["diff"]]], fmt=mark, color=col, ms=5, mec="white", mew=.7, elinewidth=1., capsize=2,
                        label=name if d == 1 else None, zorder=3)
    ax.axhline(0, color=INK, lw=.7)
    ax.set(xlim=(.5, 3.5), ylim=(-4, 16.5), xticks=(1, 2, 3), xlabel="Probing days after five passive days", ylabel="Points", title="(b) PROP's orders, paired")
    ax.legend(loc="upper left", handletextpad=.3, borderaxespad=0., fontsize=6.8)
    grid(ax)
    ax = axs[2]
    F = ("F83", "F101", "F100", "F397", "F34", "F95", "F36")
    diff = lambda X, Y: {x: sum(r["kept"]-Y[c]["kept"] for c, r in X.items() if r["layout"] == x) for x in F}
    A, B = diff(at("5+3"), at("8+0")), diff(at("5+3"), at("5+3", "NOORD"))
    order = sorted(F, key=lambda x: (A[x], B[x]))
    ax.barh([i+.19 for i in range(7)], [A[x] for x in order], height=.34, color=INK, zorder=3)
    ax.barh([i-.19 for i in range(7)], [B[x] for x in order], height=.34, color=LIGHT, zorder=3)
    ax.axvline(0, color=INK, lw=.7)
    ax.set(yticks=range(7), yticklabels=order, xlabel="Meters gained, two draws", title="(c) After three days, by feeder", xlim=(-7, 30))
    grid(ax, "x")
    save(fig, "fig14_feeder_days")


def transfer():
    """Every method on the data of every probing rule: the method decides, better data help every method a little."""
    fig, axs = plt.subplots(1, 2, figsize=(7.1, 2.55), gridspec_kw=dict(width_ratios=(1.35, 1), wspace=.52))
    D = (("NOORD", "none"), ("RAND-H", "RAND-H"), ("RAND-F", "RAND-F"), ("EXC", "EXC"), ("PROP", "PROP"))
    M = (("PROP, both starts", "PROP", "o"), ("SB", "SB", "s"), ("RNJ-t", "RNJ, tuned", "^"), ("RG-t", "RG, tuned", "v"), ("best builder", "best of nine", "P"))
    ax = axs[0]
    for m, name, mark in M:
        v = np.array([interval(P(f"5+1 data {d}", m)) for d, _ in D])
        big = m.startswith("PROP")
        ax.errorbar(np.arange(5)+dict(s=-.05, v=.05).get(mark, 0), v[:, 0], yerr=[v[:, 0]-v[:, 1], v[:, 2]-v[:, 0]], color=BLUE if big else GRAY, lw=2 if big else 1.1, marker=mark,
                    ms=5.5 if big else 4.5, mec="white", mew=.7, elinewidth=.7, capsize=1.3, zorder=4 if big else 3)
        ax.text(4.22, v[-1, 0], name, va="center", fontsize=7, fontweight="bold" if big else None)
    ax.set(xlim=(-.3, 5.6), ylim=(0, 104), xticks=range(5), xticklabels=[n for _, n in D], xlabel="Rule that bought the orders of the sixth day",
           ylabel="MAST accuracy (%)", title="(a) Identification method and data")
    ax.spines["bottom"].set_bounds(-.3, 4.2), ax.tick_params(axis="x", labelsize=6.8)
    grid(ax)
    ax = axs[1]
    for i, (m, name, mark) in enumerate(M):
        q = pair(P("5+1 data PROP", m), P("5+1 data NOORD", m))
        col = BLUE if m.startswith("PROP") else GRAY
        ax.errorbar(q["diff"], -i, xerr=[[q["diff"]-q["lo"]], [q["hi"]-q["diff"]]], fmt=mark, color=col, ms=5.5, mec="white", mew=.7, elinewidth=1.4, capsize=2)
        ax.text(7.5, -i, f"{q['better']}/{q['worse']}/{q['tied']}", va="center", fontsize=7)
    ax.text(7.5, .72, "better/worse/tied", va="center", fontsize=7)
    ax.axvline(0, color=INK, lw=.8)
    ax.set(yticks=[-i for i in range(5)], yticklabels=[n for _, n, _ in M], ylim=(-4.5, 1), xlim=(-1, 10.6), xticks=(0, 2, 4, 6),
           xlabel="PROP's data less no orders, points", title="(b) What PROP's data add")
    ax.tick_params(axis="y", length=0), ax.spines["left"].set_visible(False), ax.spines["bottom"].set_bounds(-1, 7.2)
    grid(ax, "x")
    save(fig, "fig10_transfer")


def value():
    """What the money buys: accuracy against spending for three values of evidence and the other rules, and when the orders are bought."""
    fig, axs = plt.subplots(1, 2, figsize=(7.1, 2.45), gridspec_kw=dict(width_ratios=(1.25, 1), wspace=.26))
    ax = axs[0]
    V = ((r"$\psi/4$", "5+1 value x1/4", "#8fbdf0"), (r"$\psi$", "5+1", BLUE), (r"$4\psi$", "5+1 value x4", "#0f3f78"))
    pts = [("no orders", P("5+1", "NOORD"), GRAY, "s", (7, 0))]
    pts += [(m, P("5+1", m), GRAY, k, o) for m, k, o in (("RAND-H", "s", (-7, -6)), ("RAND-F", "s", (-7, 3)), ("EXC", "D", (7, -3)))]
    pts += [(n, P(q, "PROP"), c, "o", o) for (n, q, c), o in zip(V, ((-7, 0), (-7, 1), (8, 0)))]
    line = []
    for n, X, c, k, o in pts:
        v, t = interval(X), total(X)
        e = 0. if n == "no orders" else t["settled"]/t["N"]
        ax.errorbar(e, v[0], yerr=[[v[0]-v[1]], [v[2]-v[0]]], fmt=k, color=c, ms=6.5 if k == "o" else 5, mec="white", mew=.7, elinewidth=1., capsize=2, zorder=4 if k == "o" else 3)
        ax.annotate(n, (e, v[0]), textcoords="offset points", xytext=o, fontsize=7.5 if k == "o" else 7, va="center", ha="right" if o[0] < 0 else "left",
                    fontweight="bold" if k == "o" else None, bbox=dict(fc="white", ec="none", pad=.2, alpha=.75), zorder=5)
        if k == "o" or n == "no orders":
            line.append((e, v[0]))
    ax.plot(*zip(*line), color=GRAY, lw=.8, ls=(0, (4, 3)), zorder=2)
    ax.set(xlim=(-25, 760), ylim=(96.9, 100.2), xlabel="Settled spending (CNY per probing day)", ylabel="MAST accuracy (%)", title="(a) Accuracy and spending, 96 cases")
    grid(ax)
    ax = axs[1]
    for (n, q, c), dy in zip(V, (-1, -3, 4)):
        X = P(q, "PROP")
        s = np.array([100*np.mean([r["all"][0]["hourly_cost"][h] > 0 for r in X.values()]) for h in range(24)])
        ax.plot(range(24), s, color=c, lw=1.8, marker="o", ms=2.6)
        ax.text(23.5, s[-1]+dy, n, fontsize=7.5, va="center", fontweight="bold")
    ax.set(xlim=(-.5, 26.6), ylim=(0, 104), xticks=(0, 6, 12, 18, 23), xlabel="Hour of the probing day", ylabel="Days with an order (%)", title="(b) When orders are bought")
    ax.spines["bottom"].set_bounds(-.5, 23.2)
    grid(ax)
    save(fig, "fig11_value")


def noise():
    """Voltage noise: what it costs after eight days, and what a longer record brings back."""
    fig, axs = plt.subplots(1, 2, figsize=(3.45, 1.95), sharey=True, gridspec_kw=dict(wspace=.1))
    for ax, x, points in ((axs[0], (1, 1.5, 2), ("8+0", "8+0 noise x1.5", "8+0 noise x2")), (axs[1], (8, 12, 18), [f"{d}+0 long x1.5" for d in (8, 12, 18)])):
        for m, col, mark in (("SB", GRAY, "s"), ("PROP", BLUE, "o")):
            v = np.array([interval(P(q, m)) for q in points])
            ax.errorbar(x, v[:, 0], yerr=[v[:, 0]-v[:, 1], v[:, 2]-v[:, 0]], color=col, lw=2 if m == "PROP" else 1.1, marker=mark, ms=5 if m == "PROP" else 4, mec="white", mew=.6,
                        elinewidth=.8, capsize=1.5, zorder=4)
            left = m == "PROP" and ax is axs[0]                     # its line falls to the right of the label
            ax.annotate(m, (x[1], v[1, 0]), textcoords="offset points", xytext=(-7 if left else 4, -11), ha="right" if left else "left", fontsize=7.5, fontweight="bold" if m == "PROP" else None)
        grid(ax)
    ref = interval(P("8+0 long x1", "PROP"))[0]
    axs[1].axhline(ref, color=INK, lw=.8, ls=(0, (4, 3)), zorder=5)
    axs[1].text(18.8, ref+1.6, "8 days, normal noise", fontsize=6.8, ha="right", va="bottom")
    axs[0].set(xlim=(.85, 2.15), ylim=(30, 108), xticks=(1, 1.5, 2), xticklabels=("×1", "×1.5", "×2"), yticks=(40, 60, 80, 100), xlabel="Voltage noise", ylabel="MAST accuracy (%)", title="(a) 8 days")
    axs[1].set(xlim=(7, 19), xticks=(8, 12, 18), xlabel="Passive days", title="(b) Noise ×1.5")
    save(fig, "fig12_noise")


def day():
    a, b = chosen_days()
    day_figure(a, "fig7_day")
    day_figure(b, "figA1_day_contrast")


def examples():
    """Two reconstructions (examples.py): the true tree, SB after six days, PROP after five, PROP after five days and one probing day.
    One order of the meters for all four trees of a case (that of the true tree)."""
    E = json.load(open(os.path.join(DATA, "examples.json"), encoding="utf-8"))
    fig, axs = plt.subplots(4, 2, figsize=(7.1, 5.3), gridspec_kw=dict(hspace=.42, wspace=.06))
    title = {"SB": "SB, 6 + 0 days", "5+0": "PROP, 5 + 0 days", "5+1": "PROP, 5 + 1 days"}
    for col, (ex, head) in enumerate(zip(E, ("Layout M1", "Real feeder F397"))):
        n, truth, roots = ex["n"], {frozenset(X) for X in ex["truth"]}, {frozenset(X) for X in ex["roots"]}
        full = frozenset(range(n))

        def kids(T, u):
            inner = [X for X in T if X < u]
            top = [X for X in inner if not any(X < Y for Y in inner)]
            return top+[frozenset([i]) for i in sorted(u-frozenset().union(*top))]

        def order(u):
            return [i for X in sorted(kids(truth, u), key=lambda X: (-len(X), min(X))) for i in (order(X) if len(X) > 1 else X)]
        x = {i: k for k, i in enumerate(order(full))}
        panels = [("true tree", truth, full, 0)]
        for z in ex["trees"]:
            T = {frozenset(X) for X in z["lines"]}
            panels.append((title.get(z["method"], title.get(z["point"])), T, frozenset(z["kept"]), len(truth-T)))
        deep = max(sum(X <= Y for Y in T) for _, T, _, _ in panels for X in T)+1
        for row, (name, T, kept, missed) in enumerate(panels):
            ax = axs[row, col]
            at = {}

            def place(u, d):
                if len(u) == 1:
                    at[u] = (x[min(u)], 0.)
                else:
                    below = [place(X, d+1)[0] for X in kids(T, u)]
                    at[u] = ((n-1)/2 if len(u) == n and len(below) > 1 else np.mean(below), 1-d/deep)
                return at[u]
            place(full, 0)
            for u in [full, *sorted(T, key=len, reverse=True)]:
                for X in kids(T, u):
                    wrong = len(X) > 1 and X not in truth
                    ax.plot(*zip(at[u], at[X]), color=ORANGE if wrong else LIGHT if len(X) == 1 else INK, lw=1.7 if wrong else .45 if len(X) == 1 else 1.1,
                            zorder=2 if wrong else 1 if len(X) == 1 else 3, solid_capstyle="round")
            cab = [X for X in T if X in truth]
            if cab:
                ax.scatter(*zip(*[at[X] for X in cab]), s=[24 if X in roots else 8 for X in cab], marker="s", color=[BLUE if X in roots else INK for X in cab], zorder=4)
            bad = [X for X in T if X not in truth]
            if bad:
                ax.scatter(*zip(*[at[X] for X in bad]), s=11, marker="s", color=ORANGE, zorder=5)
            ax.scatter(*at[full], s=22, marker="^", color=INK, zorder=5)
            for i in range(n):
                ok = i in kept
                ax.plot(x[i], 0, "o", ms=2.5 if ok else 3., mfc=INK if ok else "white", mec=INK if ok else ORANGE, mew=.4 if ok else 1., zorder=5)
            word = f"{len(truth)} lines, {n} meters" if not row else f"{len(kept)} of {n} meters; {missed} missing, {len(bad)} false"
            ax.set_title(f"({'abcdefgh'[4*col+row]}) {head+', ' if not row else ''}{name}", fontsize=7.5, pad=3)
            ax.text(1, 1.03, word, transform=ax.transAxes, ha="right", va="bottom", fontsize=6.8, color=GRAY)
            ax.set(xlim=(-1, n), ylim=(-.09, 1.08))
            ax.axis("off")
    h = [plt.Line2D([], [], color=INK, lw=1.1, marker="s", ms=3, label="true line"), plt.Line2D([], [], color=INK, lw=1.1, marker="s", ms=5, mfc=BLUE, mec=BLUE, label="true cabinet line"),
         plt.Line2D([], [], color=ORANGE, lw=1.7, marker="s", ms=3.4, label="false line"), plt.Line2D([], [], color=INK, ls="", marker="o", ms=3, label="meter in the agreement subtree"),
         plt.Line2D([], [], color=ORANGE, mfc="white", ls="", marker="o", ms=3.4, label="meter outside")]
    fig.legend(handles=h, loc="lower center", ncol=5, bbox_to_anchor=(.5, .045), handletextpad=.5, columnspacing=1.6, fontsize=7)
    save(fig, "fig13_examples")


if __name__ == "__main__":
    DATA, RUNS, OUT = sys.argv[1:4]
    PNG = sys.argv[4] if len(sys.argv) > 4 else ""
    os.makedirs(OUT, exist_ok=True)
    R, CASES = load(DATA), json.load(open(os.path.join(DATA, "cases.json"), encoding="utf-8"))
    P = lambda *a, **k: pick(R, *a, **k)
    for f in (workflow, feeder, refinement, passive, active, matched, day, tradeoff, feeders, feeder_days, transfer, value, noise, examples):
        if len(sys.argv) <= 5 or f.__name__ in sys.argv[5:]:
            f()
