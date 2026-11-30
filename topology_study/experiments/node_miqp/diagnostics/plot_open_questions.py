"""The questions probing has to answer (seed 81, the main cases): after 8 passive days, which children's place is still
open in the TRUE tree. Left: the three structures (A1, A2s2, A2p) with each single home's alternative places and their
gaps (H(alternative) - H(true), score units; draw 0 | draw 1; decided at m = 4.6). Right: the weakest one-meter moves
across each cabinet line (diagnostics/hard_meters_s81.jsonl): only single homes fall below m.
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/plot_open_questions.py
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

from ptid.method.sets import canonical
from ptid.runs import main_cases as mc
from ptid.runs.node_probe import participants
from ptid.runs.node_probe2 import move
from ptid.runs.node_study import BASE_KW, M, Simulator, model_of, score

HERE = Path(__file__).resolve().parent
OUT = HERE.parent/"figures"/"probing_open_questions.png"
SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#d9d8d4"
OPEN, DECIDED, OTHER = "#eb6834", "#2a78d6", "#a3a29d"         # palette slots 2 and 1, and a neutral
LAYOUTS = (("A1", "A1: one cabinet"), ("A2s2", "A2s2: two cabinets in series"),
           ("A2p", "A2p: two cabinets side by side"))


def alternatives(layout):
    """{meter: [(destination bus, gap draw 0, gap draw 1)]} for every single home: the true tree with the home moved to
    each other parent bus (the LV board or a cabinet)."""
    out = {}
    for d in (0, 1):
        f = mc.make_main(layout, 81, d, "dev")
        model, _ = model_of(Simulator(f).history())
        true = canonical(f.truth()[0])
        h0, lines = score(model, true), f.root_lines()
        buses = [(1, None)]+[(200+k, L) for k, L in enumerate(lines)]
        for i in f.singles():
            j = next(j for j, m in enumerate(f.kid_meters()) if i in m)
            for bus, L in buses:
                if bus == f.parent(j):
                    continue
                dest = None if L is None else tuple(sorted(set(L)-{i}))
                g = score(model, move(true, i, dest, f.n))-h0
                out.setdefault(i, {}).setdefault(bus, [None, None])[d] = g
    return {i: [(b, *g) for b, g in v.items()] for i, v in out.items()}


def bus_tree(f):
    """{bus: (its children, its sub-buses)}: the LV board is bus 1, cabinet k is bus 200 + k."""
    tree = {1: ([], [])}
    for k, (_, _, parent) in enumerate(f.roots):
        tree[200+k] = ([], [])
    for k, (_, _, parent) in enumerate(f.roots):
        tree[1 if parent < 0 else 200+parent][1].append(200+k)
    for j in range(len(f.kids)):
        tree[f.parent(j)][0].append(j)
    return tree


def place(tree, bus, x0, depth, pos):
    """Children of a bus left to right, then its sub-buses; returns the next free x."""
    kids, subs = tree[bus]
    x = x0
    for j in kids:
        pos[("kid", j)] = (x, depth)
        x += 1
    for b in subs:
        x += .8 if x > x0 else 0.                                       # a gap before each sub-bus
        start = x
        x = place(tree, b, x, depth+1, pos)
        pos[("bus", b)] = ((start+x-1)/2, depth+1, start, x-1)
    return x


def sketch(ax, layout, title, alts):
    f = mc.make_main(layout, 81, 1, "dev")
    up, _ = participants(f)
    km, tree, pos = f.kid_meters(), bus_tree(f), {}
    width = place(tree, 1, 0, 0, pos)
    pos[("bus", 1)] = ((width-1)/2, 0, 0, width-1)
    Y = lambda depth: -1.6*depth
    names = {1: "LV board", **{200+k: f"cabinet {k+1}" for k in range(len(f.roots))}}
    for b in tree:                                                    # bus bars and cabinet cables
        x, depth, a, z = pos[("bus", b)]
        kids_x = [pos[("kid", j)][0] for j in tree[b][0]]+[pos[("bus", s)][0] for s in tree[b][1]]
        lo, hi = min(kids_x+[x])-.35, max(kids_x+[x])+.35
        ax.plot([lo, hi], [Y(depth)]*2, color=INK, lw=3, solid_capstyle="round", zorder=2)
        ax.text(lo, Y(depth)+.12, names[b], ha="left", va="bottom", fontsize=8.5, color=INK2)
        for s in tree[b][1]:
            sx = pos[("bus", s)][0]
            ax.plot([sx, sx], [Y(depth), Y(depth+1)], color=INK, lw=2.2, zorder=1)
            ax.text(sx+.15, Y(depth)-.8, "2.5 mOhm", fontsize=7, color=INK2, va="center")
    singles = set(f.singles())
    for j, k in enumerate(f.kids):                                    # children
        x, depth = pos[("kid", j)]
        y = Y(depth)-.75
        ax.plot([x, x], [Y(depth), y+.22], color=OTHER, lw=1, zorder=1)
        if k == (1,):
            i = km[j][0]
            gaps = [min(g for g in (g0, g1) if g is not None) for _, g0, g1 in alts.get(i, [])]
            color = OPEN if gaps and min(gaps) < M else DECIDED
            ax.scatter([x], [y], s=260, color=color, edgecolor=SURFACE, linewidth=1, zorder=6)
            ax.text(x, y, str(i), ha="center", va="center", fontsize=6.5, color="white", zorder=7,
                    fontweight="bold")
            if up[i] == 0:
                ax.text(x, y-.42, "no orders", ha="center", va="top", fontsize=6, color=INK2)
        else:
            ax.add_patch(FancyBboxPatch((x-.3, y-.22), .6, .44, boxstyle="round,pad=0.02,rounding_size=0.08",
                                        facecolor="#efeeea", edgecolor=OTHER, lw=.8, zorder=3))
            ax.text(x, y, "+".join(map(str, k)), ha="center", va="center", fontsize=6.5, color=INK2, zorder=4)
    notes = {OPEN: [], DECIDED: []}
    for i, rows in sorted(alts.items()):                              # the alternative places
        j = next(j for j, m in enumerate(km) if i in m)
        x, depth = pos[("kid", j)]
        start = (x, Y(depth)-.55)
        for b, g0, g1 in sorted(rows, key=lambda r: min(r[1], r[2])):
            if min(g0, g1) >= 3*M:
                continue
            bx, bdepth, a, z = pos[("bus", b)]
            target = (min(max(x+.6, a), z) if b != 1 else x+(1.2 if x < bx else -1.2), Y(bdepth))
            col = OPEN if min(g0, g1) < M else DECIDED
            ax.add_patch(FancyArrowPatch(start, target, connectionstyle="arc3,rad=-.35", arrowstyle="-|>",
                                         mutation_scale=9, color=col, lw=1.2, ls=(0, (3, 2)), zorder=5))
            notes[col].append(f"{i} to {names[b]}: {g0:.2f} | {g1:.2f}")
    depth = max(p[1] for p in pos.values())
    y = Y(depth)-1.75
    for col, head in ((OPEN, "open"), (DECIDED, "decided")):
        if notes[col]:
            ax.text(-.6, y, f"{head}:  "+";   ".join(notes[col]), fontsize=8, color=col, ha="left", va="center")
            y -= .55
    ax.set_xlim(-1, width+.5)
    ax.set_ylim(y, .9)
    ax.set_title(title, loc="left", fontsize=10.5, color=INK, pad=4)
    ax.axis("off")


def strip(ax):
    rows = [r for r in map(json.loads, open(HERE/"hard_meters_s81.jsonl")) if r["scale"] == 1.0]
    labels, y = [], 0
    for r in sorted(rows, key=lambda r: (["A1", "A2s2", "A2p"].index(r["layout"]), r["draw"])):
        for c, line in enumerate(r["lines"]):
            k = 0
            for w in line["weak"]:
                col = (OPEN if w["gap"] < M else DECIDED) if w["single"] else OTHER
                ax.scatter(min(w["gap"], 45), y, s=34 if w["single"] else 18, color=col, zorder=3,
                           edgecolor=SURFACE, linewidth=.8)
                if w["single"]:
                    ax.text(min(w["gap"], 45), y+(.22 if k % 2 == 0 else -.24), str(w["meter"]), fontsize=6.5,
                            color=col, ha="center", va="bottom" if k % 2 == 0 else "top")
                    k += 1
            labels.append(f"{r['layout']} d{r['draw']} cab {c+1} ({line['size']})")
            y -= 1
    ax.axvline(M, color=INK, lw=1, ls=(0, (2, 2)), zorder=2)
    ax.text(M*1.05, .6, "m = 4.6: decided", fontsize=7.5, color=INK, va="bottom")
    ax.set_xscale("log")
    ax.set_xlim(.1, 50)
    ax.set_yticks(range(0, y, -1), labels, fontsize=7.5, color=INK2)
    ax.set_ylim(y+.4, 1.2)
    ax.set_xlabel("gap of the weakest one-meter moves across the cabinet line (score units, log)", fontsize=8,
                  color=INK2)
    ax.set_title("Only single homes stay open", loc="left", fontsize=10.5, color=INK)
    ax.grid(axis="x", color=GRID, lw=.6)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(axis="x", colors=INK2, labelsize=7.5)
    ax.tick_params(axis="y", length=0)


def main():
    fig = plt.figure(figsize=(16, 10.5), facecolor=SURFACE)
    gs = fig.add_gridspec(3, 2, width_ratios=(2.4, 1), hspace=.3, wspace=.16, left=.04, right=.98, top=.885,
                          bottom=.08)
    for row, (layout, title) in enumerate(LAYOUTS):
        ax = fig.add_subplot(gs[row, 0])
        ax.set_facecolor(SURFACE)
        sketch(ax, layout, title, alternatives(layout))
    ax = fig.add_subplot(gs[:, 1])
    ax.set_facecolor(SURFACE)
    strip(ax)
    fig.suptitle("What probing has to answer: which bus a lightly loaded single home hangs from", x=.04, ha="left",
                 fontsize=13, color=INK, y=.975)
    fig.text(.04, .925, "Seed 81, the true trees after 8 passive days. Circles: single homes (number = meter); boxes: "
             "laterals (number of homes; a+b: a sub-lateral of a homes and b homes at the lateral's bus).\nDashed "
             "arrows: the same tree with the home moved to that bus; under each sketch its gap H(moved) - H(true), "
             "draw 0 | draw 1, in score units.", fontsize=8.5, color=INK2, ha="left", va="bottom", linespacing=1.5)
    fig.text(.04, .025, "Orange: open (gap below m = 4.6 in a draw). Blue: decided. Grey: other meters. Cabinet "
             "cables 2.5 mOhm. 'no orders': the home is outside the 40% that take part in probing.", fontsize=8.5,
             color=INK2, ha="left")
    OUT.parent.mkdir(exist_ok=True)
    fig.savefig(OUT, dpi=160, facecolor=SURFACE)
    print("written", OUT)


if __name__ == "__main__":
    main()
