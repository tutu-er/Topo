"""The figure of REPORT_WP.md: the width prices against the number of branches, and what the new prices change in accuracy.

  python wp_figure.py FOLDER OUT.png      (the outputs of wp_test.py; through the Topo310 environment)"""
import contextlib
import io
import math
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

INK, SOFT, PALE, GREY, BLUE, ORANGE = "#191919", "#666666", "#d9d9d9", "#8c8c8c", "#257de0", "#f47230"


def main(folder, out):
    sys.argv = ["wp_table.py", folder]
    with contextlib.redirect_stdout(io.StringIO()):
        import wp_table as T
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 9, "axes.edgecolor": SOFT, "axes.labelcolor": INK, "xtick.color": SOFT, "ytick.color": SOFT,
                         "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .7, "savefig.dpi": 170, "text.color": INK, "axes.titlesize": 9.5, "axes.titlelocation": "left"})
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.4, 4.1), gridspec_kw=dict(wspace=.38, width_ratios=(1.15, 1)))
    V = [v for q in T.A.values() for v in q["nodes"] if v["c"] <= 36]
    a.scatter([v["c"] for v in V], [v["NOISE99"] for v in V], s=11, color=ORANGE, alpha=.35, lw=0, zorder=2)
    a.scatter([v["c"] for v in V], [v["NOISE"] for v in V], s=11, color=BLUE, alpha=.35, lw=0, zorder=3)
    c = range(3, 37)
    a.plot(c, [.5*math.log(2**k-k-2) for k in c], color=INK, lw=2, zorder=4)
    a.text(20.5, 9.6, "PROP", ha="right", color=INK)
    a.set(xlabel="branches of the node", ylabel="width price (H)", xlim=(2, 37), ylim=(-.4, 14), title="Price of a new line on top of the line price")
    a.legend(handles=[plt.Line2D([], [], color=INK, lw=2, label="PROP"), *(plt.Line2D([], [], ls="", marker="o", ms=6, color=k, label=s) for k, s in ((ORANGE, "from noise, 99%"), (BLUE, "from noise, 95%")))], frameon=False, loc="upper left")
    a.texts[0].remove()
    rows = []
    for x in T.FEEDERS:
        rows.append((x, *(T.mean([T.acc(T.final(q, r))-T.acc(q["prop"]) for k, q in T.rf.items() if k[0] == x]) for r in ("NOISE", "NOISE99"))))
    rows.append(None)
    for d in (8, 6):
        rows.append((f"synthetic, {d} days", *(T.mean([T.acc(T.final(q, r))-T.acc(q["prop"]) for q in T.syn[d].values()]) for r in ("NOISE", "NOISE99"))))
    ticks = []
    for y, r in enumerate(rows):
        if r:
            for v, up, c in ((r[1], -.14, BLUE), (r[2], .14, ORANGE)):                # a little apart, so that equal values stay visible
                b.plot([0, v], [y+up, y+up], color=c, lw=1.6, alpha=.45, zorder=1)
                b.plot(v, y+up, "o", color=c, ms=7, mec="white", mew=1., zorder=3)
            ticks.append((y, r[0]))
    b.axvline(0, color=SOFT, lw=.9, zorder=0)
    b.set_yticks([t for t, _ in ticks], [s for _, s in ticks], color=INK)
    b.tick_params(axis="y", length=0)
    b.spines["left"].set_visible(False)
    b.set(ylim=(len(rows)-.4, -.6), xlabel="points of MAST accuracy against PROP", title="Change in accuracy (mean of 8 runs a feeder, 96 synthetic cases)")
    b.grid(axis="x", color=PALE, lw=.5)
    b.set_axisbelow(True)
    b.legend(handles=[plt.Line2D([], [], ls="", marker="o", ms=8, mec="white", color=k, label=s) for k, s in ((BLUE, "from noise, 95%"), (ORANGE, "from noise, 99%"))], frameon=False, loc="lower right")
    fig.savefig(out, bbox_inches="tight")


if __name__ == "__main__":
    main(*sys.argv[1:])
