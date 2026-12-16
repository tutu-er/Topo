"""Single-column, vector-only plots for the IEEE report. No TeX installation required."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter
import numpy as np

NAVY, RUST, GRAY, GRID = "#115d77", "#b04715", "#364651", "#dce3e6"
WIDTH = 3.48
matplotlib.rcParams.update({
    "pdf.fonttype": 42, "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
    "font.size": 8, "axes.labelsize": 8, "axes.labelcolor": GRAY, "axes.titlecolor": GRAY,
    "axes.titlesize": 8.2, "axes.titleweight": "bold", "axes.linewidth": .6,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#68808b",
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "xtick.color": GRAY, "ytick.color": GRAY,
    "xtick.major.size": 2.2, "ytick.major.size": 2.2, "xtick.major.width": .6,
    "ytick.major.width": .6, "xtick.major.pad": 2, "ytick.major.pad": 2,
    "legend.frameon": False, "legend.fontsize": 7.7, "text.color": GRAY,
    "lines.linewidth": 1.25, "lines.markersize": 3.9, "lines.markeredgewidth": .9,
})


def save(fig, folder, key):
    # Fixed physical widths ensure consistent font sizes in the typeset paper.
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    fig.savefig(folder / f"{key}.pdf", metadata={"Creator": "Matplotlib", "CreationDate": None})
    plt.close(fig)


def schematic(folder):
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 1.12))
    fig.subplots_adjust(left=.01, right=.99, bottom=.01, top=.99, wspace=.06)
    for i, ax in enumerate(axes):
        ax.set(xlim=(0, 120), ylim=(0, 80))
        ax.axis("off")
        ax.text(60, 74, (r"$H_0$  Separate" if i == 0 else r"$H_1$  Shared"),
                ha="center", va="center", size=8.3, weight="bold")
        ax.plot([60, 60], [60, 44], color=GRAY, lw=1.35)
        ax.plot(60, 60, marker="s", ms=4, mec=GRAY, mfc="white")
        ax.text(66, 60, "source", ha="left", va="center", size=7.5)
        ax.text(54, 52, "trunk", ha="right", va="center", size=7.5)
        for x, name in zip((20, 60, 100), "ABC"):
            start = (40, 29) if i and x < 100 else (60, 44)
            ax.plot([start[0], x], [start[1], 15], color=NAVY, lw=1.25)
            ax.plot(x, 15, marker="o", ms=4.4, mec=NAVY, mfc="white")
            ax.text(x, 5, name, ha="center", va="center", weight="bold", color=NAVY)
        if i:
            ax.plot([60, 40], [44, 29], lw=2.9, color=RUST, solid_capstyle="round")
            ax.plot(40, 29, marker="o", ms=3.4, color=RUST)
            ax.text(33, 36, r"$r$", color=RUST, ha="center", va="center", size=9.5)
        ax.plot(60, 44, marker="o", ms=3.6, color=GRAY)
    fig.add_artist(Line2D((.5, .5), (.07, .95), color=GRID, lw=.75))
    save(fig, folder, "junction")


def panels(ylabel, xlabel, shared=False):
    fig, ax = plt.subplots(1, 2, figsize=(WIDTH, 1.63), sharey=shared)
    fig.subplots_adjust(left=.175, right=.978, top=.718, bottom=.242, wspace=.17 if shared else .48)
    for a, title in zip(ax, ("Read B", "Read B and C")):
        a.grid(axis="y", lw=.58, color=GRID)
        a.set_axisbelow(True)
        a.set_title(title, pad=4.3, size=8.1)
        a.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    fig.text(.023, .48, ylabel, ha="center", va="center", rotation=90, size=7.8)
    fig.text(.56, .045, xlabel, ha="center", va="center", size=7.8)
    return fig, ax


def legend(fig, lines, labels):
    fig.legend(lines, labels, loc="upper center", bbox_to_anchor=(.506, 1.01), ncol=len(labels),
               handlelength=1.65, handletextpad=.38, columnspacing=1.13, borderpad=.18)


def convergence(traces, folder):
    fig, axes = panels("Score per pair", "Cutting iteration")
    for ax, keys, ymax in zip(axes, ("-B-", "-BC-"), (.06, .20)):
        rows = [t for t in traces if keys in t["id"]]
        t = [int(r["k"]) for r in rows]
        lo, hi = ([float(r[k]) for r in rows] for k in ("lower", "upper"))
        ax.fill_between(t, lo, hi, facecolor="#e7eff1")
        up, = ax.plot(t, hi, "s--", color=RUST, ms=3.8, mfc="white", clip_on=False)
        low, = ax.plot(t, lo, "o-", color=NAVY, ms=3.15, clip_on=False)
        ax.set_ylim(-.044*ymax, 1.054*ymax)
        ax.set_xlim(.88, t[-1]+.15)
        ax.set_xticks(t if len(t) < 6 else [1, 3, 5, 7, 10])
        ax.set_yticks(np.linspace(0, ymax, 4 if keys == "-B-" else 5))
    legend(fig, (up, low), ("Master upper bound", "Best lower bound"))
    save(fig, folder, "convergence")


def budget(series, folder):
    fig, axes = panels("Score per pair", "Budget per pair (CNY)", True)
    for ax, layout in zip(axes, ("B", "BC")):
        x, cont, robust, point = np.array(series[layout]).T
        opt, = ax.plot(np.r_[0, x], np.r_[0, cont], "-", color=NAVY, lw=1.12)
        integer, = ax.plot(x, robust, "o", color=NAVY, mfc="white", ms=5.1, mew=1.15, zorder=3)
        plug, = ax.plot(x, point, "D--", ms=2.8, mew=.6, color=RUST, lw=1.0, zorder=4)
        ax.set(ylim=(-.007, .172), xlim=(0, 16.45))
        ax.set_xticks([0, 3.6, 8, 15.6], ["0", "3.6", "8", "15.6"])
        ax.set_yticks([0, .04, .08, .12, .16])
    legend(fig, (opt, integer, plug), ("Optimum", "Robust, 48", "Point, 48"))
    save(fig, folder, "budget")
