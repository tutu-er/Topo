"""Produce vector figures and TeX values from checked records for both documents."""

import argparse
import csv
from itertools import combinations
import json
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
import numpy as np

from .screen import verify_screen
from .study import HERE, comparisons, full, inputs, probes, unpack, verify

INK = "#183650"
TEAL = "#006964"
CLAY = "#AE421C"
BLUE = "#355997"
GRID = "#D3DFE3"
mpl.rcParams.update(
    {
        "font.size": 8.0,
        "font.family": "DejaVu Sans",
        "pdf.fonttype": 42,
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.edgecolor": INK,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.6,
        "axes.labelpad": 2,
        "xtick.major.size": 2,
        "ytick.major.size": 2,
        "legend.frameon": False,
        "lines.linewidth": 1.55,
        "lines.markersize": 4.5,
        "legend.fontsize": 7.4,
        "axes.axisbelow": True,
        "grid.color": GRID,
        "grid.linewidth": 0.5,
        "savefig.pad_inches": 0.01,
        "axes.titlesize": 8.2,
    }
)


def finish(fig, paths, stem):
    fig.canvas.draw()
    for folder in paths:
        fig.savefig(
            folder / f"{stem}.pdf",
            metadata={
                "Creator": "scoregame",
                "CreationDate": None,
                "ModDate": None,
                "Title": stem,
            },
        )
    plt.close(fig)


def ratios(rows, key):
    return 100 * (np.asarray(rows[key]["high"], dtype=float) - 1)


def penalties(cmp, folders):
    fig, ax = plt.subplots(figsize=(3.5, 1.95))
    fig.subplots_adjust(left=0.15, bottom=0.205, top=0.82, right=0.972)
    for key, label, color, marker in [
        ("total", "Least total", BLUE, "s"),
        ("peak", "Least peak", CLAY, "^"),
        ("joint", "Joint", TEAL, "o"),
    ]:
        ax.plot(
            [1, 2, 3, 4],
            ratios(cmp, key),
            label=label,
            color=color,
            marker=marker,
            linestyle={"total": "--", "peak": "-.", "joint": "-"}[key],
            markeredgecolor="white",
            markeredgewidth=0.45,
        )
    ax.set(
        xlim=(0.88, 4.12),
        xticks=[1, 2, 3, 4],
        ylim=(-1.1, 26),
        yticks=[0, 5, 10, 15, 20, 25],
        ylabel="Excess cost (%)",
        xlabel="Number of largest charges counted, $k$",
    )
    ax.grid(axis="y")
    fig.legend(
        ncol=3,
        loc="upper center",
        columnspacing=1.55,
        handlelength=1.65,
        handletextpad=0.5,
        borderaxespad=0.25,
    )
    finish(fig, folders, "penalty")


def curves(records, cmp, folders):
    def points(name, rule, field):
        return np.array(
            [
                float(r[field])
                for r in records
                if r["case"] == name and r["rule"] == rule
            ]
        )

    fig, axes = plt.subplots(1, 3, figsize=(7.16, 1.89))
    fig.subplots_adjust(left=0.058, right=0.986, top=0.86, bottom=0.205, wspace=0.33)
    ax, mid, end = axes
    for key, label, mark, col in [
        ("ends", "Extremes", "s--", CLAY),
        ("joint", "Joint", "o-", TEAL),
    ]:
        ax.plot(
            [1, 2, 3, 4], ratios(cmp, key), mark, color=col, label=label, markersize=4
        )
    ax.set(
        xticks=range(1, 5),
        xlim=(0.8, 4.2),
        ylim=(-0.35, 9.8),
        yticks=[0, 3, 6, 9],
        xlabel="Rank $k$",
    )
    ax.grid(axis="y")
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.52, -0.022),
        ncol=2,
        handlelength=1.4,
        columnspacing=1,
        handletextpad=0.35,
        borderaxespad=0.1,
    )
    ax.set_title("(a) Excess cost (%) for (1, 1, 5, 6)", loc="center")
    lo, hi = [points("homes10", "joint", field)[:45] for field in ("lower", "upper")]
    step = np.arange(1, len(lo) + 1)
    mid.fill_between(step, lo, hi, color="#D8ECEA")
    mid.plot(step, hi, color=CLAY)
    mid.plot(step, lo, color=TEAL)
    mid.set(
        xticks=[1, 10, 20, 30, 40],
        xlim=(0.5, 45.5),
        ylim=(0.96, 1.16),
        yticks=[1, 1.05, 1.1, 1.15],
        xlabel="Iteration",
    )
    mid.set_title("(b) Ten homes, joint bounds")
    mid.grid(axis="y")
    mid.text(21.5, 1.123, "Upper", color=CLAY)
    mid.text(11, 1.003, "Lower", color=TEAL)
    for name, key, label, col, fmt in [
        ("homes10", "k3", r"Ten, $\beta_3$", BLUE, ":"),
        ("stress", "joint", "Four, joint", CLAY, "--"),
        ("homes10", "joint", "Ten, joint", TEAL, "-"),
    ]:
        gap = points(name, key, "gap")
        end.loglog(
            np.arange(1, len(gap) + 1), gap, fmt, color=col, label=label, lw=1.35
        )
        end.plot(len(gap), gap[-1], "o", c=col, ms=3.4)
    end.set(
        xlim=(1, 7500),
        ylim=(3e-9, 1.0),
        xticks=[1, 10, 100, 1000],
        yticks=[1, 0.01, 0.0001, 1e-6, 1e-8],
        xlabel="Iteration",
    )
    end.set_title("(c) Relative gap")
    end.xaxis.set_minor_locator(NullLocator())
    end.yaxis.set_minor_locator(NullLocator())
    end.legend(
        loc="lower left",
        bbox_to_anchor=(0.005, 0.005),
        fontsize=6.9,
        handlelength=1.5,
        handletextpad=0.4,
        borderaxespad=0,
        labelspacing=0.20,
    )
    end.grid(axis="y")
    finish(fig, folders, "curves")


def graph(data, folders):
    mat = full(data.joint.plan.gram) * float(data.joint.scale)
    ij = list(combinations(range(4), 2))
    weights = [-mat[i, j] for i, j in ij]
    fig, axs = plt.subplots(1, 2, figsize=(6.15, 2.22))
    fig.subplots_adjust(left=0.01, right=0.99, bottom=0.015, top=0.83, wspace=0.12)
    pts = np.array([[0, 1], [1.65, 1], [1.65, 0], [0, 0]])
    for ax, values, col, title in zip(
        axs,
        [weights, data.joint.plan.pairs],
        [TEAL, CLAY],
        [r"Probe energy  $-X_{ij}$", r"Adversary probability  $w_{ij}$"],
        strict=True,
    ):
        for (i, j), w in zip(ij, values, strict=True):
            if w < 5e-4:
                continue
            x, y = pts[[i, j]].T
            ax.plot(x, y, lw=0.6 + 3.2 * w / max(values), color=col, alpha=0.85)
            t = 0.29 if abs(i - j) == 2 else 0.5
            px, py = (1 - t) * pts[i] + t * pts[j]
            ax.text(
                px,
                py,
                f"{w:.3f}",
                ha="center",
                va="center",
                zorder=10,
                fontsize=8.6,
                bbox=dict(fc="white", ec="none", pad=1.2),
            )
        for i, (x, y) in enumerate(pts):
            ax.scatter(x, y, s=305, facecolor="white", edgecolor=INK, lw=1.1, zorder=5)
            ax.text(x, y, str(i + 1), ha="center", va="center", zorder=6, weight="bold")
        ax.set_title(title, fontsize=10)
        ax.set(xlim=(-0.19, 1.84), ylim=(-0.15, 1.15))
        ax.axis("off")
    finish(fig, folders, "graph")


def vector(x, digits=4):
    return ",".join(f"{float(y):.{digits}f}" for y in x)


def number_tex(datasets, ref, screen):
    items = {}
    for name, tag in [("homes6", "Six"), ("homes10", "Ten"), ("stress", "Four")]:
        data = datasets[name]
        p = comparisons(data)
        z = data.joint
        items[tag + "Prices"] = vector(data.c)
        items[tag + "Beta"] = vector(data.high, 5)
        items[tag + "Steps"] = vector([v.plan.steps for v in data.ranks], 0)
        items[tag + "TotalSteps"] = str(
            z.plan.steps + sum(r.plan.steps for r in data.ranks)
        )
        items[tag + "ScreenSteps"] = str(screen[name]["steps"])
        for k, word in [(2, "Two"), (3, "Three")]:
            key = f"probe{k}"
            if key in screen[name]["runs"]:
                items[tag + "Test" + word] = str(
                    screen[name]["runs"][key]["plan"]["steps"]
                )
        items[tag + "MainSteps"] = str(z.plan.steps)
        items[tag + "SingleSteps"] = str(ref[name]["reference"]["single"]["steps"])
        items[tag + "Costs"] = vector(z.charge, 5)
        items[tag + "Scores"] = vector(p["joint"]["high"], 5)
        items[tag + "EndScores"] = vector(p["ends"]["high"], 5)
        items[tag + "Dual"] = vector(z.plan.price, 5)
        items[tag + "Pairs"] = vector(z.plan.pairs, 5)
        items[tag + "TuneX"] = f"{float(p['tuned']['x']):.6f}"
        for key, row in p.items():
            items[tag + key.capitalize()] = f"{float(row['hi']):.5f}"
        u = probes(z.plan.gram * float(z.scale))
        items[tag + "Matrix"] = r"\\".join(
            " & ".join(f"{x:.5f}" if x else "0" for x in row) for row in u
        )
    rows = []
    for k, (a, b) in enumerate(
        zip(datasets["homes10"].ranks, datasets["stress"].ranks, strict=True), 1
    ):
        rows.append(
            f"{k} & {float(a.upper):.5f} & {a.plan.steps} & "
            f"{float(b.upper):.5f} & {b.plan.steps}"
        )
    items["RankRows"] = r"\\ ".join(rows)
    return "% Generated by scoregame.paper\n" + "".join(
        rf"\newcommand{{\{k}}}{{{v}}}" + "\n" for k, v in items.items()
    )


def paper(src, dest):
    verify(src)
    raw = json.loads((src / "witnesses.json").read_text(encoding="utf8"))
    datasets = {name: unpack(c, raw[name]["cert"]) for name, c in inputs()}
    with (src / "trace.csv").open(encoding="utf8") as f:
        trace = list(csv.DictReader(f))
    folders = [dest / "report" / "figures", dest / "notes" / "figures"]
    tex = number_tex(datasets, raw, verify_screen(src / "screen.json"))
    for folder in folders:
        folder.mkdir(parents=True, exist_ok=True)
        (folder.parent / "numbers.tex").write_text(tex, encoding="utf8", newline="\n")
    penalties(comparisons(datasets["homes10"]), folders)
    curves(trace, comparisons(datasets["stress"]), folders)
    graph(datasets["homes10"], folders[1:])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("src", type=Path)
    parser.add_argument("--dest", type=Path, default=HERE)
    args = parser.parse_args()
    paper(args.src, args.dest)
