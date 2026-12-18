"""Create the tables and vector figures from a checked subset-game archive."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager
import numpy as np
from threadpoolctl import threadpool_limits

from .paper import DIM, GRID, HERE, INK, RUST, SEA, STYLE, feeder, save
from .range_study import audit
from .rangegame import premium
from .study import csv_text


CASES = {
    "homes6": ("Six homes", "六户"),
    "homes10": ("Ten homes", "十户"),
    "two": ("1, 16",) * 2,
    "triple": ("1, 1, 4",) * 2,
    "flat": ("1, 1, 1, 1",) * 2,
    "below": ("1, 1, 1, 4",) * 2,
    "boundary": ("1, 1, 1, 5",) * 2,
    "above": ("1, 1, 1, 6",) * 2,
    "premium": ("1, 1, 1, 16",) * 2,
    "costly": ("1, 1, 1, 120",) * 2,
    "mixed": ("1, 2, 3, 16",) * 2,
    "split": ("1, 1, 16, 16",) * 2,
    "powers": ("Powers (6)", "等比（6）"),
    "uneven": ("Uneven (8)", "混合（8）"),
    "large": ("Nine 1s, 70", "九个 1 和 70"),
}
SELECTED = (
    "homes6",
    "homes10",
    "boundary",
    "premium",
    "costly",
    "mixed",
    "split",
    "powers",
    "uneven",
    "large",
)
PLUM = "#6B5489"


def canvas(w, h):
    fig = plt.figure(figsize=(w, h))
    a = fig.add_axes([0, 0, 1, 1])
    a.set(xlim=(0, w * 72), ylim=(0, h * 72))
    a.axis("off")
    return fig, a


def label(a, x, y, t, **kw):
    a.text(x, y, t, ha="center", va="center", zorder=5, **kw)


def path(section, zh):
    fig, a = canvas(3.46, 1.03)
    label(a, 37, 66, "增益" if zh else "Gain", fontsize=7.7, color=DIM)
    label(
        a,
        140,
        66,
        "两种解释的差值" if zh else "Difference between fits",
        fontsize=7.7,
        color=DIM,
    )
    label(a, 230, 66, "能量" if zh else "Energy", fontsize=7.7, color=DIM)
    a.plot([2, 247], [57, 57], color=GRID, lw=0.7)
    xs = [82, 121, 160, 199]
    for j, (txt, nums, energy, col) in enumerate(
        [
            ("共享" if zh else "Common", ["0", "0", "0", "1"], "1", RUST),
            ("独立" if zh else "Individual", ["0", "1/3", "2/3", "1"], "1/3", SEA),
        ]
    ):
        y = 42 - j * 28
        label(a, 37, y, txt, color=col, fontweight="bold", fontsize=8.1)
        label(a, 230, y, energy, color=col, fontweight="bold", fontsize=8.6)
        for k, (x1, x2) in enumerate(zip(xs, xs[1:])):
            active = nums[k] != nums[k + 1]
            a.plot(
                [x1, x2],
                [y, y],
                lw=1.65 if active else 0.96,
                color=col if active else GRID,
            )
        for x, v in zip(xs, nums, strict=True):
            a.scatter(x, y, s=353, edgecolor=col, facecolor="white", lw=0.85, zorder=2)
            label(a, x, y, v, color=INK, fontsize=7.7)
    save(fig, "ramp", section)


def graphs(section, zh):
    fig, a = canvas(3.46, 1.53)
    a.plot([124.5, 124.5], [5, 108], lw=0.65, color=GRID)
    for j in (0, 1):
        cx = 62.5 + 124 * j
        title = (("实际探测", "最坏对手") if zh else ("Probe design", "Adversary"))[j]
        label(a, cx, 103, title, fontweight="bold", fontsize=8.4)
        xy = np.array([[cx, 84], [cx - 47, 15], [cx + 47, 15], [cx, 40]])
        for i, k in combinations(range(4), 2):
            outer = k < 3
            if j and outer:
                continue
            a.plot(
                *xy[[i, k]].T,
                color=SEA if outer else RUST,
                lw=2.25 if outer else 1.25,
                ls="--" if j else "-",
            )
        for k, (x, y) in enumerate(xy):
            a.scatter(
                x,
                y,
                s=222,
                edgecolor=RUST if k == 3 else INK,
                facecolor="#FDEEE6" if k == 3 else "white",
                lw=0.85,
                zorder=3,
            )
            label(a, x, y, str(k + 1), color=INK, fontweight="bold", fontsize=8.1)
        label(a, cx + 10.85, 52.5, "1/3" if j else "3/7", fontsize=8.2, color=RUST)
        if not j:
            label(
                a,
                cx,
                15,
                "6/7",
                color=SEA,
                fontsize=8.2,
                bbox=dict(facecolor="white", lw=0, pad=1.8),
            )
    save(fig, "opponents", section)


def style(a, title):
    a.grid(axis="y", color=GRID, lw=0.45)
    a.set_axisbelow(True)
    a.tick_params(labelsize=7.1, pad=2)
    a.set_title(title, fontsize=8.1, fontweight="bold", loc="left", pad=7)


def width_plot(a, rows, zh):
    style(a, "保证距离为 1 的代价" if zh else "(a) Cost of unit separation")
    x = np.unique(np.r_[np.linspace(0, 0.68, 130), 1 / 3, 1 / 2])
    y = [premium(4, 16, z) for z in x]
    a.axvline(1 / 3, color=DIM, ls=":", lw=0.9)
    a.plot(x, [t.equal_cost for t in y], c=RUST, lw=1.6, ls=(0, (3, 1.6)))
    a.plot(x, [t.cost for t in y], c=SEA, lw=1.65)
    pts = [(float(Q(t["width"])), t["box"]) for t in rows if Q(t["width"]) < 1]
    a.plot(
        *zip(*pts, strict=True),
        ls="none",
        marker="o",
        ms=4,
        markeredgewidth=0.9,
        mec=INK,
        mfc="white",
    )
    a.set(xlim=(-0.015, 0.68), ylim=(18.5, 30.5), yticks=[19, 23, 27, 30])
    a.set_xticks([0, 1 / 6, 1 / 3, 1 / 2, 2 / 3], ["0", "1/6", "1/3", "1/2", "2/3"])
    a.set_xlabel(("区间宽度" if zh else "Gain width") + r"  $\delta$", labelpad=2)
    a.text(
        0.65,
        29.05,
        "等能量" if zh else "Equal energy",
        color=RUST,
        ha="right",
        fontsize=7.3,
    )
    a.text(
        0.656, 25.55, "最优" if zh else "Optimal", color=SEA, ha="right", fontsize=7.3
    )
    a.annotate(
        "两者重合" if zh else "Both",
        (0.136, 22.2),
        (0.232, 20.6),
        ha="center",
        va="center",
        fontsize=7.1,
        color=INK,
        arrowprops=dict(arrowstyle="-", color=DIM, lw=0.65, shrinkB=2),
    )


def convergence(a, trace, zh):
    style(a, "四人混合成本的上下界" if zh else "(b) Bounds for (1, 2, 3, 16)")
    pts = [t for t in trace if t["case"] == "mixed" and t["start"] == "price"]
    x = [t["step"] for t in pts]
    lo, hi = ([t[k] for t in pts] for k in ("lower", "upper"))
    a.fill_between(x, lo, hi, color="#DFECEF")
    a.plot(x, hi, c=RUST, lw=1.45, marker="o", ms=2.6, markevery=2)
    a.plot(x, lo, c=SEA, lw=1.5, ls="--")
    a.set(
        xlim=(0.7, 15),
        ylim=(32.28, 33.68),
        yticks=[32.5, 33, 33.5],
        xticks=[1, 5, 10, 15],
    )
    a.set_xlabel("迭代次数" if zh else "Iteration", labelpad=2)
    a.text(
        5.8, 33.1, "可行代价上界" if zh else "Feasible cost", fontsize=7.4, color=RUST
    )
    a.text(6.5, 32.36, "对偶下界" if zh else "Lower bound", fontsize=7.4, color=SEA)


def gaps(a, trace, zh):
    style(a, "相对间隙" if zh else "(c) Relative gap")
    for j, (key, col, ls, m) in enumerate(
        [("mixed", SEA, "-", 4), ("powers", RUST, "--", 6), ("uneven", PLUM, "-.", 8)]
    ):
        pts = [t for t in trace if t["case"] == key and t["start"] == "price"]
        x, y = [t["step"] for t in pts], [t["gap"] for t in pts]
        a.loglog(x, y, c=col, lw=1.36, ls=ls, label=f"$m={m}$")
        a.plot(x[-1], y[-1], marker="o", ms=3, c=col)
    a.axhline(1e-6, color=DIM, lw=0.65, ls=":")
    a.set(
        xlim=(1, 2400),
        ylim=(4e-7, 0.16),
        yticks=[1e-6, 1e-4, 1e-2],
        xticks=[1, 10, 100, 1000],
    )
    a.set_xlabel("迭代次数" if zh else "Iteration", labelpad=2)
    for tick in a.get_yticklabels() + a.get_xticklabels():
        tick.set_fontfamily("DejaVu Sans")
    a.legend(
        fontsize=6.8,
        loc="upper right",
        bbox_to_anchor=(1.04, 1.065),
        frameon=True,
        edgecolor="none",
        facecolor="white",
        framealpha=1,
        labelspacing=0.15,
        handletextpad=0.38,
        handlelength=1.9,
    )


def summary(section, zh, tables):
    is_notes = section == "notes"
    fig, axes = plt.subplots(
        1, 2 if is_notes else 3, figsize=(7.08, 2.25 if is_notes else 1.87)
    )
    if is_notes:
        fig.subplots_adjust(0.07, 0.2, 0.985, 0.86, wspace=0.23)
    else:
        fig.subplots_adjust(0.053, 0.23, 0.989, 0.85, wspace=0.31)
        width_plot(axes[0], tables["widths"], zh)
    convergence(axes[-2], tables["trace"], zh)
    gaps(axes[-1], tables["trace"], zh)
    save(fig, "rangeplot", section)
    if is_notes:
        fig, ax = plt.subplots(figsize=(3.65, 1.9))
        fig.subplots_adjust(0.1, 0.22, 0.964, 0.84)
        width_plot(ax, tables["widths"], zh)
        ax.set_title("", loc="left")
        save(fig, "width", section)


def macros(tables):
    runs = {(r["case"], r["start"]): r for r in tables["wide"]}
    out = {}
    for z in (0, 1):
        rows = []
        for key in CASES if z else SELECTED:
            cold = runs[key, "uniform"]
            sol = runs[key, "price"]
            fields = [
                CASES[key][z],
                f"{sol['equal']:.3f}",
                f"{sol['upper']:.4f}",
                f"{sol['sdp']:.4f}",
                str(cold["steps"]),
                str(sol["steps"]),
            ]
            rows.append(" & ".join(fields) + r"\\")
        out["RangeRows" + ("Zh" if z else "En")] = "%\n" + "\n".join(rows)
    for tag, key in (("Six", "homes6"), ("Ten", "homes10")):
        for label, col in (("Load", "noon_kw"), ("Price", "cost")):
            out[tag + label] = ", ".join(
                f"{t[col]:.3f}" for t in tables["inputs"] if t["case"] == key
            )
    for key, name in (("uniform", "Cold"), ("price", "Warm")):
        its = [t["steps"] for t in tables["wide"] if t["start"] == key]
        out[name + "One"] = str(its.count(1))
        out[name + "Total"] = f"{sum(its):,}"
        out[name + "Max"] = f"{max(its):,}"
    out["Refits"] = f"{sum(t['count'] or 0 for t in tables['wide']):,}"
    return (
        "% From cutprobe.range_paper. Regenerate with the checked study.\n"
        + "".join(rf"\newcommand{{\{k}}}{{{v}}}" + "\n" for k, v in out.items())
    )


def main():
    cmd = ArgumentParser(description=__doc__)
    cmd.add_argument("folder", type=Path)
    args = cmd.parse_args()
    _, tables = audit(args.folder)
    for key in ("wide", "inputs", "pairs", "widths"):
        if (HERE / "results" / ("range_" + key + ".csv")).read_text(
            encoding="utf8"
        ) != csv_text(tables[key]):
            raise ArithmeticError("Unexpected paper input " + key)
    text = macros(tables)
    fonts = {f.name for f in fontManager.ttflist}
    font = next(
        (
            s
            for s in ("DengXian", "Noto Sans CJK SC", "Source Han Sans CN", "SimHei")
            if s in fonts
        ),
        None,
    )
    for name in ("report", "notes"):
        zh = name == "notes" and font is not None
        with plt.rc_context(STYLE):
            if zh:
                plt.rcParams["font.family"] = [font, "DejaVu Sans"]
            path(name, zh)
            graphs(name, zh)
            summary(name, zh, tables)
            if name == "notes":
                feeder(name, zh)
        p = HERE / name / "rangedata.tex"
        if not p.exists() or p.read_text(encoding="utf8") != text:
            p.write_text(text, encoding="utf8", newline="\n")
        print("Generated", name, "figures and tables", font if zh else "English")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
