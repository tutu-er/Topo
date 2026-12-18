"""Typeset inputs and vector plots for the English and Chinese documents."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from math import sqrt
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import patches
from matplotlib.font_manager import fontManager
import numpy as np

from .overlap_study import audit
from .paper import DIM, GRID, HERE, INK, RUST, SEA, STYLE, feeder, save

PALE = "#EDF5F5"
LIGHT = "#FAEDE5"
SLATE = "#52697D"
DARK = "#203E5D"
NAMES = {
    "balanced": ("Zero net", "全程平衡"),
    "mixed": ("With solos", "平衡加单户"),
    "separate": ("Joint balanced", "共同轮平衡"),
    "equal": ("Simple split", "直接均分"),
    "fair": ("Best equal", "最优等能量"),
    "optimum": ("Optimal", "最优设计"),
}


def cells(data, section, zh, m):
    """Show signed first-window commands with the original column order."""
    kw = np.array(data["cases"][str(m)]["plans"]["optimum"]) * 3
    if m == 2:
        headers = ["仅 A", "共同", "仅 C"] if zh else ["A only", "Together", "C only"]
        names = ["A", "C", "净变化" if zh else "Net"]
        entries = np.column_stack([kw, kw.sum(1)]).T
        off = {(0, 2), (1, 0)}
        fname, height = "calendar", 1.23
    else:
        for j in [2, 4, 6]:
            np.testing.assert_array_equal(kw[j], kw[j + 1])
        require_idle = kw[8:]
        assert not require_idle.any()
        headers = ["1", "2", "3–4", "5–6", "7–8"]
        names = ["1", "2", "3", "4"]
        entries = kw[[0, 1, 2, 4, 6]].T
        off = {(0, 0), (1, 0), (3, 0), (2, 2), (2, 3), (2, 4)}
        fname, height = "calendar4", 1.42
    fig, ax = plt.subplots(figsize=(3.45, height))
    fig.subplots_adjust(0, 0, 1, 1)
    ax.set_axis_off()
    nrow, ncol = entries.shape
    ax.set(xlim=(-0.75, ncol), ylim=(nrow + 0.02, -0.83))
    title = ("调节户" if m == 4 else "功率") if zh else ("Home" if m == 4 else "kW")
    ax.text(-0.41, -0.42, title, ha="center", va="center", fontsize=7.2, color=DIM)
    for j, label in enumerate(headers):
        ax.text(
            j + 0.5,
            -0.42,
            label,
            ha="center",
            va="center",
            fontsize=8,
            fontweight="bold" if j == 1 else "normal",
            color=INK,
        )
    for i, name in enumerate(names):
        ax.text(
            -0.4,
            i + 0.48,
            name,
            fontsize=8.2,
            ha="center",
            va="center",
            fontweight="bold",
        )
        for j, val in enumerate(entries[i]):
            fill = "#F4F6F8"
            color = DIM
            if (i, j) in off:
                fill = "#E3E8EC"
                label = "×"
            elif abs(val) < 1e-8:
                label = "0"
            else:
                label = (f"{val:+.2f}" if m == 2 else f"{val:+.3f}").replace("-", "−")
                fill, color = (PALE, SEA) if val > 0 else (LIGHT, RUST)
            ax.add_patch(
                patches.Rectangle(
                    (j + 0.015, i + 0.03), 0.97, 0.94, facecolor=fill, edgecolor="none"
                )
            )
            ax.text(
                j + 0.5,
                i + 0.46,
                label,
                color=color,
                ha="center",
                va="center",
                fontsize=8.6 if m == 2 else 7.1,
                fontweight="bold" if abs(val) > 0 else "normal",
            )
    ax.add_patch(
        patches.Rectangle(
            (1.015, 0.03), 0.97, nrow - 0.06, fill=False, edgecolor=INK, lw=0.8
        )
    )
    save(fig, fname, section)


def profile(n):
    # Analytic curve with markers from independently checked runs.
    t = np.linspace(1 / sqrt(n), 2 / (n * (1 + sqrt(1 + 4 / n))), 501)
    z = 1 / ((1 + t) * (1 + n * t**3) + n - 1 / n)
    return (1 + t) * (1 - n * t**2) ** 2 * z / (n * t), z


def price_plot(data, section, zh):
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(6.1, 2.24))
    fig.subplots_adjust(0.086, 0.20, 0.985, 0.85, wspace=0.31)
    record = data["proofs"]["homes6"]
    q0 = float(Q(record["q"]))
    t0 = float(Q(record["price"]))
    g, z = profile(1)
    D = np.linspace(0, 0.5, 200)
    for j, t in enumerate((0.65, t0, 0.83, 0.92)):
        u = (1 + D * t * t / (1 - t * t)) / (1 + t) ** 2
        ax.plot(
            D,
            u,
            lw=1.2 if j == 1 else 0.8,
            color=RUST if j == 1 else "#9DAFBC",
            label=("支撑直线" if zh else "Support") if j == 1 else None,
        )
    ax.plot(g, z, lw=2, color=SEA, label="最优值" if zh else "Optimum")
    ax.plot(q0, float(Q(record["lower"])), "o", mec="white", ms=6, color=RUST)
    ax.set(xlim=(0, 0.5), ylim=(0.235, 0.545), xlabel=r"$q$", ylabel=r"$\Psi_2(q)$")
    ax.set_title("比较上界与最优值相切" if zh else "A supporting bound", fontsize=10)
    ax.legend(loc="lower right", frameon=False, fontsize=8)
    b = 2 / (1 + sqrt(5))
    bx.plot(np.linspace(b, 1, len(g)), g[::-1], color=SEA, lw=2)
    bx.axhline(q0, color=DIM, lw=1, ls="--")
    bx.vlines(t0, 0, q0, color=RUST, linestyle=":", linewidth=1.2)
    bx.plot(t0, q0, "o", mec="white", color=RUST, ms=6)
    bx.text(0.745, q0 + 0.03, "$t=0.7140$", fontsize=8, color=RUST)
    bx.set(xlim=(0.60, 1.01), ylim=(0, 0.55), xlabel="$t$", ylabel=r"$Q(t)$")
    bx.set_title(
        "二分找到对应的比较参数" if zh else "Invert a decreasing function", fontsize=10
    )
    for a in (ax, bx):
        a.grid(axis="y", linewidth=0.45, color=GRID)
        a.set_axisbelow(True)
    save(fig, "support", section)


def results_plot(data, section, zh):
    fig, (a, b, c) = plt.subplots(
        1, 3, figsize=(7.05, 2.15), gridspec_kw={"width_ratios": [1, 1, 1.19]}
    )
    fig.subplots_adjust(left=0.072, bottom=0.245, top=0.85, right=0.985, wspace=0.32)
    for ax, m in ((a, 2), (b, 4)):
        n = m - 1
        q, z = profile(n)
        r = m * q
        chord = (m + 2 * r / sqrt(n)) / (m + 2 / sqrt(n))
        ax.plot([0, 1], [0, 1], color=SLATE, lw=1.05, ls=(0, (1.5, 2)))
        ax.fill_between(r, chord, m * z, color="#EAF4F4")
        ax.plot(r, chord, color=RUST, lw=1.15, ls="--")
        ax.plot(r, m * z, color=SEA, lw=1.6)
        for d in data["tables"]["game"]:
            if d["m"] == m and d["relative"] <= 1:
                ishome = d["case"].startswith("homes")
                ax.plot(
                    d["relative"],
                    m * d["lower"],
                    marker="D" if ishome else "o",
                    ms=5.3 if ishome else 3.3,
                    mec="white",
                    mew=0.55,
                    color=INK if ishome else SEA,
                    clip_on=False,
                    zorder=5,
                )
        ax.set(
            xlim=(0, 1),
            ylim=(0, 1.055),
            xticks=[0, 0.25, 0.5, 0.75, 1],
            xticklabels=["0", ".25", ".5", ".75", "1"],
            yticks=[0, 0.25, 0.5, 0.75, 1],
            xlabel=("共同调节预算 " if zh else "Overlap  ") + r"$mq$",
        )
        ax.set_title(
            ("可调户数 " if zh else "Players  ") + rf"$m={m}$", fontsize=8.6, color=INK
        )
        if m == 2:
            ax.set_ylabel(
                "归一化最坏距离平方" if zh else r"Scaled value  $m\Psi_m$", fontsize=8.1
            )
            ax.set_yticklabels(["0", ".25", ".5", ".75", "1"])
        else:
            ax.set_yticklabels([])
    c.set_yscale("log")
    c.set(
        xlim=(0, 36),
        ylim=(1e-11, 2.6),
        xticks=[0, 10, 20, 30],
        yticks=[1, 1e-3, 1e-6, 1e-9],
        xlabel="二分次数" if zh else "Bisections",
    )
    c.set_title(
        ("上下界差 " if zh else "Bracket width  ") + r"$m(B_+-B_-)$",
        fontsize=8.6,
        color=INK,
    )
    for row in data["tables"]["game"]:
        if not row["iterations"]:
            continue
        seq = [s for s in data["tables"]["trace"] if s["case"] == row["case"]]
        err = [r["gap"] * row["m"] for r in seq]
        c.plot(range(1, len(seq) + 1), err, color="#A8B9C5", lw=0.5)
    for m, col, ls in [(2, SEA, "-"), (4, RUST, "--")]:
        seq = [s for s in data["tables"]["trace"] if s["case"] == f"homes{2 * m + 2}"]
        c.plot(
            [s["iteration"] for s in seq],
            [s["gap"] * m for s in seq],
            color=col,
            lw=1.25,
            ls=ls,
            label=rf"$m={m}$",
        )
    c.axhline(1e-10, ls=":", color=INK, lw=1)
    c.text(1.8, 1.8e-10, r"$10^{-10}$", fontsize=7, color=INK)
    for label in c.get_yticklabels():
        label.set_fontfamily("DejaVu Sans")
    c.legend(loc="upper right", frameon=False, fontsize=7.3, handlelength=1.8)
    for ax in (a, b, c):
        ax.set_axisbelow(True)
        ax.tick_params(labelsize=7)
        ax.grid(axis="y", color=GRID, lw=0.42)
    save(fig, "envelope", section)


def macros(data):
    out = {}
    g = data["tables"]["game"]
    it = [r["iterations"] for r in g if r["iterations"]]
    out.update(
        NGame=str(len(g) - 2),
        Interior=str(len(it) - 2),
        MinIter=str(min(it)),
        MaxIter=str(max(it)),
        MinCP=str(min(r["conic_steps"] for r in g)),
        MaxCP=str(max(r["conic_steps"] for r in g)),
    )
    for m, prefix in ((2, "Six"), (4, "Ten")):
        card = data["cases"][str(m)]
        rec = data["proofs"]["homes" + str(2 * m + 2)]
        scores = card["scores"]

        def num(k, v, n=5):
            out[prefix + k] = f"{float(v):.{n}f}"

        num("Slack", card["history"]["min_slack"], 3)
        num("Q", Q(card["q"]), 6)
        num("T", Q(rec["price"]), 6)
        for k, v in rec["point"].items():
            num(k.upper() if k != "z" else "Phi", Q(v), 5 if k == "z" else 6)
        for k, target in (
            ("Equal", "equal"),
            ("Restricted", "mixed" if m == 2 else "separate"),
        ):
            num(k, scores[target]["phi"])
            num(
                k + "Gain",
                100 * (scores["optimum"]["phi"] / scores[target]["phi"] - 1),
                2,
            )
        if m == 4:
            num("Fair", scores["fair"]["phi"], 6)
            num("FairY", sum(card["plans"]["fair"][1][j] for j in (0, 1, 3)) ** 2, 6)
            num(
                "FairGain",
                100 * (scores["optimum"]["phi"] / scores["fair"]["phi"] - 1),
                4,
            )
            num("Exact", scores["optimum"]["phi"], 6)
        num("Joint", 3 * np.max(np.abs(np.array(card["plans"]["optimum"])[1])), 3)
        normal = {
            r["plan"]: r
            for r in data["tables"]["errors"]
            if r["m"] == m and r["sigma"] == 0.00050
        }
        half = {
            r["plan"]: r
            for r in data["tables"]["errors"]
            if r["m"] == m and r["sigma"] == 0.00025
        }
        out[prefix + "Fewer"] = (
            f"{normal['equal']['wrong'] - normal['optimum']['wrong']:,}"
        )
        for lang in (0, 1):
            rows = []
            for k, s in scores.items():
                v = normal[k]
                assert not v["ties"] and not half[k]["ties"]
                fields = [
                    NAMES[k][lang],
                    f"{100 * s['budget']:.1f}",
                    f"{s['phi']:.5f}",
                    f"{v['wrong']:,}",
                    f"{100 * v['rate']:.2f}",
                    f"{half[k]['wrong']:,}",
                ]
                rows.append(" & ".join(fields) + r"\\")
            out[prefix + "Rows" + ("Zh" if lang else "En")] = "%\n" + "\n".join(rows)
    return "% From cutprobe.overlap_paper and a verified overlap archive.\n" + "".join(
        rf"\newcommand{{\{k}}}{{{v}}}" + "\n" for k, v in out.items()
    )


def main():
    cmd = ArgumentParser(description=__doc__)
    cmd.add_argument("folder", type=Path)
    args = cmd.parse_args()
    data = audit(args.folder)
    text = macros(data)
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
            cells(data, name, zh, 2)
            cells(data, name, zh, 4)
            results_plot(data, name, zh)
            if name == "notes":
                feeder(name, zh)
                price_plot(data, name, zh)
        p = HERE / name / "overlapdata.tex"
        if not p.exists() or p.read_text(encoding="utf8") != text:
            p.write_text(text, encoding="utf8", newline="\n")
        print("Generated", name, "figures and tables", font if zh else "English")


if __name__ == "__main__":
    main()
