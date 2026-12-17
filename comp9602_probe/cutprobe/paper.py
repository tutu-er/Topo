"""Build all vector artwork and computed values from a checked run."""

from argparse import ArgumentParser
from io import BytesIO
import csv
from pathlib import Path
from math import sqrt

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch
from matplotlib.ticker import FixedLocator
import numpy as np
from .study import audit


HERE = Path(__file__).resolve().parent
INK, SEA, RUST, DIM, GRID = "#19364B", "#006D6A", "#AF491D", "#486579", "#C5D1D8"
STYLE = {
    "font.family": "DejaVu Sans",
    "font.size": 8,
    "text.color": INK,
    "axes.labelcolor": INK,
    "axes.edgecolor": DIM,
    "axes.linewidth": 0.6,
    "xtick.color": INK,
    "ytick.color": INK,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "mathtext.fontset": "dejavusans",
    "pdf.fonttype": 42,
    "pdf.compression": 7,
}


ZH = {
    "Feeder": "物理接线",
    "source": "电源",
    "possible shared line": "待查的共用线",
    "Allowed transfers": "允许的同步转移",
    "optional link": "可新增的通道",
    "1    Allowed transfers": "1    最优调节方案",
    "2    Effective capacities": "2    消去主干后的等效图",
    "Solo shares": "单户份额",
    "Edge labels count one end of each transfer": "横线上标注每次转移的单端份额",
    "Four controls": "四户链的上下界",
    "Path graphs": "链式方案的上下界差",
    "LP round": "线性规划轮次",
    "lower": "下界",
    "upper": "上界",
    "Guaranteed squared distance": "最坏平方距离",
    "Mean AC error (%)": "平均交流回放错误率（%）",
    "Fit": "拟合点",
    "Opt.": "链式",
    "Equal": "均分",
    "Ring": "环式",
    "wide interval": "宽区间极限",
    r"Trunk interval width (m$\Omega$)": r"主干电阻区间宽度（m$\Omega$）",
}


def emit(fig, name, both=True):
    from matplotlib.font_manager import fontManager
    from matplotlib.text import Text

    installed = {font.name for font in fontManager.ttflist}
    zh = next(
        (
            n
            for n in ("DengXian", "Noto Sans CJK SC", "Source Han Sans CN", "SimHei")
            if n in installed
        ),
        None,
    )
    for part in ["report", "notes"] if both else ["notes"]:
        if part == "notes" and zh:
            for obj in fig.findobj(match=Text):
                if obj.get_text() in ZH:
                    obj.set_text(ZH[obj.get_text()])
                    obj.set_fontfamily(zh)
            if name == "replay":
                fig.axes[1].set_xticks(
                    range(4), ["拟合点", "链式", "均分", "环式"], fontname=zh
                )
        buf = BytesIO()
        fig.savefig(
            buf,
            format="pdf",
            metadata={"CreationDate": None, "ModDate": None},
            facecolor="white",
        )
        folder = HERE / part / "figures"
        folder.mkdir(exist_ok=True, parents=True)
        (folder / (name + ".pdf")).write_bytes(buf.getvalue())
    plt.close(fig)


def line(ax, x, y, color=INK, width=1.25, style="-"):
    ax.plot(
        x,
        y,
        color=color,
        linewidth=width,
        linestyle=style,
        zorder=1,
        solid_capstyle="round",
    )


def node(ax, x, y, text, c=INK, square=False, r=0.31, fs=8):
    patch = (
        FancyBboxPatch(
            (x - r, y - r),
            2 * r,
            2 * r,
            boxstyle="round,pad=0,rounding_size=0.07",
            facecolor=c,
            edgecolor="white",
            lw=0.6,
        )
        if square
        else Circle((x, y), r, facecolor=c, edgecolor="white", lw=0.6)
    )
    patch.set_zorder(3)
    ax.add_patch(patch)
    ax.text(
        x,
        y,
        text,
        color="white",
        fontsize=fs,
        ha="center",
        va="center",
        weight="bold",
        zorder=4,
    )


def feeder():
    fig = plt.figure(figsize=(3.44, 1.88))
    a = fig.add_axes((0, 0, 1, 1))
    a.set(xlim=(0, 12), ylim=(0, 6.56), aspect="equal")
    a.axis("off")
    a.text(0.06, 6.02, "Feeder", weight="bold", fontsize=8.6)
    a.text(0.06, 5.42, "source", ha="left", va="center")
    a.scatter([1.72], [5.42], s=20, color=INK)
    line(a, [1.72, 10.95], [5.42] * 2)
    a.text(2.36, 5.68, r"$\tau$", fontsize=9)
    a.text(4.32, 5.86, "possible shared line", color=RUST, fontsize=7.7)
    line(a, [4.08, 4.08], [5.42, 4.30], RUST, 2.5)
    a.text(4.34, 4.72, r"$r$", color=RUST, fontsize=8.5)
    a.scatter([4.08, 8.77], [5.42, 5.42], s=9, color=INK, zorder=3)
    line(a, [1.86, 6.31], [4.30, 4.30])
    for i, x in enumerate([1.86, 4.08, 6.31, 8.77, 10.95]):
        line(a, [x, x], [4.30 if i < 3 else 5.42, 3.43])
        node(
            a,
            x,
            3.43,
            "B" if i == 0 else str(i),
            SEA if i == 0 else INK,
            square=i == 0,
            r=0.34,
        )
    line(a, [0.05, 11.95], [2.75] * 2, GRID, 0.6)
    a.text(0.06, 2.12, "Allowed transfers", weight="bold", fontsize=8.6)
    a.text(7.14, 2.12, "optional link", color=RUST, fontsize=7.7)
    xs = np.linspace(1.0, 11.0, 4)
    line(a, xs, [1.41] * 4, SEA, 1.8)
    line(a, [1.0, 1.0, 11.0, 11.0], [1.41, 0.25, 0.25, 1.41], RUST, 1.1, (0, (3, 2)))
    for k, x in enumerate(xs):
        node(a, x, 1.41, str(k + 1), r=0.34)
    emit(fig, "feeder")


def graph():
    q = 1 / sqrt(8)
    P = 1 / (0.5 + 2 * q + 4 * q * q)
    p = P * np.array([q, 0.5 - q, 0.5 - q, q])
    w = P * np.array([q * q, q - 0.25, q * q])
    virtual = np.outer(p, p) / P
    fig = plt.figure(figsize=(6.08, 1.70))
    a = fig.add_axes((0, 0, 1, 1))
    a.set(xlim=(0, 20), ylim=(0, 5.59), aspect="equal")
    a.axis("off")
    for x, tag in [
        (0.15, "1    Allowed transfers"),
        (10.53, "2    Effective capacities"),
    ]:
        a.text(x, 5.01, tag, weight="bold", fontsize=9.7)
    for left in (0.4, 10.85):
        xy = np.linspace(left + 0.4, left + 8.28, 4)
        line(a, xy, [2.24] * 4, SEA, 1.9)
        for j, x in enumerate(xy):
            node(a, x, 2.24, str(j + 1), r=0.36, fs=9)
        if left < 2:
            for j, x in enumerate(xy):
                a.text(
                    x,
                    3.43,
                    f"{p[j]:.4f}",
                    ha="center",
                    color=INK,
                    fontsize=8.4,
                )
                line(a, [x, x], [3.20, 2.60], DIM, 0.9)
            a.text(xy[0] - 0.18, 4.25, "Solo shares", color=DIM, fontsize=8)
            for i in range(3):
                a.text(
                    (xy[i] + xy[i + 1]) / 2,
                    1.44,
                    f"{w[i]:.4f}",
                    fontsize=8.3,
                    color=SEA,
                    ha="center",
                )
            a.text(
                xy[0] - 0.18,
                0.35,
                "Edge labels count one end of each transfer",
                fontsize=8.2,
                color=DIM,
            )
        else:
            for i, j, y in [(0, 2, 3.73), (1, 3, 0.64), (0, 3, 4.48)]:
                x0, x1 = xy[i], xy[j]
                off = 0.63 if (i, j) == (0, 2) else (-0.25 if j - i == 3 else 0)
                line(a, [x0, x0 + off, x1, x1], [2.24, y, y, 2.24], RUST, 1.15)
                txt = f"{virtual[i, j]:.4f}"
                a.text(
                    (x0 + x1) / 2,
                    y,
                    txt,
                    va="center",
                    ha="center",
                    color=RUST,
                    fontsize=8.4,
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none"),
                )
            for i in range(3):
                txt = f"{w[i] + virtual[i, i + 1]:.4f}"
                a.text(
                    (xy[i] + xy[i + 1]) / 2,
                    2.65,
                    txt,
                    fontsize=8.2,
                    color=SEA,
                    ha="center",
                )
    line(a, [10.0, 10.0], [0.15, 5.35], GRID, 0.75)
    emit(fig, "weights")


def plots(trace):
    fig, axes = plt.subplots(1, 2, figsize=(3.5, 1.77))
    fig.subplots_adjust(left=0.108, right=0.985, bottom=0.23, top=0.82, wspace=0.48)
    a, b = axes
    for ax, title in zip(axes, ("Four controls", "Path graphs")):
        ax.set_title(
            title, fontsize=8.3, loc="left", fontweight="bold", color=INK, pad=5
        )
        ax.tick_params(labelsize=7.25, pad=2)
        ax.set_xlabel("LP round", labelpad=2, fontsize=7.4)
        ax.set_axisbelow(True)
        ax.grid(axis="y", linewidth=0.5, color=GRID)

    def series(n):
        return [r for r in trace if r["key"] == f"path{n}"]

    rows = series(4)
    for key, c, ls, ty in (("upper", INK, "-", 0.232), ("lower", RUST, "--", 0.132)):
        a.step(
            [int(r["step"]) for r in rows],
            [float(r[key]) for r in rows],
            where="post",
            color=c,
            lw=1.3,
            ls=ls,
        )
        a.text(19, ty, key, fontsize=7.1, color=c)
    a.set(
        xlim=(1, len(rows)),
        ylim=(-0.006, 0.268),
        xticks=[1, 10, 20, 30],
        yticks=[0, 0.1, 0.2],
    )
    for n, c, ls in ((4, RUST, "--"), (8, SEA, "-."), (16, INK, "-")):
        rows = series(n)
        xx = [int(v["step"]) for v in rows]
        g = [float(r["upper"]) - float(r["lower"]) for r in rows]
        b.semilogy(xx, g, drawstyle="steps-post", color=c, lw=1.05, ls=ls)
        b.plot(xx[-1], g[-1], "o", ms=3, color=c)
        b.annotate(
            str(n),
            (xx[-1], g[-1]),
            xytext=(1, 12) if n == 16 else (-7, 5),
            textcoords="offset points",
            fontsize=7.7,
            weight="bold",
            color=c,
            ha="right",
        )
    b.set(xlim=(0, 196), ylim=(2.0e-8, 1), xticks=[0, 60, 120, 180])
    b.yaxis.set_major_locator(FixedLocator([1.0e-1, 1.0e-3, 1.0e-5, 1.0e-7]))
    emit(fig, "convergence")


def robustness(comparison, convergence):
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.1, 2.01))
    fig.subplots_adjust(left=0.081, right=0.98, top=0.79, bottom=0.22, wspace=0.41)
    for ax, title in [(a, "Guaranteed squared distance"), (b, "Mean AC error (%)")]:
        ax.set_title(title, fontsize=9, loc="left", fontweight="bold", pad=7, color=INK)
        ax.grid(axis="y", lw=0.55, color=GRID)
        ax.set_axisbelow(True)
    w = [r for r in convergence if "width" in r["key"]] + [
        next(r for r in convergence if r["key"] == "path4")
    ]
    a.plot(
        np.arange(5) * 0.5,
        [float(t["lower"]) for t in w],
        c=SEA,
        marker="o",
        markersize=4,
        lw=1.4,
    )
    a.axhline(float(w[-1]["lower"]), ls="--", color=DIM, lw=0.9)
    a.set_xticks(np.arange(5) * 0.5)
    a.set_xlabel(r"Trunk interval width (m$\Omega$)", labelpad=3)
    a.set_ylim(0.199, 0.256)
    a.set_yticks([0.20, 0.22, 0.24, 0.26])
    a.text(0.06, 0.2089, "wide interval", color=DIM, fontsize=7.8)
    order = ["fitted", "robust", "equal", "ring"]
    vals = [100 * float(comparison[name]["mean"]) for name in order]
    b.bar(range(len(vals)), vals, width=0.65, color=[DIM, SEA, DIM, RUST])
    for i, v in enumerate(vals):
        b.text(i, v + 1.1, f"{v:.1f}", ha="center", fontsize=8.3)
    b.set(ylim=(0, 39), yticks=[0, 10, 20, 30])
    b.set_xticks(range(len(vals)), ["Fit", "Opt.", "Equal", "Ring"])
    b.tick_params(axis="x", labelsize=8.2)
    emit(fig, "replay", False)


def write(folder):
    data = audit(folder)

    def rows(key):
        return list(csv.DictReader((folder / (key + ".csv")).read_text().splitlines()))

    table = {r["policy"]: r for r in rows("comparison") if r["m"] == "4"}
    cv = rows("convergence")
    with plt.rc_context(STYLE):
        feeder()
        graph()
        plots(rows("bounds"))
        robustness(table, cv)
    runs = {r["key"]: r for r in cv}
    main = runs["path4"]
    h = data["feeders"]["4"]
    hist = h["history"]
    num = {
        "PathOpt": f"{float(main['lower']):.6f}",
        "LPCount": main["rounds"],
        "Price": f"{float(table['fitted']['phi']):.6f}",
        "UpperOld": f"{h['point_prediction']:.6f}",
        "WorstLow": f"{np.floor(1.0e9 * float(main['lower'])) / 1.0e9:.9f}",
        "WorstHigh": f"{np.ceil(1.0e9 * float(main['upper'])) / 1.0e9:.9f}",
        "SolvedRef": f"{float(main['reference']):.10f}",
        "Gain": f"{100 * (float(main['lower']) / float(table['fitted']['phi']) - 1):.1f}",
        "RadGain": f"{100 * (sqrt(float(main['lower']) / float(table['fitted']['phi'])) - 1):.1f}",
        "RingGain": f"{100 * (float(table['ring']['phi']) / float(main['lower']) - 1):.1f}",
        "ExtraErrors": str(
            int(table["robust"]["wrong"]) - int(table["equal"]["wrong"])
        ),
        "FlatWrong": str(h["replay"]["cases"][0]["methods"]["robust"]["wrong"]),
        "HistCap": f"{hist['cap']:.3f}",
        "HistSlack": f"{hist['min_slack']:.3f}",
        "VMin": f"{h['screen']['minimum']:.5f}",
        "VMax": f"{h['screen']['maximum']:.5f}",
        "RobustAC": f"{100 * float(table['robust']['mean']):.2f}",
        "RingAC": f"{100 * float(table['ring']['mean']):.2f}",
        "FitAC": f"{100 * float(table['fitted']['mean']):.2f}",
        "EqualAC": f"{100 * float(table['equal']['mean']):.2f}",
        "Tolerance": f"{max(float(r['gap']) for r in cv) * 1e8:.2f}",
        "Radius": f"{sqrt(float(table['robust']['d2'])) / 2:.3f}",
        "SixErrors": next(
            r["wrong"]
            for r in rows("comparison")
            if r["m"] == "2" and r["policy"] == "robust"
        ),
        "Widths": r",\ ".join(
            f"{float(t['lower']):.4f}" for t in cv if "width" in t["key"]
        )
        + r",\ "
        + f"{float(main['lower']):.4f}",
        "Eleven": str(len(cv)),
    }
    num["SpeedRows"] = r"\\".join(
        f"{n} & {runs[f'path{n}']['maps']} & "
        + " & ".join(
            f"{float(runs[k + str(n)]['lower']):.5f} & {runs[k + str(n)]['rounds']}"
            for k in ["path", "ring"]
        )
        for n in (4, 8, 16)
    )
    for lang, labels in [
        (
            "En",
            [
                "Equal shares",
                "Solos only",
                "Transfers only",
                "Fitted values",
                "Robust path",
                "Robust ring",
            ],
        ),
        (
            "Zh",
            [
                "各动作均分",
                "只用单户",
                "只用转移",
                "按拟合点设计",
                "链式最优",
                "环式最优",
            ],
        ),
    ]:
        agg = []
        for tag, key in zip(
            labels,
            ("equal", "solo", "transfers", "fitted", "robust", "ring"),
            strict=True,
        ):
            s = table[key]
            agg.append(
                f"{tag} & {float(s['phi']):.5f} & {s['wrong']} & {100 * float(s['mean']):.2f} & {100 * float(s['worst']):.2f}"
            )
        num["Replay" + lang] = r"\\".join(agg)
    for part, omit in [("report", "ReplayZh"), ("notes", "ReplayEn")]:
        src = "".join(
            "\\newcommand{\\" + k + "}{" + str(v) + "}\n"
            for k, v in num.items()
            if k != omit
        )
        (HERE / part / "generated.tex").write_text(src, encoding="utf8", newline="\n")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    write(p.parse_args().folder)
