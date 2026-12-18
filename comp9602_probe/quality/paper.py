"""Build the report tables and vector graphics from the verified small runs."""

import argparse
from collections import defaultdict
import csv
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction as Q
import json
from math import sqrt
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

from .model import Game, solve, uniform_bounds, outward
from .study import CAPS, HERE, TOL, trace, inputs, as_json


INK = "#17334F"
TEAL = "#00665E"
COPPER = "#AA431A"
BLUE = "#3157A5"
GRID = "#CED9E2"
GRAY = "#526478"
LIGHT = "#DFF1ED"
mpl.rcParams.update(
    {
        "font.size": 8,
        "font.family": "DejaVu Sans",
        "pdf.fonttype": 42,
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.edgecolor": INK,
        "mathtext.fontset": "dejavusans",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.6,
        "axes.labelpad": 2,
        "xtick.major.size": 2.2,
        "ytick.major.size": 2.2,
        "xtick.major.pad": 2,
        "ytick.major.pad": 2,
        "legend.frameon": False,
        "lines.linewidth": 1.45,
        "lines.markersize": 3.4,
        "legend.fontsize": 7.3,
        "axes.axisbelow": True,
        "grid.color": GRID,
        "grid.linewidth": 0.55,
    }
)


def read(p):
    return json.loads(p.read_text(encoding="utf8"))


def rows(p):
    with p.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def save(fig, folders, name):
    for base in folders:
        path = base / "figures"
        path.mkdir(exist_ok=True, parents=True)
        fig.savefig(
            path / (name + ".pdf"),
            bbox_inches="tight",
            pad_inches=0.025,
            metadata={"CreationDate": None, "ModDate": None},
        )
    plt.close(fig)


def feeder(folders):
    fig, axes = plt.subplots(
        1, 2, figsize=(3.48, 1.22), gridspec_kw=dict(width_ratios=[3, 5])
    )
    fig.subplots_adjust(left=0.01, right=0.99, top=0.95, bottom=0.02, wspace=0.13)
    for ax, h in zip(axes, [6, 10], strict=True):
        k = h // 2 - 1
        ids = [0, 1, 2] if h == 6 else [0, 1, 2, 4, 3]
        ref = k + 0.24
        junction = (k - 1) / 2
        root = (ref + junction) / 2
        ax.set(xlim=(-0.51, ref + 0.51), ylim=(-0.12, 2.53))
        ax.axis("off")

        def line(x, y, color=INK, lw=0.9):
            ax.plot(x, y, color=color, lw=lw, solid_capstyle="round")

        ax.text(
            root,
            2.42,
            f"{h} homes",
            ha="center",
            va="center",
            weight="bold",
            fontsize=8,
        )
        line([root, root], [2.2, 1.97])
        line([junction, ref, ref], [1.97, 1.97, 0.91])
        line([junction, junction], [1.97, 1.39], COPPER, 2.4)
        ax.text(junction + 0.16, 1.71, "$h$", color=COPPER, va="center", fontsize=8.5)
        line([0, k - 1], [1.39, 1.39])
        for p, y in ((root, 1.97), (junction, 1.39)):
            ax.scatter([p], [y], s=9, color=INK, zorder=2)
        for j, idx in enumerate(ids):
            x = j if j < k else ref
            if j < k:
                line([x, x], [1.39, 0.91])
            ax.text(
                x + 0.1,
                1.12,
                chr(65 + idx),
                ha="left",
                va="center",
                fontsize=7.0,
                color=GRAY,
            )
            line([x - 0.23, x + 0.23], [0.91, 0.91])
            for i in range(2):
                t = x + (i - 0.5) * 0.46
                line([t, t], [0.91, 0.37])
                color = INK if j == k else TEAL
                ax.scatter(
                    [t],
                    [0.37],
                    s=94,
                    marker="s" if (j == k and i == 0) else "o",
                    color="white" if i else color,
                    edgecolors=GRAY if i else color,
                    linewidths=0.7,
                    zorder=3,
                )
                ax.text(
                    t,
                    0.37,
                    str(idx * 2 + 1 + i),
                    ha="center",
                    va="center",
                    color=GRAY if i else "white",
                    fontsize=6.0,
                    zorder=4,
                )
    save(fig, folders, "feeders")


def bounds(folders, series):
    fig, (left, right) = plt.subplots(1, 2, figsize=(3.47, 1.36))
    fig.subplots_adjust(left=0.09, bottom=0.25, top=0.85, right=0.995, wspace=0.47)
    part = series["h6-c3"][:7]
    x = np.arange(len(part))
    for sign, name, color, m in [
        ("upper", "Upper", COPPER, "s"),
        ("lower", "Lower", TEAL, "o"),
    ]:
        a = [float(y[sign]) for y in part]
        left.plot(
            x,
            a,
            marker=m,
            markersize=3,
            color=color,
            markeredgewidth=0.55,
            markerfacecolor="white" if m == "s" else color,
        )
        left.text(
            0.7, 0.325 if sign == "upper" else 0.303, name, color=color, fontsize=7
        )
    left.set(
        xlim=(-0.15, 6.15),
        ylim=(0.298, 0.33),
        xticks=[0, 2, 4, 6],
        yticks=[0.30, 0.31, 0.32, 0.33],
    )
    left.set_title("Bounds, 6 homes", fontsize=7.6, pad=3)
    left.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:.2f}"))
    for h, color, marker in [(6, TEAL, "o"), (10, BLUE, "s")]:
        g = [float(row["gap"]) for row in series[f"h{h}-c3"]]
        right.semilogy(
            range(len(g)),
            g,
            color=color,
            lw=1.15,
            marker=marker,
            markersize=2.5,
            markevery=2,
            label=str(h),
            markeredgewidth=0.5,
            markerfacecolor="white" if h == 10 else color,
        )
    right.axhline(1e-12, color=GRAY, ls="--", lw=0.8)
    right.set(
        xlim=(-0.5, 21.5),
        xticks=[0, 5, 10, 15, 20],
        ylim=(1e-14, 5),
        yticks=[1, 1e-4, 1e-8, 1e-12],
    )
    right.set_title("Upper $-$ lower", fontsize=7.6, pad=3)
    right.legend(
        loc="upper right",
        handlelength=1.2,
        handletextpad=0.25,
        labelspacing=0.2,
        borderaxespad=0,
        fontsize=6.9,
    )
    for ax in (left, right):
        ax.set_xlabel("Bisections", fontsize=7.3)
        ax.tick_params(labelsize=7.0)
        ax.grid(axis="y")
    save(fig, folders, "bounds")


def value_curve(folders, summary):
    fig, axes = plt.subplots(1, 2, figsize=(3.48, 1.56), sharey=True)
    fig.subplots_adjust(left=0.10, right=0.99, bottom=0.23, top=0.72, wspace=0.18)
    for ax, h in zip(axes, (6, 10), strict=True):
        data = [summary[f"h{h}-c{c}"] for c in CAPS]
        for key, title, color, mark, dash in [
            ("save_blind", "No flags", TEAL, "o", "-"),
            ("save_old_pair", "Nominal pair", COPPER, "s", "--"),
            ("save_old_dense", "Full rank", BLUE, "^", ":"),
        ]:
            xx = [float(z["cap"]) for z in data]
            yy = [float(z[key]) for z in data]
            ax.plot(
                xx,
                yy,
                dash,
                color=color,
                label=title,
                marker=mark,
                markerfacecolor=color if mark == "o" else "white",
                markeredgewidth=0.8,
            )
        ax.set(
            xlim=(0.93, 4.07),
            ylim=(-3.4, 66),
            xticks=[1, 2, 3, 4],
            yticks=[0, 20, 40, 60],
        )
        ax.set_title(str(h) + " homes", fontsize=7.7, pad=2.5)
        ax.set_xlabel(r"Noise multiplier $\tau$", fontsize=7.3)
        ax.grid(axis="y")
        ax.tick_params(labelsize=7)
    axes[0].set_ylabel("Energy saved (%)", fontsize=7.3)
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="upper center",
        ncol=3,
        handlelength=1.35,
        handletextpad=0.3,
        columnspacing=1.0,
        borderaxespad=0.2,
    )
    save(fig, folders, "value")


def geometry(notes, details):
    fig, axes = plt.subplots(
        1, 3, figsize=(6.16, 2.05), gridspec_kw=dict(width_ratios=[1, 1, 1.1])
    )
    fig.subplots_adjust(left=0.04, right=0.99, bottom=0.18, top=0.84, wspace=0.43)
    rec = details["h6-c3"]["laws"]["tagged"]
    for index, (ax, array, title) in enumerate(
        zip(
            axes,
            [rec["probe"], rec["score"], details["h10-c3"]["laws"]["tagged"]["probe"]],
            [r"6 homes · $U/\sigma$", r"6 homes · score $V$", r"10 homes · $U/\sigma$"],
            strict=True,
        )
    ):
        mat = np.array(array)
        mx = abs(mat).max()
        if index == 1:
            edges = ["#A94419", "white", "#00645E"]
            vmin = -mx
            labels = ["A", "B", "C"]
        else:
            edges = ["white", "#00645E"]
            vmin = 0
            labels = ["A", "B"] if index == 0 else ["A", "B", "C", "E"]
        ax.imshow(
            mat,
            cmap=mpl.colors.LinearSegmentedColormap.from_list("grid", edges),
            interpolation="none",
            vmin=vmin,
            vmax=mx,
        )
        ax.set(
            xticks=range(mat.shape[1]),
            xticklabels=range(1, mat.shape[1] + 1),
            yticks=range(mat.shape[0]),
            yticklabels=labels,
            xlabel="Trial",
        )
        ax.set_title(title, fontsize=8.4)
        ax.tick_params(length=0)
        ax.spines[["left", "bottom"]].set_visible(False)
        for (i, j), z in np.ndenumerate(mat):
            ax.text(
                j,
                i,
                f"{z:.2f}" if index != 1 else f"{z:.3f}",
                fontsize=7.6,
                va="center",
                ha="center",
                color="white" if abs(z) > 0.52 * mx else INK,
            )
    save(fig, [notes], "matrices")


def check(root):
    summary = {r["case"]: r for r in rows(root / "summary.csv")}
    ser = defaultdict(list)
    for row in rows(root / "trace.csv"):
        ser[row["case"]].append(row)
    details = read(root / "designs.json")
    ac = rows(root / "ac.csv")
    hist = read(root / "history.json")
    assert len(ac) == 24 and len(summary) == len(details) == 10
    assert read(root / "environment.json")["conic_tolerance"] == 1.0e-8
    for h, proof in zip([6, 10], hist, strict=True):
        _, info = inputs(h)
        assert json.loads(json.dumps(info, default=as_json)) == proof
        for cap in CAPS:
            key = f"h{h}-c{cap}"
            case = details[key]
            row = summary[key]
            g = Game.with_cap(h // 2 - 1, cap)
            run = solve(g, TOL)
            seq = [{i: str(v) for i, v in r.items()} for r in trace(key, run)]
            assert seq == ser[key] and int(row["steps"]) == run.steps
            assert case["certificate"]["energy"] == list(outward(run.energy(), 13))
            assert abs(case["scores"]["fixed_energy"] - float(row["blind"])) <= 1e-8
            assert abs(case["scores"]["witness"]["risk_lower"] - 0.1) <= 1e-12
            assert case["certificate"]["blind_energy"] == list(
                outward([16 * y for y in uniform_bounds(g)], 13)
            )
            assert (
                Q(case["certificate"]["upper"]) - Q(case["certificate"]["lower"]) <= TOL
            )
            for name, method in case["methods"].items():
                if name == "equal":
                    assert method["gain"] == 0
                    continue
                assert abs(float(row[name]) - 16 / method["gain"]) < 1.0e-7
                if name != "tagged":
                    assert (
                        abs(float(row["save_" + name]) - method["saving_pct"]) < 1.0e-6
                    )
            for parts in case["checks"].values():
                for f in parts.values():
                    assert f["abs_error"] < 2e-7 and (
                        f["status"] == "optimal"
                        or (
                            f["scs"]["status"] == "optimal"
                            and f["scs"]["abs_error"] < 2e-7
                        )
                    )
    for z in ac:
        assert int(z["n"]) == int(z["right"]) + int(z["wrong"])
        assert z["history_truth"] == "True" and z["passed"] == z["checks"]
    return summary, ser, details, ac, hist


def tex(folders, summary, detail, ac, hist):
    vals = {}

    def table(name, lines):
        vals[name] = "%\n" + " \\\\\n".join(" & ".join(row) for row in lines) + r" \\"

    def at(h, cap):
        return summary[f"h{h}-c{cap}"]

    def fmt(x, p=2):
        return str(
            Decimal(str(x)).quantize(Decimal(1).scaleb(-p), rounding=ROUND_HALF_UP)
        )

    def pct(x, p=2):
        return fmt(x, p) + r"\%"

    for h, word, proof in zip([6, 10], ["Six", "Ten"], hist, strict=True):
        r = at(h, "3")
        vals["info" + word] = pct(r["save_blind"])
        vals["weights" + word] = pct(
            Decimal(100) * (1 - Decimal(r["same_input"]) / Decimal(r["blind"]))
        )
        vals["single" + word] = pct(r["save_single"], 1)
        vals["share" + word] = fmt(r["share"], 4)
        vals["rho" + word] = fmt(r["rho"], 4)
        vals["dense" + word] = pct(r["save_old_dense"])
        vals["worse" + word] = pct(r["blind_error_pct"])
        vals["cap" + word] = fmt(proof["cap"], 3)
        vals["slack" + word] = fmt(min(proof["minimum_slacks"]), 3)
        vals["unit" + word] = fmt(r["gain"], 6)
        vals["cost" + word] = fmt(r["tagged"])
        vals["bCost" + word] = fmt(r["blind"])
        vals["steps" + word] = r["steps"]
        for name, value in [("good", max), ("poor", min)]:
            vals[name + word] = fmt(value(detail[r["case"]]["laws"]["tagged"]["d"]), 4)
    vals["fewest"] = min((r["steps"] for r in summary.values()), key=int)
    vals["most"] = max((r["steps"] for r in summary.values()), key=int)
    vals["checks"] = str(
        sum(len(part) for z in detail.values() for part in z["checks"].values())
    )
    vals["corners"] = str(sum(t["corners_per_tree"] * 2 for t in hist))
    vals["physical"] = str(sum(int(x["passed"]) for x in ac))
    table(
        "gridRows",
        [
            [c]
            + [
                v
                for h in [6, 10]
                for v in (
                    fmt(at(h, c)["blind"]),
                    fmt(at(h, c)["tagged"]),
                    pct(at(h, c)["save_blind"], 1),
                    at(h, c)["steps"],
                )
            ]
            for c in CAPS
        ],
    )
    methods = [
        ("blind", "Fixed score", "最优固定分数"),
        ("same_input", "Reweight only", "仅重算读数权重"),
        ("single", "Single direction", "单方向最优"),
        ("diagonal", "Orthogonal rows", "最优正交输入"),
        ("old_pair", "Nominal pair", "原两列方案"),
        ("retuned_pair", "Retuned pair", "重新调比例的两列"),
        ("old_dense", "Nominal full rank", "原比例铺开全部方向"),
        ("tagged", "Joint optimum", "输入和判别均优化"),
    ]
    for name, idx in [("methodRows", 1), ("zhMethods", 2)]:
        table(
            name,
            [
                [item[idx]]
                + [
                    v
                    for h in [6, 10]
                    for v in [
                        fmt(at(h, "3")[item[0]]),
                        (
                            (
                                r"$<0.01\%$"
                                if 0 < float(at(h, "3")["save_" + item[0]]) < 0.005
                                else pct(at(h, "3")["save_" + item[0]])
                            )
                            if item[0] != "tagged"
                            else "---"
                        ),
                    ]
                ]
                for item in methods
            ],
        )
    totals = {}
    for h, word in [(6, "Six"), (10, "Ten")]:
        for m in {row["method"] for row in ac}:
            group = [y for y in ac if int(y["homes"]) == h and y["method"] == m]

            def total(k):
                return sum(float(z[k]) for z in group)

            count = total("n")
            se = sqrt(total("paired_count_variance")) / count
            totals[h, m] = [
                str(int(count)),
                str(int(total("wrong"))),
                pct(Decimal(int(100 * total("wrong"))) / int(count)),
                fmt(
                    Decimal(int(100 * (total("method_only") - total("tagged_only"))))
                    / int(count),
                    2,
                ),
                fmt(se * 100, 2),
            ]
            if m == "blind":
                vals["acBlind" + word] = str(int(total("wrong")))
                vals["acSe" + word] = fmt(se * 100, 2)
            elif m == "tagged":
                vals["acTag" + word] = str(int(total("wrong")))
                vals["n" + word] = str(int(count))
    table(
        "acRows",
        [
            [title] + [v for h in (6, 10) for v in totals[h, m][1:3]]
            for m, title in [
                ("point", "Point fits"),
                ("single", "Single direction"),
                ("blind", "Without flags"),
                ("old_pair", "Nominal pair"),
                ("old_dense", "Nominal full rank"),
                ("tagged", "With flags"),
            ]
        ],
    )
    table(
        "zhAC",
        [
            [title] + [v for h in (6, 10) for v in totals[h, m][1:]]
            for m, title in [
                ("point", "点估计"),
                ("single", "单方向"),
                ("blind", "无标记"),
                ("old_pair", "原两列"),
                ("old_dense", "原比例铺开"),
                ("tagged", "有标记"),
            ]
        ],
    )
    text = (
        "\n".join("\\newcommand{\\" + k + "}{" + v + "}" for k, v in vals.items())
        + "\n"
    )
    for base in folders:
        (base / "numbers.tex").write_text(text, encoding="utf8", newline="\n")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("results", type=Path)
    cli.add_argument("--dest", default=HERE, type=Path)
    args = cli.parse_args()
    summary, ser, details, ac, hist = check(args.results)
    folders = [args.dest / "report", args.dest / "notes"]
    feeder(folders)
    value_curve(folders, summary)
    bounds(folders, ser)
    geometry(folders[1], details)
    tex(folders, summary, details, ac, hist)
    print(
        "Verified",
        len(summary),
        "cases and",
        len(ac),
        "AC records. Built both sets of figures.",
    )


if __name__ == "__main__":
    main()
