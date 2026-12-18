"""Render the figures and the table macros used in both reports."""

import argparse
import csv
from decimal import Decimal
import json
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .design import Design
from .history import data, widths, audit, require
from .proof import certify
from .risk import energy_bounds, policy, ramp
from .single import compare
from .study import ALPHA, HERE, SETTINGS

INK = "#182F47"
GREEN = "#00645F"
ORANGE = "#A94016"
BLUE = "#34569B"
PALE = "#D9ECE9"
GRID = "#D5DEE4"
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
        "axes.linewidth": 0.55,
        "axes.labelpad": 2,
        "xtick.major.size": 2,
        "ytick.major.size": 2,
        "legend.frameon": False,
        "lines.linewidth": 1.5,
        "lines.markersize": 4.0,
        "legend.fontsize": 7.3,
        "axes.axisbelow": True,
        "grid.color": GRID,
        "grid.linewidth": 0.55,
    }
)


def finish(fig, paths, stem):
    fig.canvas.draw()
    for folder in paths:
        fig.savefig(
            folder / f"{stem}.pdf",
            metadata={
                "Creator": "COMP9602",
                "CreationDate": None,
                "ModDate": None,
                "Title": stem,
            },
        )
    plt.close(fig)


def feeder(paths, homes):
    case = data(homes)
    k = len(case["inside"])
    order = [
        case["laterals"].index(next(row for row in case["laterals"] if j in row))
        for j in case["meters"]
    ]
    fig = plt.figure(figsize=(3.5 if homes == 6 else 5.85, 1.30))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(-0.51, k + 0.51), ylim=(-0.32, 2.48))
    ax.axis("off")
    a = (k - 1) / 2
    top = k - 0.49

    def wire(x, y, c=INK, lw=1.1):
        ax.plot(x, y, color=c, lw=lw, solid_capstyle="round", zorder=1)

    def node(x, y, c=INK):
        ax.plot(x, y, "o", ms=3.7, mew=0, mfc=c, zorder=4)

    ax.text(top - 0.11, 2.23, "Source", ha="right", va="center")
    ax.plot(top, 2.23, "s", ms=5, mfc=INK, mec=INK)
    wire([top, top], [2.23, 1.85])
    node(top, 1.85)
    wire([top, k, k], [1.85, 1.85, 0.68])
    wire([top, a], [1.85, 1.85])
    wire([a, a], [1.85, 1.25], ORANGE, 2.35)
    ax.text(
        a - 0.075, 1.58, "Shared?", va="center", ha="right", color=ORANGE, weight="bold"
    )
    node(a, 1.25, ORANGE)
    wire([0, k - 1], [1.25, 1.25])
    ax.text(k - 0.06, 1.17, "Ref.", va="center", ha="right", color=BLUE)
    for i, idx in enumerate(order):
        if i < k:
            wire([i, i], [1.25, 0.68])
            ax.text(
                i + 0.065,
                0.94,
                chr(ord("A") + idx),
                va="center",
                ha="left",
                color=GREEN,
                weight="bold",
            )
        node(i, 0.68)
        for pos, j in enumerate(case["laterals"][idx]):
            x = i - 0.21 + 0.42 * pos
            wire([i, x], [0.68, 0.22])
            if pos:
                ax.plot(x, 0.22, "o", ms=4.7, mec=INK, mfc="white", mew=0.8)
            else:
                ax.plot(
                    x,
                    0.22,
                    "o" if i < k else "s",
                    ms=5.7,
                    mew=0,
                    mfc=GREEN if i < k else BLUE,
                )
            ax.text(x, -0.015, str(j + 1), va="top", ha="center", fontsize=7.6)
    finish(fig, paths, f"homes{homes}")


def moment(paths):
    fig = plt.figure(figsize=(3.5, 1.54))
    ax = fig.add_axes([0.14, 0.235, 0.825, 0.71])
    ax.set(
        xlim=(-1.6, 3.4),
        ylim=(-0.04, 1.09),
        yticks=[0, 0.5, 1],
        xticks=[-1.25, 0, 1.25, 2.5],
        xlabel=r"Centered score $s/\sigma$",
        ylabel="Error under $H_1$",
    )
    x = np.linspace(-1.6, 3.4, 551)
    ax.grid(axis="y")
    ax.plot(x, 1 - ramp(x, 2.5), color=GREEN, label="Rule", lw=1.8)
    ax.plot(
        x, (1 - x / 2.5) ** 2 / 2, ls=(0, (3, 2)), color=ORANGE, label="Upper bound"
    )
    ax.scatter(
        [0, 2.5],
        [0.5, 0],
        s=23,
        color=INK,
        edgecolor="white",
        lw=0.6,
        zorder=4,
        clip_on=False,
    )
    for x0, y, x1, y1, label in [
        (0, 0.5, -0.86, 0.24, "20%"),
        (2.5, 0.0, 2.55, 0.26, "80%"),
    ]:
        ax.annotate(
            label,
            xy=(x0, y),
            xytext=(x1, y1),
            ha="center",
            va="center",
            arrowprops=dict(arrowstyle="-", lw=0.7, color=INK),
            fontsize=7.4,
            weight="bold",
        )
    ax.legend(
        loc="upper right",
        borderaxespad=0.0,
        handlelength=1.6,
        handletextpad=0.5,
        frameon=True,
        framealpha=1,
        edgecolor="none",
        borderpad=0.25,
    )
    finish(fig, paths, "moment")


def convergence(trace, paths):
    fig = plt.figure(figsize=(3.5, 1.85))
    left = fig.add_axes([0.094, 0.202, 0.345, 0.62])
    right = fig.add_axes([0.606, 0.202, 0.365, 0.62])
    focus = [x for x in trace if x["case"] == "h10-7.5"][:9]
    x = np.arange(len(focus))
    low = [float(z["energy_lower"]) for z in focus]
    high = [float(z["energy_upper"]) for z in focus]
    left.fill_between(x, low, high, color=PALE)
    left.plot(x, low, color=BLUE, marker="s", ms=2.9, lw=1.2)
    left.plot(x, high, color=ORANGE, marker="o", ms=2.7, lw=1.2, mfc="white", mew=0.85)
    left.set(
        xticks=[0, 2, 4, 6, 8],
        yticks=[5, 7, 9, 11, 13],
        ylim=(4.65, 13.05),
        xlabel="Bisections",
    )
    left.text(3.5, 11.55, "Upper", fontsize=7.3, ha="center", color=ORANGE)
    left.text(3.6, 7.25, "Lower", fontsize=7.3, ha="center", color=BLUE)
    left.set_title(r"(a) Energy $B/\sigma^2$", fontsize=7.7, pad=4)
    for key, c, style, short in [
        ("h6-2.5", BLUE, "--", "6, 2.5%"),
        ("h10-7.5", ORANGE, "-", "10, 7.5%"),
    ]:
        z = [x for x in trace if x["case"] == key]
        w = [float(Decimal(p["upper_best"]) - Decimal(p["lower_best"])) for p in z]
        right.plot(range(len(z)), w, ls=style, color=c, label=short, lw=1.25)
    right.set(
        yscale="log",
        ylim=(1.6e-14, 65),
        yticks=[1, 1e-4, 1e-8, 1e-12],
        xticks=[0, 10, 20, 30],
        xlabel="Bisections",
        xlim=(-0.7, 35.7),
    )
    right.set_title(r"(b) Width for $D_\star$", fontsize=7.7, pad=4)
    right.legend(
        loc="upper right",
        fontsize=6.6,
        borderaxespad=0.1,
        handletextpad=0.4,
        handlelength=1.3,
        labelspacing=0.25,
    )
    for ax in (left, right):
        ax.grid(axis="y")
        ax.tick_params(labelsize=7.15, pad=1.9)
        ax.xaxis.label.set_size(7.4)
    finish(fig, paths, "convergence")


def geometry(detail, paths):
    fig = plt.figure(figsize=(5.65, 2.28))
    axes = [
        fig.add_axes(r)
        for r in ([0.045, 0.16, 0.395, 0.67], [0.555, 0.16, 0.395, 0.67])
    ]
    for ax, key, title in zip(
        axes, ["h6-wide", "h10-7.5"], ["6 homes, wide", "10 homes, 7.5%"]
    ):
        d = detail[key]
        u = np.array(d["unit_probe"])
        v = np.array(d["unit_decoder"])[:-1]
        for i in range(len(u)):
            height = 0.68 if len(u) == 2 else (1 - i // 2) * 1.2
            offset = (i % 2) * 1.4 + 1j * height
            overlap = np.linalg.norm(u[i] - v[i]) < 1e-8
            if overlap:
                ax.text(offset.real, height - 0.28, "Same row", ha="left", fontsize=7.4)
            if np.linalg.norm(v[i]) < 1e-8:
                ax.text(
                    offset.real - 0.10,
                    height - 0.28,
                    "Zero weight",
                    ha="left",
                    fontsize=7.4,
                )
            for vec, c in [(u[i], GREEN), (v[i], ORANGE)]:
                a, b = vec
                if np.hypot(a, b) < 1e-8:
                    continue
                ax.arrow(
                    offset.real,
                    offset.imag,
                    a,
                    b,
                    width=0.048 if overlap and c == GREEN else 0.011,
                    head_width=0.135 if overlap and c == GREEN else 0.075,
                    head_length=0.12 if overlap and c == GREEN else 0.09,
                    length_includes_head=True,
                    color=c,
                    zorder=3,
                )
            ax.plot(offset.real, offset.imag, "o", mfc=INK, ms=2.8, mew=0, zorder=4)
            ax.text(
                offset.real - 0.11,
                offset.imag,
                ["A", "B", "C", "E"][i],
                ha="right",
                va="center",
                fontsize=8.7,
                weight="bold",
            )
        ax.set(aspect="equal", xlim=(-0.42, 2.19), ylim=(-0.5, 1.77))
        ax.set_title(title, fontsize=9, pad=5)
        ax.axis("off")
    fig.text(
        0.45, 0.03, "Probe row", fontsize=8.5, ha="right", color=GREEN, weight="bold"
    )
    fig.text(
        0.55, 0.03, "Detector row", fontsize=8.5, ha="left", color=ORANGE, weight="bold"
    )
    finish(fig, paths, "rows")


def load(path):
    return json.loads(path.read_text(encoding="utf8"))


def csv_rows(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def verify(out):
    rows, trace = csv_rows(out / "summary.csv"), csv_rows(out / "trace.csv")
    detail = load(out / "designs.json")
    require(len(rows) == len(detail) == 2 * len(SETTINGS), "Missing rows")
    history = load(out / "history.json")
    for record in history:
        require(record == audit(data(record["homes"])), "History mismatch")
    for row in rows:
        c = row["case"]
        x = detail[c]
        case = data(int(row["homes"]))
        percent = None if row["percent"] == "wide" else float(row["percent"])
        b = widths(case, percent)
        np.testing.assert_array_equal(b, x["b"])
        tr = [z for z in trace if z["case"] == c]
        require(len(tr) == int(row["bisections"]) + 1, "Incomplete trace")
        t = tr[-1]
        u, v, d = map(np.array, (x["unit_probe"], x["unit_decoder"], x["fit"]))
        lo, hi = map(float, x["certificate"]["distance"])
        require(lo - 1e-9 <= float(row["gap"]) <= hi + 1e-9, "Distance mismatch")
        require(abs(float(row["energy"]) - 16 / lo**2) < 1e-6, "Energy mismatch")
        require(
            float(row["energy_lb"]) <= 16 / float(t["upper_best"]) ** 2 + 5e-9
            and float(row["energy_ub"]) >= 16 / float(t["lower_best"]) ** 2 - 5e-9,
            "Bounds mismatch",
        )
        require(
            abs(float(row["silent_pct"]) - 100 * (u[:, 1:] ** 2).sum()) < 1e-6,
            "Share mismatch",
        )
        require(
            abs(float(row["fixed"]) - 16 / x["fixed_pair_gap"] ** 2) < 1e-6,
            "Pair mismatch",
        )
        if percent is not None:
            require(
                abs(float(row["equal"]) - 16 / x["nominal_gap"] ** 2) < 1e-6,
                "Nominal mismatch",
            )
        else:
            require(
                x["nominal_gap"] < 1e-9 and row["equal"] == "inf", "Nominal overlap"
            )
        # Independent recheck with an upper guess from the saved adverse fit.
        raw = np.ones((len(b), len(b))) - np.diag(d)
        raw = np.vstack((raw, np.zeros((x["n"], len(b)))))
        op = np.linalg.norm(raw - raw.mean(axis=0), 2)
        run = Design(u, v, 0, lo, op, d, [], x["stop"], row["recovery"])
        encl = certify(b, x["n"], run)
        require(
            abs(float(encl["distance"][0]) - lo) < 1e-12
            and abs(float(encl["distance"][1]) - hi) < 1e-12,
            "Bad optimality witness",
        )
        energy = energy_bounds(b, x["n"], run, ALPHA)
        require(
            abs(float(energy[0]) - float(row["energy_lb"])) <= 2e-10
            and energy[1] == row["energy_ub"],
            "Incorrect energy enclosure",
        )
        single = compare(b, x["n"], run)
        require(
            abs(float(single["energy"][0]) - float(row["single"])) < 1e-6
            and abs(float(single["energy"][1]) - float(x["one_trial"]["energy"][0]))
            < 1e-9,
            "Incorrect one-trial comparison",
        )
        test = policy(b, x["n"], run)
        np.testing.assert_allclose(
            test.probe, x["decision"]["probe"], atol=1e-12, rtol=0
        )
        require(
            all(t.get("status", "optimal") == "optimal" for t in x["checks"].values()),
            "Primary conic solve has a warning",
        )
    return rows, trace, detail, history


def macros(out, rows, detail, history):
    values = []
    for homes, name in [(6, "six"), (10, "ten")]:
        lines = []
        group = [r for r in rows if int(r["homes"]) == homes]
        for j, r in enumerate(group):
            sample = r["percent"] if r["percent"] != "wide" else r"\textit{Wide}"
            e = r["equal"]
            equal = r"$\infty$" if e == "inf" else f"{float(e):.2f}"
            col = [
                str(homes) if j == 0 else "",
                sample,
                f"{float(r['gap']):.4f}",
                equal,
                f"{float(r['fixed']):.2f}",
                f"{float(r['single']):.2f}",
                f"{float(r['energy']):.2f}",
                f"{float(r['silent_pct']):.1f}",
                r["bisections"],
            ]
            lines.append(" & ".join(col) + r" \\")
        values.append("\\newcommand{\\" + name + "rows}{%\n" + "\n".join(lines) + "\n}")
        task = detail[f"h{homes}-wide"]["analytic_wide"]
        saved = 100 * (1 - task["optimal_energy"] / task["one_energy"])
        values.append(r"\newcommand{\save" + name + "}{" + f"{saved:.2f}" + r"\%}")
        record = next(x for x in history if x["homes"] == homes)
        for key, x in [
            ("slack", min(record["minimum_slacks"])),
            ("cap", record["cap"]),
        ]:
            values.append("\\newcommand{\\" + key + name + "}{" + f"{x:.2f}" + "}")
    ten = next(r for r in rows if r["case"] == "h10-7.5")
    saved = float(ten["saved_vs_single_pct"])
    extra = float(ten["single"]) - float(ten["energy"])
    values.append(r"\newcommand{\tenone}{" + f"{saved:.2f}" + r"\%}")
    values.append(r"\newcommand{\tenextra}{" + f"{extra:.3f}" + "}")
    rule = load(out / "decision.json")
    for key in ("hard", "private"):
        x = 100 * rule["gaussian"][key]
        values.append("\\newcommand{\\gauss" + key + "}{" + f"{x:.2f}" + r"\%}")
    require(
        max(float(r["max_check_error"]) for r in rows) < 5e-9, "Reference discrepancy"
    )
    require(
        max(float(r["distance_width"]) for r in rows) < 4e-11, "Certificate precision"
    )
    require(
        max(Decimal(r["energy_ub"]) - Decimal(r["energy_lb"]) for r in rows)
        < Decimal("3e-10"),
        "Energy precision",
    )
    require(
        max(int(r["bisections"]) for r in rows) == 35
        and sum(int(r["bisections"]) == 0 for r in rows) == 5,
        "Unexpected iteration count",
    )
    return "\n".join(values) + "\n"


def render(out, dest):
    rows, trace, detail, history = verify(out)
    text = macros(out, rows, detail, history)
    paths = []
    for name in ("report", "notes"):
        p = dest / name / "figures"
        p.mkdir(parents=True, exist_ok=True)
        paths.append(p)
        (p.parent / "numbers.tex").write_text(text, encoding="utf8", newline="\n")
    feeder(paths, 6)
    feeder(paths[1:], 10)
    moment(paths)
    convergence(trace, paths)
    geometry(detail, paths[1:])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path, help="checked results directory")
    p.add_argument("--dest", type=Path, default=HERE, help="TeX project root")
    args = p.parse_args()
    render(args.out, args.dest)
