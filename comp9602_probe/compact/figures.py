"""Recompute the paper figures. Run 'python figures.py' next to robust.py."""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from evidence import generate, records
from examples import D_STAR, bounds, capped, compare, frontier, price_curve
from robust import design

OUT = Path(__file__).resolve().parent / "figures"
INK, BLUE, RED, TEAL = "#19283a", "#2357a6", "#bc4824", "#04766c"
GRAY, RULE = "#516376", "#d7dfe6"
STYLE = {
    "font.family": "STIXGeneral",
    "mathtext.fontset": "stix",
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "axes.linewidth": 0.55,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": GRAY,
    "axes.labelcolor": INK,
    "text.color": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.frameon": False,
    "legend.fontsize": 8.5,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "svg.hashsalt": "shared-line",
}


def save(fig, name):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / f"{name}.pdf", metadata={"CreationDate": None})
    fig.savefig(OUT / f"{name}.svg", metadata={"Date": None})
    fig.savefig(OUT / f"{name}.png", dpi=600)
    plt.close(fig)


def axes_style(ax):
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=RULE, linewidth=0.45)
    ax.tick_params(length=2.5, width=0.55, pad=3)


def top_legend(fig, ax):
    fig.legend(
        *ax.get_legend_handles_labels(),
        loc="upper center",
        ncols=3,
        columnspacing=2.3,
        handlelength=2.3,
        borderaxespad=0.55,
    )


def feeders():
    """Each lateral ends in two homes. The outside meter is read only."""
    fig, axes = plt.subplots(1, 2, figsize=(3.48, 1.68), width_ratios=[3, 5])
    fig.subplots_adjust(left=0.01, right=0.99, top=0.80, bottom=0.21, wspace=0.12)
    for ax, labels, title in zip(axes, ["ABC", "ABCED"], ["(a) Six homes", "(b) Ten homes"]):
        k = len(labels) - 1
        x = np.arange(k + 1, dtype=float)
        x[-1] += 0.16  # a little space before the reference lateral
        mid, ref = x[:-1].mean(), x[-1]
        root = (mid + ref) / 2
        ax.plot([root, root], [3.7, 3.28], color=INK, lw=1.2)
        ax.plot([mid, ref, ref], [3.28, 3.28, 1.12], color=INK, lw=0.9)
        ax.plot([mid, mid], [3.28, 2.14], color=RED, lw=2.25, solid_capstyle="butt")
        ax.text(mid + 0.17, 2.69, "$h$", color=RED, ha="left", va="center", fontsize=10)
        ax.plot([x[0], x[k - 1]], [2.14, 2.14], color=INK, lw=0.9)
        ax.plot([root, mid], [3.28, 2.14], ls="", marker="o", ms=3.2, color=INK)
        for j, (pos, label) in enumerate(zip(x, labels)):
            if j < k:
                ax.plot([pos, pos], [2.14, 1.12], lw=0.8, color=INK)
            ax.text(pos + 0.13, 1.56, label, va="center", fontsize=8.5)
            ax.plot(
                [pos - 0.22, pos - 0.22, pos + 0.22, pos + 0.22],
                [0.53, 1.12, 1.12, 0.53],
                color=INK,
                lw=0.8,
            )
            start = 2 * (ord(label) - ord("A")) + 1
            for side, home in enumerate([start, start + 1]):
                color = GRAY if side else (BLUE if j < k else TEAL)
                shape = "o" if side or j < k else "s"
                xx = pos + (side - 0.5) * 0.44
                ax.plot(
                    xx,
                    0.53,
                    marker=shape,
                    ms=4.9,
                    mec=color,
                    mew=0.85,
                    mfc="white" if side else color,
                )
                ax.text(xx, 0.04, str(home), ha="center", va="center", fontsize=7.8)
        ax.set(xlim=(-0.51, ref + 0.51), ylim=(-0.22, 3.78))
        ax.set_title(title, pad=2)
        ax.axis("off")
    key = [
        Line2D([], [], ls="", marker=m, ms=4.9, mec=c, mfc=f, label=t)
        for m, c, f, t in [
            ("o", BLUE, BLUE, "Probe and read"),
            ("s", TEAL, TEAL, "Reference"),
            ("o", GRAY, "white", "Other home"),
        ]
    ]
    fig.legend(
        handles=key,
        loc="lower center",
        ncols=3,
        handlelength=0.8,
        handletextpad=0.35,
        columnspacing=1.25,
        borderaxespad=0.1,
    )
    save(fig, "feeders")


def costs():
    """Open limit at r=1 for k=4. Never connect across the tie discontinuity."""
    fig, axes = plt.subplots(1, 2, figsize=(7.02, 2.30))
    fig.subplots_adjust(left=0.07, right=0.979, bottom=0.21, top=0.723, wspace=0.21)
    series = [
        ("saving_pct", BLUE, "-", "Risk reduction vs. mean design"),
        ("redesign_pct", TEAL, (0, (4, 2)), "Risk reduction vs. reuse"),
        ("premium_pct", RED, (0, (1, 1.5)), "Mean penalty"),
    ]
    for ax, k, title in zip(axes, [2, 4], ["(a) Six homes", "(b) Ten homes"]):
        data = list(price_curve(k))
        x = np.array([r["ratio"] for r in data])
        axes_style(ax)
        ax.set_title(title, pad=4)
        for key, col, ls, lab in series:
            y = np.array([r[key] for r in data])
            j = int(k == 4 and key == "saving_pct")
            ax.plot(x[j:], y[j:], color=col, ls=ls, lw=1.55, label=lab)
            if j:
                lim = 400 / (9 + 4 / (1 + np.sqrt(1.8)))
                ax.plot(1, lim, "o", ms=4.2, mec=col, mfc="white")
                ax.plot(1, 0, "o", ms=3.3, color=col, zorder=5)
            for val in (1.1, 2.0, 4.0):
                a = np.argmin(abs(x - val))
                ax.plot(x[a], y[a], "o", ms=3.2, color=col)
        ax.set(xlim=(0.945, 4.055), xticks=[1, 1.5, 2, 2.5, 3, 3.5, 4], xlabel=r"Price ratio $r$")
        ax.set_ylim((-2.5, 63) if k == 2 else (-1.7, 42))
        ax.set_yticks([0, 20, 40, 60] if k == 2 else [0, 10, 20, 30, 40])
        ax.set_ylabel("Change (%)", labelpad=1)
        ax.xaxis.set_major_formatter(mpl.ticker.StrMethodFormatter("{x:g}"))
    axes[0].text(1.16, 42, "37.6%", ha="left", color=BLUE, fontsize=8.3)
    axes[1].text(1.17, 36, "34.9%", ha="left", color=BLUE, fontsize=8.3)
    axes[1].text(2.10, 4.0, "8.3%", ha="left", color=TEAL, fontsize=8.3)
    top_legend(fig, axes[0])
    save(fig, "costs")


def frontier_plot():
    """Ten homes, price ratio two. The line segment has exact slope -7/5."""
    points = list(frontier(4))
    part = [t for t in points if t["part"] == "segment"]
    arc = [t for t in points if t["part"] == "arc"] + [part[0]]
    val = part[-1]["worst"]
    fig, ax = plt.subplots(figsize=(3.48, 2.09))
    fig.subplots_adjust(left=0.162, right=0.956, bottom=0.23, top=0.948)
    axes_style(ax)
    for curve, col in [(arc, BLUE), (part, TEAL)]:
        x, y = zip(*[(p["avg"], p["worst"]) for p in curve])
        ax.plot(x, y, color=col, lw=1.8)
    q = capped()
    ax.plot([1.72, 2, 2], [q.lower, q.lower, 2.052], ls=(0, (3, 2)), lw=0.8, color=GRAY)
    for x, y, color in [
        (1.75, 2.75, BLUE),
        (part[0]["avg"], part[0]["worst"], TEAL),
        (2, q.lower, RED),
        (val, val, TEAL),
    ]:
        ax.plot(x, y, "o", color=color, mec="white", mew=0.55, ms=5, zorder=3)
    ax.text(1.769, 2.73, "Mean optimum", color=BLUE, va="center")
    ax.text(1.805, 2.146, r"Slope $-7/5$", color=TEAL, ha="center", fontsize=8.6)
    ax.annotate(
        "",
        xy=(1.972, 2.262),
        xytext=(1.86, 2.157),
        arrowprops=dict(arrowstyle="-", lw=0.6, color=TEAL),
    )
    ax.annotate(
        "Mean cap 2",
        xy=(2, q.lower),
        xytext=(2.032, 2.362),
        ha="center",
        fontsize=8.7,
        color=RED,
        arrowprops=dict(arrowstyle="-", lw=0.65, color=RED),
    )
    ax.text(2.071, 2.093, "Minimax", color=TEAL, ha="right", va="center")
    ax.set(
        xlabel=r"Mean variance $A$",
        ylabel=r"Worst variance $R$",
        xlim=(1.727, 2.12),
        ylim=(2.05, 2.80),
        xticks=[1.75, 1.85, 1.95, 2, 2.10],
        yticks=[2.1, 2.3, 2.5, 2.7],
    )
    save(fig, "frontier")


def convergence():
    fig, ax = plt.subplots(figsize=(3.48, 1.92))
    fig.subplots_adjust(left=0.178, right=0.967, bottom=0.244, top=0.836)
    axes_style(ax)
    for r, col, ls, m in [(3, BLUE, "-", "o"), (4, RED, "--", "s"), (6, TEAL, "-.", "^")]:
        h = list(bounds(r, 16))
        gap = [p["gap"] for p in h]
        ax.semilogy(
            range(len(gap)),
            gap,
            color=col,
            label=f"$r={r}$",
            lw=1.1,
            ms=3.3,
            ls=ls,
            marker=m,
            mfc="white",
            mew=0.85,
            markevery=2,
        )
    ax.set(
        xlim=(-0.35, 16.35),
        ylim=(2e-13, 1.3),
        xticks=[0, 4, 8, 12, 16],
        yticks=10.0 ** np.arange(-12, 1, 3),
        ylabel=r"Relative gap $H/L-1$",
        xlabel="Bisection steps",
    )
    ax.yaxis.set_minor_locator(mpl.ticker.NullLocator())
    top_legend(fig, ax)
    save(fig, "convergence")


def limits():
    fig, axes = plt.subplots(1, 2, figsize=(7.02, 2.18))
    fig.subplots_adjust(left=0.075, right=0.976, bottom=0.221, top=0.815, wspace=0.282)
    ax = axes[0]
    axes_style(ax)
    d = np.linspace(0.65, 2.45, 350)
    peak = np.sqrt(6) - 1
    ax.plot(d, (5 - d) * d / (1 + d), color=BLUE, lw=1.6)
    ax.plot([1, 2], [2, 2], "o", mfc="white", mec=INK, mew=1.0, ms=5)
    ax.plot([1, 2], [2, 2], ls="--", lw=0.7, color=GRAY, zorder=0)
    ax.plot(peak, peak * peak, "*", color=RED, ms=8)
    ax.text(peak + 0.06, 2.096, r"$d^\star=\sqrt{6}-1$", color=RED, va="bottom", fontsize=8.7)
    ax.text(1.5, 1.965, "One trial", ha="center", color=GRAY, fontsize=8.6)
    ax.set(
        xlim=(0.67, 2.4),
        ylim=(1.83, 2.148),
        xticks=[0.75, 1, 1.5, 2, 2.25],
        yticks=[1.85, 1.95, 2, 2.05, 2.1],
        ylabel=r"Information $I(d)$",
        xlabel=r"Projection mass $d$",
    )
    ax.set_title("(a) Five known unit variances", pad=5)
    ax = axes[1]
    axes_style(ax)
    z = np.linspace(2, 6, 151)
    for r, col, ls in [(2, BLUE, "-"), (3, TEAL, "--")]:
        y = [compare(4, r, val)["premium_pct"] for val in z]
        ax.plot(z, y, lw=1.55, color=col, ls=ls)
    for tau, p, col in [
        (np.sqrt(15), 20, BLUE),
        (np.sqrt(4 * (1 + np.sqrt(2)) - 1), 50 * (np.sqrt(2) - 1), TEAL),
    ]:
        ax.axhline(p, lw=0.7, ls=":", color=col)
        ax.plot(tau, p, "o", ms=4.4, color=col)
    ax.text(2.54, 18.25, "$r=2$", color=BLUE, ha="left")
    ax.text(4.92, 20.87, "$r=3$", color=TEAL, ha="center")
    ax.set(
        xlim=(1.97, 6.03),
        ylim=(15.85, 21.52),
        xticks=np.arange(2, 7),
        yticks=[16, 17, 18, 19, 20, 21],
        xlabel=r"Standard deviation cap $\tau$",
        ylabel="Mean increase (%)",
    )
    ax.set_title("(b) Four hidden labels, two price groups", pad=5)
    save(fig, "limits")


def arrow(ax, a, b, color, lw=1.5):
    ax.annotate(
        "",
        xy=b,
        xytext=a,
        arrowprops=dict(
            arrowstyle="-|>", color=color, shrinkA=0, shrinkB=0, lw=lw, mutation_scale=8
        ),
    )


def geometry():
    """Orthogonality, signed cancellation and the three-trial obstruction."""
    fig, axes = plt.subplots(1, 3, figsize=(7.02, 2.02))
    fig.subplots_adjust(left=0.015, right=0.98, bottom=0.052, top=0.818, wspace=0.18)
    for ax in axes:
        ax.set_aspect("equal")
        ax.axis("off")
    ax = axes[0]
    t = np.linspace(0, np.pi, 100)
    ax.plot(0.5 + 0.5 * np.cos(t), 0.5 * np.sin(t), color=RULE, lw=1.0)
    q = np.array([0.34, np.sqrt(0.34 * 0.66)])
    e = np.array([1.0, 0.0])
    arrow(ax, (0, 0), e, INK, 1.0)
    arrow(ax, (0, 0), q, BLUE)
    arrow(ax, q, e, RED)
    a = -0.08 * q / np.linalg.norm(q)
    b = 0.08 * (e - q) / np.linalg.norm(e - q)
    ax.plot(*(q + np.stack((a, a + b, b))).T, color=GRAY, lw=0.7)
    ax.text(0.019, 0.285, r"$\pi_i$", color=BLUE, fontsize=10)
    ax.text(0.714, 0.285, r"$e-\pi_i$", color=RED, fontsize=10)
    ax.text(1.015, -0.015, "$e$", va="center", fontsize=10)
    ax.text(0.5, -0.14, r"$w_i^\mathsf{T}u_i=0$", ha="center", va="center")
    ax.set(xlim=(-0.05, 1.13), ylim=(-0.23, 0.65))
    ax.set_title("(a) Removing private gains", pad=5)
    ax = axes[1]
    t = np.linspace(-np.pi / 2, np.pi / 2, 101)
    ax.plot(np.cos(t), np.sin(t), color=RULE, lw=1.0)
    ax.plot([0, 0], [-1, 1], color=RULE, lw=0.8)
    arrow(ax, [0, 0], [1.14, 0], GRAY, 0.7)
    for name, c, sign, col in zip(
        "ABCE", [2 * D_STAR / 3] * 2 + [D_STAR / 6] * 2, [1, -1, 1, -1], [BLUE, BLUE, TEAL, TEAL]
    ):
        x, y = np.sqrt(c), sign * np.sqrt(1 - c)
        arrow(ax, [0, 0], [x, y], col)
        ax.plot([x, x], [0, y], ls=":", lw=0.75, color=col)
        ax.text(x + 0.048, y + 0.06 * sign, name, color=col, va="center")
    ax.text(1.185, 0.005, "$e$", va="center")
    ax.text(-0.08, 0.50, "$+$", ha="right", va="center", color=GRAY)
    ax.text(-0.08, -0.50, "$-$", ha="right", va="center", color=GRAY)
    ax.set(xlim=(-0.34, 1.33), ylim=(-1.08, 1.08))
    ax.set_title("(b) Two mirror pairs", pad=4)
    ax = axes[2]
    p = design([1, 1, 3, 3], [2, 2, 2, 1])
    f = np.linalg.norm(p.W[:, 1:], axis=1) / np.linalg.norm(p.W, axis=1)
    a, b = f[0], f[-1]
    h = np.sqrt(a * a - ((b - a) / 2) ** 2)
    rect = [(-b / 2, 0), (-a / 2, h), (a / 2, h), (b / 2, 0), (-b / 2, 0)]
    for j in range(4):
        x, y = np.mean(rect[j : j + 2], axis=0)
        col = BLUE if j < 3 else TEAL
        arrow(ax, rect[j], rect[j + 1], col)
        offset = [(-0.095, 0), (0, 0.098), (0.095, 0), (0, -0.112)][j]
        ax.text(
            x + offset[0],
            y + offset[1],
            "$b$" if j < 3 else "$b'$",
            color=col,
            ha="center",
            va="center",
            fontsize=10,
        )
    ax.text(0, h * 0.46, r"$b<b'<3b$", ha="center", va="center", fontsize=9)
    ax.set(xlim=(-0.70, 0.70), ylim=(-0.23, h + 0.225))
    ax.set_title("(c) Two transverse axes", pad=5)
    save(fig, "geometry")


def patterns_plot():
    """Same prices and cap mean, different spreads. Both use the same B and C."""
    data = records("patterns")
    x, y, narrow, flat = [
        np.array([float(r[key]) for r in data])
        for key in ("price", "gain", "narrow_gain", "uniform_gain")
    ]
    star = np.argmax(y)
    fig, ax = plt.subplots(figsize=(3.47, 1.97))
    fig.subplots_adjust(left=0.152, right=0.962, bottom=0.235, top=0.95)
    axes_style(ax)
    ax.fill_between(x, y, flat, color="#eef3f8", zorder=-1)
    ax.axvline(x[star], lw=0.85, ls=(0, (3, 2)), color=GRAY)
    ax.plot(x, flat, color=RED, ls=(0, (4, 2)), lw=1.45)
    ax.plot(x, narrow, color=TEAL, ls=(0, (5, 1.1, 1, 1.1)), lw=1.45)
    ax.plot(x, y, color=BLUE, lw=1.9)
    ax.plot(x[star], y[star], "o", color=BLUE, mec="white", ms=5.3, zorder=3)
    ax.text(2.44, 18.27, "All caps 5", color=RED, fontsize=8.3, ha="center")
    ax.text(2.25, 12.35, "4.7, 4.9, 5.1, 5.3", color=TEAL, fontsize=8.3, ha="center")
    ax.annotate(
        "4.0433%",
        (x[star], y[star]),
        (1.93, 7.3),
        ha="left",
        color=BLUE,
        fontsize=8.4,
        arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.65),
    )
    ax.text(2.47, 2.15, "Caps 1, 1, 9, 9", color=BLUE, ha="center", fontsize=8.3)
    ax.set(
        xlim=(0.98, 3.02),
        ylim=(-0.6, 20.5),
        xticks=[1, x[star], 2, 2.5, 3],
        xticklabels=["1", r"$r_c$", "2", "2.5", "3"],
        yticks=[0, 4, 8, 12, 16],
        xlabel="Price ratio $r$",
        ylabel="Saving over better rule (%)",
    )
    save(fig, "patterns")


def study():
    data = records("many")
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.02, 2.22))
    fig.subplots_adjust(left=0.069, right=0.977, top=0.839, bottom=0.212, wspace=0.305)
    axes_style(left)
    axes_style(right)
    left.set_title("(a) Gain over the restricted menu", pad=5)
    left.axhline(5, color=GRAY, ls=(0, (3, 3)), lw=0.8)
    for family, label, color, style in [
        ("list", "List", BLUE, (0, (2, 1.5))),
        ("aligned", "Proportional", TEAL, (0, (5, 1.5))),
        ("shuffled", "Shuffled", RED, "-"),
    ]:
        values = sorted(float(row["saved_menu"]) for row in data if row["family"] == family)
        left.plot(np.arange(1, len(values) + 1), values, ls=style, color=color, lw=1.5, label=label)
    left.legend(
        loc="upper left", handlelength=2.1, handletextpad=0.5, labelspacing=0.23, fontsize=8.3
    )
    left.set(
        xlim=(0, 81),
        ylim=(-0.32, 10.25),
        xlabel="Rank within each group of 80",
        ylabel="Variance reduction (%)",
        xticks=[1, 20, 40, 60, 80],
        yticks=[0, 2.5, 5, 7.5, 10],
    )
    left.yaxis.set_major_formatter(mpl.ticker.StrMethodFormatter("{x:g}"))
    right.set_title("(b) Cone solver iterations", pad=5)
    sizes = sorted(set(int(r["k"]) for r in data))
    for j, k in enumerate(sizes):
        rows = [r for r in data if int(r["k"]) == k]
        values = [int(r["iterations"]) for r in rows]
        fallback = sum(r["sdp_status"] != "unused" for r in rows)
        a, lo, mid, hi, b = np.percentile(values, [0, 25, 50, 75, 100])
        right.plot([j, j], [a, b], color=BLUE, lw=1)
        right.hlines([a, b], j - 0.06, j + 0.06, color=BLUE, lw=1)
        right.vlines(j, lo, hi, color=BLUE, lw=7)
        right.plot(j, mid, "o", ms=4, mec=BLUE, mew=0.85, mfc="white", zorder=4)
        right.text(j, 8.55, f"{fallback}/60", color=RED, ha="center", fontsize=8.1)
    right.axhline(9.8, color=RULE, lw=0.65)
    right.text(
        0.03,
        0.94,
        "SDP calls per 60",
        transform=right.transAxes,
        color=RED,
        va="top",
        fontsize=8.2,
    )
    right.set(
        ylim=(7.75, 22.2),
        xlim=(-0.46, len(sizes) - 0.54),
        xticks=range(len(sizes)),
        xticklabels=sizes,
        yticks=[11, 13, 15, 17, 19, 21],
        xlabel="Inside meters $k$",
        ylabel="Iterations",
    )
    save(fig, "study")


def exposure():
    data = records("exposure")
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.02, 2.28))
    fig.subplots_adjust(left=0.075, right=0.975, top=0.833, bottom=0.215, wspace=0.32)
    axes_style(left)
    axes_style(right)
    rows = [r for r in data if r["method"] == "joint"]
    ids = np.arange(1, len(rows) + 1)
    charge = np.array([float(r["charge"]) for r in rows])
    power = np.array([float(r["power"]) for r in rows])
    left.bar(ids, 100 * charge, color=BLUE, width=0.72, label="Cost share")
    left.bar(ids, -100 * power / power.sum(), color=TEAL, width=0.72, label="Weight power")
    left.axhline(0, color=INK, lw=0.8)
    left.set(
        xlabel="Meter, ordered by increasing price",
        xticks=[1, 8, 16, 24, 32],
        xlim=(0.2, 32.8),
        ylabel="Share (%)",
    )
    left.yaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{abs(v):g}"))
    left.set_title("(a) Who acts and who reads?", pad=5)
    left.text(
        0.97,
        0.94,
        "Probe cost",
        color=BLUE,
        ha="right",
        va="top",
        transform=left.transAxes,
        fontsize=8.5,
    )
    left.text(
        0.69,
        0.04,
        "Squared weight",
        color=TEAL,
        ha="center",
        va="bottom",
        transform=left.transAxes,
        fontsize=8.4,
    )
    right.axvspan(0.5, 8.5, color="#eef2f8")
    for key, label, col, ls in [
        ("mean", "Mean", RED, (0, (2, 1.2))),
        ("prefix", "Prefix", BLUE, (0, (4, 2))),
        ("joint", "Joint", TEAL, "-"),
    ]:
        y = sorted([1000 * float(r["exposure"]) for r in data if r["method"] == key], reverse=True)
        right.step(ids, y, where="mid", color=col, ls=ls, lw=1.45, label=label)
    right.text(4.5, 0.47, "Top 8", ha="center", color=GRAY, fontsize=8.4)
    right.set_title("(b) Which shocks set the risk?", pad=5)
    right.set(
        xlim=(0.5, 32.6),
        ylim=(-0.16, 5.57),
        xticks=[1, 8, 16, 24, 32],
        yticks=range(6),
        xlabel="Rank within each design",
        ylabel=r"Extra variance ($\times 10^{-3}$)",
    )
    right.legend(
        loc="upper right", fontsize=8.3, handlelength=2.1, handletextpad=0.55, labelspacing=0.25
    )
    save(fig, "exposure")


def protection():
    """Cost under the mean, saving over the menu, and a two-trial bound."""
    data = records("many")
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.02, 2.54), width_ratios=[1.18, 1])
    fig.subplots_adjust(left=0.066, right=0.968, top=0.85, bottom=0.215, wspace=0.32)
    axes_style(left)
    axes_style(right)
    left.set_title("(a) What does protection cost?", pad=5)
    for f, name, marker, color in [
        ("list", "List", "o", BLUE),
        ("aligned", "Proportional", "^", TEAL),
        ("shuffled", "Shuffled", "s", RED),
    ]:
        rows = [r for r in data if r["family"] == f]
        lo, hi, y = (
            np.array([float(r[key]) for r in rows])
            for key in ("paid_min", "paid_max", "saved_menu")
        )
        left.hlines(y, lo, hi, color=color, lw=1.1)
        left.scatter(
            lo,
            y,
            s=9.5,
            marker=marker,
            facecolors="none",
            edgecolors=color,
            linewidths=0.65,
            label=name,
            zorder=3,
        )
    left.set(
        xlim=(-0.3, 20),
        ylim=(-0.45, 10.4),
        xticks=[0, 5, 10, 15, 20],
        yticks=[0, 2.5, 5, 7.5, 10],
        ylabel="Saving over menu (%)",
        xlabel="Increase in mean variance (%)",
    )
    left.yaxis.set_major_formatter(mpl.ticker.StrMethodFormatter("{x:g}"))
    left.legend(
        loc="upper left",
        fontsize=8.1,
        handlelength=1,
        handletextpad=0.25,
        borderpad=0.1,
        labelspacing=0.23,
    )
    right.set_title("(b) What can a third trial save?", pad=5)
    sizes = sorted(set(int(r["k"]) for r in data))
    groups = [[float(r["third_upper"]) for r in data if int(r["k"]) == k] for k in sizes]
    top, center = np.max(groups, axis=1), np.median(groups, axis=1)
    j = np.arange(len(sizes))
    right.set_yscale("log")
    right.vlines(j, center, top, lw=1.4, color=RULE)
    right.plot(j, top, ls="none", marker="D", color=RED, ms=4.5, label="Maximum")
    right.plot(j, center, ls="none", marker="o", color=BLUE, ms=4.8, label="Median")
    for i, t in enumerate(top):
        right.annotate(
            f"{t:.3g}",
            (i, t),
            xytext=(0, 5),
            textcoords="offset points",
            ha="center",
            color=RED,
            fontsize=8.3,
        )
    right.set(
        xticks=j,
        xticklabels=sizes,
        xlim=(-0.4, 3.52),
        ylim=(1e-5, 0.98),
        xlabel="Inside meters $k$",
        ylabel="Upper bound on saving (%)",
    )
    right.yaxis.set_minor_locator(mpl.ticker.NullLocator())
    right.legend(
        loc="lower left",
        fontsize=8.1,
        handlelength=1,
        handletextpad=0.27,
        labelspacing=0.3,
        borderpad=0.1,
    )
    save(fig, "protection")


def role_plot():
    """The 32-meter KKT certificate and the top-eight adversary."""
    data = records("roles32")
    rows = [r for r in data if r["method"] == "joint"]
    x = np.arange(1, len(rows) + 1)
    cost, base, q, c = (np.array([float(r[s]) for r in rows]) for s in ("price", "base", "q", "c"))
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.02, 2.25), width_ratios=[1.15, 1])
    fig.subplots_adjust(left=0.063, right=0.968, bottom=0.208, top=0.865, wspace=0.31)
    for a in (ax, bx):
        axes_style(a)
        a.set_xticks([1, 8, 16, 24, 32])
    mixed = (c > 0) & (c < 1)
    rho = np.median((q / cost)[mixed])
    ax.set_title("(a) Which meters take both roles?", pad=5)
    ax.set(
        xlim=(0.25, 32.75),
        ylim=(0, 6.35),
        yticks=[0, 2, 4, 6],
        ylabel="Variance / price",
        xlabel="Meter, by increasing price",
    )
    ax.axhline(rho, color=RED, lw=0.75, ls=(0, (3, 2)))
    ax.vlines(x, base / cost, q / cost, color="#96a4b4", lw=1.05)
    ax.plot(x, base / cost, "_", color=GRAY, ms=4, markeredgewidth=0.7)
    for use, label, marker, color in [
        (c == 0, "Probe only", "^", BLUE),
        (mixed, "Both", "D", RED),
        (c == 1, "Read only", "o", TEAL),
    ]:
        ax.plot(
            x[use],
            (q / cost)[use],
            marker=marker,
            ms=4.1,
            lw=0,
            label=f"{label} ({use.sum()})",
            mfc=color,
            mec="white",
            mew=0.38,
        )
    ax.legend(
        loc="upper right",
        handlelength=1.1,
        labelspacing=0.25,
        handletextpad=0.3,
        borderpad=0.15,
        fontsize=8.3,
    )
    ax.text(30.2, rho + 0.18, r"$\rho$", color=RED, fontsize=10)
    bx.set_title("(b) How much risk can eight shocks add?", pad=5)
    bx.set(
        xlim=(0.5, 32.5),
        ylim=(-0.09, 2.59),
        yticks=[0, 0.5, 1, 1.5, 2, 2.5],
        ylabel=r"$\Delta_i \Vert w_i\Vert^2$ ($\times 10^{-3}$)",
        xlabel="Rank within each design",
    )
    bx.yaxis.set_major_formatter(mpl.ticker.StrMethodFormatter("{x:g}"))
    bx.axvspan(0.5, 8.5, color="#eaf0f8")
    bx.text(4.5, 0.23, "Top 8", ha="center", fontsize=8.5, color=GRAY)
    for key, label, color, style in [
        ("prefix", "Prefix", GRAY, (0, (1.3, 1.3))),
        ("one", "Best single", BLUE, (0, (4, 1.5))),
        ("joint", "Joint", TEAL, "-"),
    ]:
        y = sorted((1e3 * float(r["exposure"]) for r in data if r["method"] == key), reverse=True)
        bx.step(x, y, where="mid", lw=1.32, color=color, label=label, ls=style)
    bx.legend(
        loc="upper right",
        fontsize=8.2,
        handlelength=1.6,
        handletextpad=0.4,
        labelspacing=0.23,
        borderpad=0.02,
    )
    top = np.array([1e3 * float(r["exposure"]) for r in rows])
    tied = np.count_nonzero(np.isclose(top, top.max(), rtol=1e-9, atol=1e-12))
    bx.annotate(
        f"{tied} tied",
        xy=(tied, top.max()),
        xytext=(tied - 6, top.max() - 0.51),
        color=TEAL,
        ha="center",
        fontsize=8.7,
        arrowprops=dict(arrowstyle="-", lw=0.68, color=TEAL, shrinkB=2),
    )
    save(fig, "roles")


def performance():
    """Show every bisection iteration and the effect of charging for each trial."""
    trace = records("thresholds")
    data = records("rates")
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.02, 2.34))
    fig.subplots_adjust(left=0.088, right=0.982, top=0.872, bottom=0.215, wspace=0.33)
    for a in (ax, bx):
        axes_style(a)
    ax.set_title("(a) Convergence of the cone bounds", pad=5)
    ax.set(
        xlim=(1, 32),
        ylim=(1e-12, 5),
        xticks=[1, 8, 16, 24, 32],
        yscale="log",
        ylabel="Relative gap",
        xlabel="Bisection step",
    )
    ax.set_yticks([1, 1e-4, 1e-8, 1e-12])
    ax.yaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax.axhline(1e-8, color=GRAY, ls=(0, (2, 2)), lw=0.82)
    for k, col, ls in [
        (16, BLUE, "-"),
        (32, RED, (0, (4, 1.6))),
        (64, TEAL, (0, (1.5, 1.3))),
        (128, "#725491", (0, (6, 1, 1.2, 1))),
    ]:
        y = [float(r["worst"]) for r in trace if int(r["k"]) == k][:32]
        ax.plot(range(1, 33), y, color=col, lw=1.2, ls=ls, label=f"$k={k}$")
    ax.legend(
        ncols=2,
        columnspacing=0.8,
        loc="lower left",
        fontsize=8.0,
        handlelength=1.7,
        labelspacing=0.23,
        handletextpad=0.32,
        borderpad=0.07,
        bbox_to_anchor=(0, 0.012),
    )
    bx.set_title("(b) When do two trials pay?", pad=5)
    bx.set(
        ylim=(-2.5, 84),
        xlim=(0, 8),
        xticks=[0, 1, 2, 3, 4, 5, 6, 7, 8],
        yticks=[0, 20, 40, 60, 80],
        ylabel="Cases choosing two (of 80)",
        xlabel="Fee per trial (% of single-trial effort)",
    )
    bx.axvline(2, lw=0.72, color=GRAY, ls=(0, (2, 2)))
    for family, name, col, ls, mark in [
        ("aligned", "Proportional", BLUE, (0, (4, 1.4)), "s"),
        ("shuffled", "Shuffled", TEAL, "-", "o"),
    ]:
        part = [r for r in data if r["family"] == family]
        xs = np.sort([float(r["fee_two_until"]) for r in part])
        assert max(float(r["fee_two_from"]) for r in part) < 0.2
        x = np.r_[0.2, xs[xs >= 0.2], 8.0]
        y = np.array([(xs > v).sum() for v in x])
        bx.step(x, y, where="post", lw=1.32, label=name, color=col, ls=ls)
        value = sum(r["fee2"] == "two" for r in part)
        bx.plot(2, value, marker=mark, color=col, ms=4.3, mec="white", mew=0.45)
        bx.annotate(
            str(value),
            (2, value),
            xytext=(4, 4) if family == "shuffled" else (-5, -10),
            ha="left" if family == "shuffled" else "right",
            textcoords="offset points",
            fontsize=8.3,
            color=col,
        )
    bx.legend(
        loc="upper right", fontsize=8.5, labelspacing=0.26, borderpad=0.16, handletextpad=0.38
    )
    save(fig, "performance")


def scaling():
    """A family with an exact second-trial gain and bounds from feasible greedy designs."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.02, 2.42))
    fig.subplots_adjust(left=0.075, right=0.977, top=0.862, bottom=0.209, wspace=0.34)
    for a in (ax, bx):
        axes_style(a)
        a.set_xscale("log", base=2)
        a.set_xlabel("Inside meters")
    ax.set_title("(a) From one trial to two", pad=5)
    ax.set(ylabel="Exact saving (%)", ylim=(-0.4, 29.5), xlim=(3.5, 4700))
    ax.set_xticks([4, 16, 64, 256, 1024, 4096], ["4", "16", "64", "256", "1024", "4096"])
    sizes = 2 ** np.arange(2, 13)
    values = []
    for k in sizes:
        j = np.arange(1, k)
        best_one = min((1 + (j + 4 * np.minimum(j, k // 4)) / j**2) / (k - j))
        best_two = ((np.sqrt(2) + np.sqrt(2 + k)) / k) ** 2
        values.append(100 * (1 - best_two / best_one))
    ax.plot(sizes, values, color=BLUE, marker="o", ms=3.7, lw=1.24, label="One reference")
    gain = 20 * (3 - np.sqrt(3))
    ax.axhline(gain, color=TEAL, lw=1.24, ls=(0, (4, 1.6)))
    ax.text(280, 26.45, r"$n=k/4$   25.36%", color=TEAL, fontsize=8.4, ha="center")
    ax.text(55, 14.8, r"$n=1$", color=BLUE, fontsize=8.8, ha="right")
    bx.set_title("(b) Room to improve on two trials", pad=5)
    bx.set(yscale="log", ylabel="Largest upper bound (%)", ylim=(1e-3, 24), xlim=(14, 146))
    sizes = [16, 32, 64, 128]
    bx.set_xticks(sizes, [str(x) for x in sizes])
    bx.set_yticks([0.001, 0.01, 0.1, 1, 10], ["0.001", "0.01", "0.1", "1", "10"])
    bx.yaxis.set_minor_locator(mpl.ticker.NullLocator())
    data = records("rates")
    for key, label, color, marker, style in [
        ("longest_bound", "Longest edge", GRAY, "s", (0, (3, 1.6))),
        ("greedy_gap", "Greedy signs", TEAL, "o", "-"),
    ]:
        bound = [max(float(r[key]) for r in data if int(r["k"]) == k) for k in sizes]
        bx.plot(sizes, bound, marker=marker, ls=style, lw=1.32, ms=4, color=color, label=label)
    bx.legend(loc="lower left", fontsize=8.5, labelspacing=0.26, handletextpad=0.38)
    save(fig, "scaling")


def baselines():
    """How much does a stronger one-trial comparator change the result?"""
    data = records("comparison")
    fig, axs = plt.subplots(1, 2, figsize=(7.02, 2.62), sharey=True)
    fig.subplots_adjust(left=0.073, right=0.982, top=0.765, bottom=0.19, wspace=0.1)
    for ax, family, title in zip(
        axs, ("aligned", "shuffled"), ("(a) Proportional", "(b) Shuffled")
    ):
        axes_style(ax)
        part = [r for r in data if r["family"] == family]
        ax.set_title(title, pad=5)
        ax.set(
            xlim=(1, 80),
            xticks=[1, 20, 40, 60, 80],
            xlabel="Rank within each comparison",
            ylim=(-0.6, 24.7),
            yticks=[0, 5, 10, 15, 20],
        )
        ax.axhline(5, ls=(0, (2, 2)), color="#7f8c9b", lw=0.86)
        for key, label, col, style in [
            ("vs_half", "Fixed half", GRAY, (0, (2, 1.6))),
            ("vs_prefix", "Optimized prefix", BLUE, (0, (4, 1.8))),
            ("vs_single_low", "Best single trial", TEAL, "-"),
        ]:
            y = sorted(float(r[key]) for r in part)
            ax.plot(range(1, 81), y, lw=1.42, color=col, ls=style, label=label)
        ax.text(
            5,
            20.4,
            f"{sum(float(r['vs_single_low']) > 5 for r in part)} of 80 above 5%\nvs. best single trial",
            va="top",
            ha="left",
            color=TEAL,
            fontsize=8.8,
        )
    axs[0].set_ylabel("Saving in worst variance (%)")
    top_legend(fig, axs[0])
    save(fig, "baselines")


if __name__ == "__main__":
    data_dir = OUT.parent / "results"
    if not (data_dir / "many.csv").exists():
        from many import trials, write

        write(data_dir / "many.csv", list(trials()))
    if not all((data_dir / f"{name}.csv").exists() for name in ("exposure", "patterns")):
        generate()
    if not all(
        (data_dir / f"{name}.csv").exists() for name in ("roles32", "comparison", "thresholds")
    ):
        from comparison import run

        run()
    if not (data_dir / "rates.csv").exists():
        from audit.rates import main

        main()
    with mpl.rc_context(STYLE):
        feeders()
        geometry()
        costs()
        frontier_plot()
        limits()
        convergence()
        patterns_plot()
        study()
        exposure()
        protection()
        role_plot()
        performance()
        baselines()
        scaling()
    print("Fourteen figures written as PDF, editable SVG and 600 dpi PNG.")
