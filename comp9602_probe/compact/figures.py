"""Recompute the paper figures. Run 'python figures.py' next to robust.py."""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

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


if __name__ == "__main__":
    with mpl.rc_context(STYLE):
        feeders()
        geometry()
        costs()
        frontier_plot()
        limits()
        convergence()
    print("Six figures written as PDF, editable SVG and 600 dpi PNG.")
