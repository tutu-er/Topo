"""Recompute the paper figures. Run 'python figures.py' next to robust.py."""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

from robust import early, solve, weights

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
    for ax, labels, title in zip(
        axes, ["ABC", "ABCED"], ["(a) Six homes", "(b) Ten homes"]
    ):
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


def weight_maps():
    """All three matrices share one scale. Gray cells are excluded."""
    sd = [1, 1, 3, 3]
    names = list("ABCE")
    cmap = LinearSegmentedColormap.from_list(
        "weight", ["#f4f9f8", "#9bd4cf", "#187a8a", "#103461"]
    )
    cmap.set_bad("#edf0f3")
    fig, axes = plt.subplots(1, 3, figsize=(7.08, 2.32))
    fig.subplots_adjust(left=0.068, bottom=0.19, right=0.91, top=0.858, wspace=0.25)
    for ax, rule, title in zip(
        axes, ["fixed", "meter", "pair"], ["(a) Fixed", "(b) By meter", "(c) By pair"]
    ):
        x, _ = solve(sd, rule)
        Z = 100 * weights(sd, x, rule)
        data = np.ma.array(Z, mask=np.eye(4, dtype=bool))
        edges = np.arange(5) - 0.5
        im = ax.pcolormesh(
            edges,
            edges,
            data,
            vmin=0,
            vmax=18,
            cmap=cmap,
            edgecolors="white",
            linewidth=0.8,
        )
        ax.invert_yaxis()
        ax.set_aspect("equal")
        for (i, j), val in np.ndenumerate(Z):
            if i == j:
                ax.plot(
                    [j - 0.13, j + 0.13], [i + 0.13, i - 0.13], color="#8595a4", lw=0.7
                )
            else:
                ax.text(
                    j,
                    i,
                    f"{val:.1f}",
                    color="white" if val >= 11 else INK,
                    ha="center",
                    va="center",
                    fontsize=9.2,
                )
        ax.set_xticks(range(4), labels=names)
        ax.set_yticks(range(4), labels=names)
        ax.tick_params(which="both", length=0)
        ax.spines[:].set_visible(False)
        ax.set_title(title, pad=5)
        ax.set_xlabel("Probed lateral $j$", labelpad=2)
    axes[0].set_ylabel("Measuring lateral $i$", labelpad=2)
    bar = fig.colorbar(
        im, cax=fig.add_axes([0.915, 0.19, 0.014, 0.668]), ticks=[0, 6, 12, 18]
    )
    bar.set_label("Weight (%)", labelpad=2)
    bar.outline.set_visible(False)
    bar.solids.set_rasterized(False)
    bar.solids.set_edgecolor("face")
    bar.ax.tick_params(length=2, width=0.5)
    save(fig, "weights")


def projection():
    """Each listener splits e into two perpendicular vectors. Then normalize."""
    U, W, _ = early([1, 1, 3, 3])
    fig, (ax, left, right) = plt.subplots(
        1, 3, figsize=(7.08, 2.20), width_ratios=[1.25, 1, 1]
    )
    fig.subplots_adjust(left=0.012, right=0.99, bottom=0.138, top=0.83, wspace=0.3)
    t = np.linspace(0, 2 * np.pi, 401)
    ax.plot((1 + np.cos(t)) / 2, np.sin(t) / 2, color="#a6b6c2", lw=0.8)
    ax.plot([0, 1], [0, 0], ls="--", color=GRAY, lw=0.8)
    ax.text(-0.045, 0, "$0$", va="center", ha="right")
    ax.text(1.05, 0, "$e$", va="center", ha="left")
    e = np.array([1, 0])
    for lab, sign in [("A", -1), ("B", 1)]:
        r = (np.sqrt(5) - 1) / 2
        p = np.array([r, sign * np.sqrt(r * (1 - r))])
        for start, end, color in [(0 * e, p, BLUE), (p, e, RED)]:
            ax.annotate(
                "",
                end,
                start,
                arrowprops=dict(
                    arrowstyle="-|>",
                    shrinkA=0,
                    shrinkB=0,
                    lw=1.3,
                    color=color,
                    mutation_scale=9,
                ),
            )
        a, b = -p / np.linalg.norm(p), (e - p) / np.linalg.norm(e - p)
        ax.plot(*(p + 0.064 * np.array([a, a + b, b])).T, color=GRAY, lw=0.75)
        ax.text(
            0.205, 0.315 * sign, rf"$p_{{{lab}}}$", color=BLUE, ha="center", va="center"
        )
        ax.text(
            1.04, 0.33 * sign, rf"$e-p_{{{lab}}}$", color=RED, ha="center", va="center"
        )
    ax.set_title("(a) Two trials", pad=6)
    ax.set(xlim=(-0.16, 1.27), ylim=(-0.53, 0.53), aspect="equal")
    ax.axis("off")
    cmap = LinearSegmentedColormap.from_list("sign", ["#b13a20", "#f2f4f6", "#10518c"])
    for sub, data, title in [
        (left, U, "(b) Probes $U$"),
        (right, W, "(c) Readout $W$"),
    ]:
        sub.pcolormesh(
            np.arange(3),
            np.arange(5),
            data,
            cmap=cmap,
            vmin=-0.61,
            vmax=0.61,
            edgecolors="white",
            linewidth=1.0,
        )
        sub.set_xticks([0.5, 1.5], ["Trial 1", "Trial 2"])
        sub.set_yticks(np.arange(4) + 0.5, list("ABCE"))
        sub.tick_params(length=0, pad=4)
        sub.invert_yaxis()
        sub.spines[:].set_visible(False)
        for (i, j), z in np.ndenumerate(data):
            label = "0" if z == 0 else f"{z:.3f}".replace("-", "−")
            sub.text(
                j + 0.5,
                i + 0.5,
                label,
                ha="center",
                va="center",
                color="white" if abs(z) > 0.44 else INK,
                fontsize=9.0,
            )
        sub.set_title(title, pad=6)
    save(fig, "projection")


def coverage():
    """Compare attainable precision to a perfect-profile bound and show its threshold."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.08, 2.52))
    fig.subplots_adjust(left=0.073, right=0.985, bottom=0.193, top=0.844, wspace=0.28)
    d = np.linspace(0, 4, 401)
    D = np.minimum(d, 2) + np.maximum(d - 2, 0) / 9
    info = (4 - d) * D / (1 + D)
    clean = (4 - d) * d / (1 + d)
    a.plot(d, clean, "--", lw=1.1, color=GRAY, label="All precise", zorder=2)
    a.plot(d, info, lw=1.7, color=BLUE, label="Two precise", zorder=3)
    a.fill_between(d, info, clean, color="#e2ebf2", zorder=1)
    a.scatter(
        [1, 2, 3],
        info[[100, 200, 300]],
        facecolors="white",
        edgecolors=BLUE,
        linewidths=1.1,
        s=21,
        zorder=4,
    )
    h = np.sqrt(5) - 1
    a.plot(h, h**2, marker="*", ms=9.4, color=RED, mec="white", mew=0.55, zorder=5)
    a.plot([h, h], [0, h**2], color=RED, lw=0.6, ls=(0, (2, 3)))
    for count, label, x, y in [
        (1, "1 reader", 0.80, 0.84),
        (2, "2 readers", 2.01, 0.84),
    ]:
        a.annotate(
            label,
            xy=(count, info[count * 100]),
            xytext=(x, y),
            ha="center",
            color=INK,
            fontsize=8.2,
            arrowprops=dict(arrowstyle="-", color=GRAY, lw=0.65, shrinkB=4),
        )
    a.text(h + 0.08, 0.33, r"$d_\star=\sqrt{5}-1$", color=RED, fontsize=8.5)
    a.text(3.04, 1.125, "All precise", ha="center", color=GRAY, fontsize=8.3)
    a.text(2.80, 0.62, "Two precise", ha="right", color=BLUE, fontsize=8.3)
    a.set(
        xlim=(0, 4),
        ylim=(0, 1.7),
        xticks=range(5),
        yticks=[0, 0.5, 1, 1.5],
        xlabel=r"Sum of squared projections $d$",
        ylabel=r"Inverse variance $I(d)$",
    )
    a.set_title("(a) Ten homes, early labels", pad=6)
    k = np.arange(3, 25)
    for n, marker, color in [(4, "s", TEAL), (1, "o", BLUE)]:
        m = np.array(
            [next(j for j in range(1, i + 1) if i * n <= 2 * j * n + j * j) for i in k]
        )
        b.step(k, m, where="mid", lw=1.15, color=color, label=rf"$n={n}$")
        b.plot(
            k,
            m,
            ls="",
            marker=marker,
            ms=3.3,
            mew=0.75,
            mec=color,
            mfc=color if n == 1 else "white",
        )
    b.plot([8, 9], [2, 3], ls="", marker="o", ms=5.6, mew=0.9, mec="white", mfc=RED)
    b.text(7.85, 1.40, "8", color=RED, ha="center", fontsize=8)
    b.text(9.35, 2.39, "9", color=RED, ha="center", fontsize=8)
    b.text(18.94, 6.36, r"$n=4$", ha="center", color=TEAL)
    b.text(20.5, 3.36, r"$n=1$", ha="center", color=BLUE)
    b.set(
        xlim=(2.5, 24.5),
        ylim=(0.7, 7.6),
        xticks=[3, 6, 9, 12, 15, 18, 21, 24],
        yticks=range(1, 8),
        xlabel=r"Inside laterals $k$",
        ylabel="Minimum precise meters",
    )
    b.set_title("(b) Matching the all-precise bound", pad=6)
    for ax in (a, b):
        axes_style(ax)
    save(fig, "coverage")


def information():
    """The only change between lines is when the assignment is known."""
    fig, axes = plt.subplots(1, 2, figsize=(7.08, 2.55))
    fig.subplots_adjust(left=0.083, right=0.985, bottom=0.191, top=0.751, wspace=0.288)
    tau = np.linspace(1, 4, 121)
    for k, ax in zip([2, 4], axes):
        axes_style(ax)
        values = []
        for t in tau:
            sd = [1, t] * (k // 2)
            values.append(
                [solve(sd, "fixed")[1][-1, 1], solve(sd)[1][-1, 1], early(sd)[2]]
            )
        series = 16 * np.array(values).T
        ax.axvline(3, color=RULE, lw=0.8, ls=(0, (2, 3)))
        for y, color, ls, marker, name in zip(
            series,
            (GRAY, BLUE, TEAL),
            ("--", "-", "-."),
            ("s", "o", "^"),
            ("No labels", "Late labels", "Early labels"),
        ):
            ax.plot(tau, y, ls=ls, color=color, lw=1.5, label=name)
            val = y[np.argmin(np.abs(tau - 3))]
            ax.plot(3, val, marker=marker, ms=5.0, mfc=color, mec="white", mew=0.65)
            ax.annotate(
                f"{val:.2f}",
                (3, val),
                xytext=(-5, -4 if color == TEAL else 4),
                textcoords="offset points",
                ha="right",
                va="top" if color == TEAL else "bottom",
                color=color,
                bbox=dict(facecolor="white", edgecolor="none", pad=0.35),
                fontsize=8.1,
            )
        ax.set_title(f"({'a' if k == 2 else 'b'}) {2 * k + 2} homes", pad=4)
        ax.set(
            xlim=(0.965, 4.045),
            xticks=[1, 1.5, 2, 2.5, 3, 3.5, 4],
            ylim=(0, 164) if k == 2 else (0, 45),
            yticks=[0, 40, 80, 120, 160] if k == 2 else [0, 10, 20, 30, 40],
            xlabel=r"Standard deviation cap $\tau$",
            ylabel=r"Energy $B/\sigma^2$",
        )
    top_legend(fig, axes[0])
    save(fig, "information")


def convergence():
    fig, ax = plt.subplots(figsize=(3.48, 2.03))
    fig.subplots_adjust(left=0.196, right=0.974, bottom=0.235, top=0.94)
    axes_style(ax)
    for k, color, mark, ls in [(2, BLUE, "o", "-"), (4, RED, "s", "--")]:
        _, bounds = solve([1, 3] * (k // 2))
        lo, hi = bounds.T
        ax.semilogy(
            (hi - lo) / lo,
            ls,
            lw=1.2,
            marker=mark,
            ms=4,
            color=color,
            mfc="white" if k == 4 else color,
            label=f"{2 * k + 2} homes",
        )
    ax.axhline(1e-12, color=GRAY, lw=0.8, ls=(0, (2.8, 2)))
    ax.text(0.045, 2.3e-12, "Tolerance", fontsize=8, color=GRAY)
    ax.set(
        xlim=(-0.09, 4.09),
        xticks=range(5),
        ylim=(1.0e-17, 21),
        yticks=10.0 ** np.arange(-16, 1, 4),
        xlabel="Energy-share updates",
        ylabel="Relative variance gap",
    )
    ax.legend(loc="upper right", borderaxespad=0.22, handlelength=1.8)
    save(fig, "convergence")


if __name__ == "__main__":
    with mpl.rc_context(STYLE):
        feeders()
        weight_maps()
        projection()
        coverage()
        information()
        convergence()
    print(f"Saved PDF, SVG and 600 dpi PNG files in {OUT}.")
