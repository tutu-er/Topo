"""Recompute the paper figures. Run 'python figures.py' next to robust.py."""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

from robust import probes, solve, weights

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


def note(ax, pt, label, offset, ha="center", va="top"):
    ax.annotate(label, pt, xytext=offset, textcoords="offset points", ha=ha, va=va, color=BLUE)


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


def weight_maps():
    """All three matrices share one scale. Gray cells are excluded."""
    sd = [1, 1, 3, 3]
    names = list("ABCE")
    cmap = LinearSegmentedColormap.from_list("weight", ["#f4f9f8", "#9bd4cf", "#187a8a", "#103461"])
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
            edges, edges, data, vmin=0, vmax=18, cmap=cmap, edgecolors="white", linewidth=0.8
        )
        ax.invert_yaxis()
        ax.set_aspect("equal")
        for (i, j), val in np.ndenumerate(Z):
            if i == j:
                ax.plot([j - 0.13, j + 0.13], [i + 0.13, i - 0.13], color="#8595a4", lw=0.7)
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
    bar = fig.colorbar(im, cax=fig.add_axes([0.915, 0.19, 0.014, 0.668]), ticks=[0, 6, 12, 18])
    bar.set_label("Weight (%)", labelpad=2)
    bar.outline.set_visible(False)
    bar.solids.set_rasterized(False)
    bar.solids.set_edgecolor("face")
    bar.ax.tick_params(length=2, width=0.5)
    save(fig, "weights")


def savings(tau, ell, n, baseline):
    sd = [1] * (4 - ell) + [tau] * ell
    base = solve(sd, baseline, n)[1][-1, 1]
    pair = solve(sd, "pair", n)[1][-1, 1]
    return 100 * (1 - pair / base)


def sensitivity():
    """The left panel varies the inside profile, the right the reference precision."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.08, 2.32))
    fig.subplots_adjust(left=0.075, right=0.98, bottom=0.203, top=0.756, wspace=0.27)
    counts, refs = np.arange(5), 2 ** np.arange(5)
    right.set_xscale("log", base=2)
    for tau, color, mark, ls in [(2, TEAL, "^", ":"), (3, BLUE, "o", "-"), (4, RED, "s", "--")]:
        ys = [savings(tau, ell, 1, "fixed") for ell in counts]
        zs = [savings(tau, 2, n, "meter") for n in refs]
        for ax, xx, yy in [(left, counts, ys), (right, refs, zs)]:
            ax.plot(
                xx,
                yy,
                ls,
                color=color,
                lw=1.3,
                marker=mark,
                ms=4.5,
                mfc=color if tau == 3 else "white",
                mew=0.95,
                label=rf"$\tau={tau}$",
            )
        if tau == 3:
            note(left, (2, ys[2]), f"{ys[2]:.2f}%", (0, -9))
            right.plot([1, 1], [zs[0] - 0.42, zs[0] - 1.23], color=BLUE, lw=0.6)
            note(right, (1, zs[0]), f"{zs[0]:.2f}%", (-2, -21), "left", "center")
    left.set(xticks=counts, ylim=(-3, 67), yticks=[0, 20, 40, 60], xlabel=r"Noisier meters $\ell$")
    right.set_xticks(refs, labels=refs)
    right.set(ylim=(-0.45, 8.6), yticks=[0, 2, 4, 6, 8], xlabel=r"Reference meters $n$")
    for ax, title in [
        (left, r"(a) Pair vs. fixed  ($n=1$)"),
        (right, r"(b) Pair vs. meter  ($\ell=2$)"),
    ]:
        axes_style(ax)
        ax.set_ylabel("Energy saved (%)")
        ax.set_title(title, pad=5)
        ax.margins(x=0.04)
    top_legend(fig, left)
    save(fig, "sensitivity")


def profile():
    """Show the cost of changing the probes with each weighting rule refitted."""
    fig, axes = plt.subplots(1, 2, figsize=(7.08, 2.4))
    fig.subplots_adjust(left=0.084, right=0.98, bottom=0.21, top=0.75, wspace=0.3)
    rho = np.linspace(0, 0.7, 141)
    for ax, k, title in zip(axes, (2, 4), ("(a) Six homes", "(b) Ten homes")):
        axes_style(ax)
        sd = [1, 3] * (k // 2)
        C = np.diag(np.square(sd)) + 1
        shares = (1 + (k - 1) * rho) / k
        for rule, label, color, ls in [
            ("fixed", "Fixed", RED, "--"),
            ("meter", "By meter", TEAL, ":"),
            ("pair", "By pair", BLUE, "-"),
        ]:
            if k == 2 and rule == "meter":
                continue  # by meter and by pair coincide here
            energy = []
            for x in shares:
                Z = weights(sd, x, rule)
                W = np.linalg.solve(probes(k, x), Z.T).T
                energy.append(16 * np.sum(W * (C @ W)))
            ax.plot(rho, energy, ls, lw=1.4, color=color, label=label)
            x, bounds = solve(sd, rule)
            pt = ((k * x - 1) / (k - 1), 16 * bounds[-1, 1])
            ax.plot(*pt, "o", ms=4.2, color=color, mec="white", mew=0.6)
            if rule == "pair":
                note(ax, pt, f"{pt[1]:.2f}", (0, -6))
        ax.set_title(title, pad=5)
        ax.set(
            xlabel=r"Probe correlation $\rho$",
            ylabel=r"Required energy $B/\sigma^2$",
            xlim=(-0.015, 0.716),
            xticks=[0, 0.2, 0.4, 0.6],
            ylim=(28, 182) if k == 2 else (8, 45),
        )
    top_legend(fig, axes[1])
    save(fig, "profile")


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
        sensitivity()
        profile()
        convergence()
    print(f"Saved PDF, SVG and 600 dpi PNG files in {OUT}.")
