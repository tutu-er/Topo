"""Vector figures from the stored runs. Run last, after all case studies."""

import csv
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from cases import benchmark

HERE = Path(__file__).resolve().parent
DATA, OUT = HERE / "results", HERE / "figures"
INK, BLUE, RED, TEAL = "#192c42", "#22559c", "#bb4718", "#047267"
GRAY, RULE = "#516376", "#d3dee5"
STYLE = {
    "font.family": "STIXGeneral",
    "mathtext.fontset": "stix",
    "font.size": 9,
    "axes.labelsize": 9,
    "axes.linewidth": 0.55,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": GRAY,
    "axes.labelcolor": INK,
    "text.color": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "xtick.labelsize": 8.4,
    "ytick.labelsize": 8.4,
    "legend.frameon": False,
    "legend.fontsize": 8.4,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "svg.hashsalt": "nested-feeders",
}


def table(file):
    with (DATA / (file + ".csv")).open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def save(fig, name):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / (name + ".pdf"), metadata={"CreationDate": None})
    fig.savefig(OUT / (name + ".svg"), metadata={"Date": None})
    fig.savefig(OUT / (name + ".png"), dpi=600)
    plt.close(fig)


def clean(ax):
    ax.set_axisbelow(True)
    ax.grid(axis="y", lw=0.5, color=RULE)
    ax.tick_params(direction="out", length=2.5, pad=2, width=0.55)


def heading(ax, s):
    ax.text(
        0, 1.09, s, ha="left", va="bottom", fontweight="bold", fontsize=9.5, transform=ax.transAxes
    )


def feeder():
    fig = plt.figure(figsize=(3.47, 1.51))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(-0.64, 9.1), ylim=(-0.83, 4.65))
    ax.axis("off")

    def edge(x1, y1, x2, y2):
        ax.plot([x1, x2], [y1, y2], color=INK, lw=0.95)

    def junction(x, y):
        ax.plot(x, y, "o", ms=3.6, mec="none", mfc=INK, zorder=5)

    def optional(x, y1, y2, label):
        ax.plot([x, x], [y1, y2], color=RED, lw=1.9, dashes=[2, 1])
        ax.text(x + 0.16, (y1 + y2) / 2, label, color=RED, ha="left", va="center", fontsize=9.6)
        junction(x, y1)
        junction(x, y2)

    def leaves(x, labels, ref):
        for i, letter in enumerate(labels):
            is_ref = letter == ref
            h = 3.42 if is_ref else 1.10
            edge(x + i, 0, x + i, h)
            ax.plot(
                x + i,
                0,
                "s" if is_ref else "o",
                ms=5.5,
                mec=TEAL if is_ref else BLUE,
                mfc="white" if is_ref else BLUE,
                mew=1,
                zorder=5,
            )
            ax.text(
                x + i,
                -0.33,
                letter,
                va="top",
                ha="center",
                color=TEAL if is_ref else BLUE,
                fontweight="bold",
                fontsize=9,
            )

    for x, h in [(0.95, "(a)  Six homes"), (6.35, "(b)  Ten homes")]:
        ax.text(x, 4.29, h, ha="center", va="center", fontweight="bold", fontsize=9.6)
    ax.axvline(3.1, 0.09, 0.95, color=RULE, lw=0.75)
    edge(0.5, 3.42, 2, 3.42)
    optional(0.5, 3.42, 1.10, r"$h_1$")
    edge(0, 1.10, 1, 1.10)
    leaves(0, "ABC", "C")
    edge(5.8, 3.42, 8.3, 3.42)
    optional(5.8, 3.42, 2.25, r"$h_1$")
    edge(4.8, 2.25, 6.8, 2.25)
    for j, x in enumerate((4.8, 6.8)):
        optional(x, 2.25, 1.10, f"$h_{j + 2}$")
        edge(x - 0.5, 1.10, x + 0.5, 1.10)
    leaves(4.3, "ABCED", "D")
    save(fig, "feeder")


def convergence():
    trace = table("trace")

    def run(name):
        return [r for r in trace if r["case"] == name and r["mode"] == "full"]

    def column(seq, key):
        return np.array([float(r[key]) for r in seq])

    fig = plt.figure(figsize=(7.14, 2.06))
    ax = fig.add_axes([0.064, 0.235, 0.239, 0.575])
    bx = fig.add_axes([0.402, 0.235, 0.239, 0.575])
    cx = fig.add_axes([0.739, 0.235, 0.245, 0.575])
    for a in (ax, bx, cx):
        clean(a)
        a.set_xlabel("Newton steps" if a != cx else "Candidate lines, $m$", labelpad=2)
    heading(ax, "(a)  Cost bounds, 7 lines")
    heading(bx, "(b)  Relative gap")
    heading(cx, "(c)  Savings from coordination")
    a = run("depth3")[:25]
    t, lo, hi = [column(a, k) for k in ("step", "lower", "upper")]
    ax.fill_between(t, lo, hi, color="#e6eff6", step="post")
    ax.step(t, hi, color=RED, lw=1.25, where="post")
    ax.step(t, lo, color=BLUE, lw=1.25, where="post")
    ax.set(yscale="log", xlim=(0, 24), ylim=(0.44, 16), xticks=[0, 6, 12, 18, 24])
    ax.set_yticks([0.5, 1, 2, 4, 8, 16], ["0.5", "1", "2", "4", "8", "16"])
    ax.minorticks_off()
    ax.text(6, 6.3, "Upper", color=RED)
    ax.text(8.5, 0.73, "Lower", color=BLUE)
    opt = float(run("depth3")[-1]["upper"])
    ax.text(23.8, 2.55, f"$R^* \\simeq {opt:.4f}$", ha="right", color=INK)
    for key, label, c, st in [
        ("ten", "4 / 3", TEAL, "-."),
        ("depth3", "32 / 7", BLUE, "-"),
        ("depth5", "32 / 31", RED, "--"),
    ]:
        s = run(key)
        bx.semilogy(column(s, "step"), column(s, "gap"), st, lw=1.25, color=c, label=label)
    bx.axhline(1e-7, lw=0.7, color=GRAY, ls=":")
    bx.set(xlim=(0, 73), ylim=(1e-8, 1e3), xticks=[0, 20, 40, 60], yticks=[1e-7, 1e-4, 1e-1, 1e2])
    bx.legend(
        loc="upper right",
        title="$k$ / $m$",
        title_fontsize=8,
        handlelength=1.8,
        handletextpad=0.4,
        borderpad=0,
        labelspacing=0.15,
    )
    rows = [r for r in table("summary") if r["case"].startswith("depth")]
    x = np.arange(5)
    for label, col, c, marker, ls in [
        ("Pairs", "vs_two", BLUE, "o", "-"),
        ("Pairs + groups", "vs_hybrid", TEAL, "s", "--"),
    ]:
        cx.plot(
            x,
            column(rows, col),
            ls,
            marker=marker,
            markersize=4.2,
            mfc="white",
            mew=1.1,
            lw=1.2,
            label=label,
            color=c,
        )
    cx.set(xticks=x, xticklabels=[r["m"] for r in rows], xlim=(-0.18, 4.2), ylim=(-4, 85))
    cx.set_yticks([0, 20, 40, 60, 80], ["0", "20", "40", "60", "80%"])
    cx.legend(
        loc="upper right", handlelength=1.6, handletextpad=0.4, labelspacing=0.24, borderpad=0.12
    )
    save(fig, "convergence")


def probes():
    net = benchmark("depth3")
    U = np.loadtxt(DATA / "depth3_short.csv", delimiter=",", skiprows=1)[:, 1:]
    rows = [r for r in table("lines") if r["case"] == "depth3"]
    nominal = json.loads((DATA / "support.json").read_text("utf8"))["depth3"]
    nom = net.variances(np.array(nominal["X"]))

    def cost(key):
        return [float(r[key]) for r in rows]

    fig = plt.figure(figsize=(7.14, 2.04))
    ax = fig.add_axes([0.057, 0.245, 0.421, 0.57])
    bx = fig.add_axes([0.604, 0.245, 0.382, 0.57])
    heading(ax, "(a)  Five signed probes")
    heading(bx, "(b)  Line variances at unit effort")
    pal = LinearSegmentedColormap.from_list("sign", [BLUE, "#f8fafb", RED])
    mesh = ax.pcolormesh(
        np.arange(33) + 0.5,
        np.arange(6) + 0.5,
        U.T * np.sqrt(net.price),
        cmap=pal,
        vmin=-0.30,
        vmax=0.30,
        edgecolors="#e0e5eb",
        lw=0.23,
    )
    ax.set(
        ylim=(5.5, 0.5),
        yticks=range(1, 6),
        ylabel="Trial",
        xlabel="Meter",
        xticks=[1, 4, 8, 12, 16, 20, 24, 28, 32],
    )
    ax.tick_params(length=0, pad=3)
    ax.set_xlabel("Meter", labelpad=2)
    for x in [8.5, 16.5, 24.5]:
        ax.axvline(x, color=GRAY, lw=0.7)
    cax = fig.add_axes([0.49, 0.245, 0.011, 0.57])
    cb = fig.colorbar(mesh, cax=cax, ticks=[-0.3, -0.15, 0, 0.15, 0.3])
    cb.ax.set_yticklabels(["−.30", "−.15", "0", ".15", ".30"])
    cb.ax.tick_params(length=0, labelsize=7.8, pad=2)
    cb.outline.set_visible(False)
    clean(bx)
    bx.set(xlim=(0.6, 7.4), ylim=(0, 2.91), xticks=range(1, 8), yticks=[0, 0.5, 1, 1.5, 2, 2.5])
    bx.set_xlabel("Candidate line", labelpad=2)
    bx.axhline(max(cost("full")), color=TEAL, lw=0.8, ls=":")
    for label, y, marker, c, ls in [
        ("Mean", cost("average"), "s", RED, "--"),
        ("Nominal", nom, "^", BLUE, "-."),
        ("Robust", cost("full"), "o", TEAL, "-"),
    ]:
        bx.plot(
            np.arange(1, 8),
            y,
            ls,
            color=c,
            lw=1.15,
            marker=marker,
            ms=4.4,
            mfc="white",
            mew=1.0,
            label=label,
        )
    bx.legend(
        loc="upper left",
        ncol=1,
        labelspacing=0.1,
        handlelength=1.5,
        borderpad=0.1,
        handletextpad=0.4,
    )
    save(fig, "probes")


def tradeoff():
    fig = plt.figure(figsize=(6.5, 2.36))
    ax = fig.add_axes([0.092, 0.24, 0.36, 0.59])
    bx = fig.add_axes([0.586, 0.24, 0.39, 0.59])
    for a in ax, bx:
        clean(a)
    heading(ax, "(a)  Cost under the two gain models")
    heading(bx, "(b)  Best protection at a nominal cap")
    seq = [r for r in table("nominal") if r["case"] == "depth3"]
    r = seq[0]
    x = np.arange(2)
    for values, lab, color, dx in [
        (["N0", "R0"], "Nominal plan", BLUE, -0.17),
        (["N_rob", "R_rob"], "Robust plan", TEAL, 0.17),
    ]:
        y = [float(r[k]) for k in values]
        ax.bar(x + dx, y, width=0.31, color=color, label=lab)
        for i, v in enumerate(y):
            ax.text(i + dx, v + 0.05, f"{v:.3f}", ha="center", fontsize=8.2, color=color)
    ax.set(
        xticks=[0, 1],
        xticklabels=["Fixed gain", "Gain refits"],
        xlim=(-0.53, 1.53),
        ylim=(0, 2.64),
        yticks=[0, 0.5, 1, 1.5, 2],
        ylabel="Effort",
    )
    ax.legend(
        loc="upper center",
        ncol=2,
        handletextpad=0.4,
        columnspacing=0.9,
        handlelength=0.9,
        borderpad=0.15,
    )
    for key, lab, color, marker in [
        ("depth3", "Ordered", BLUE, "o"),
        ("mixed", "Shuffled", RED, "s"),
        ("ragged", "Unequal groups", TEAL, "^"),
    ]:
        vals = [r for r in table("nominal") if r["case"] == key and r["guarantee_pct"]]
        bx.plot(
            [float(r["allow_pct"]) for r in vals],
            [float(r["guarantee_pct"]) for r in vals],
            marker=marker,
            lw=1.1,
            ms=4.6,
            mew=1.1,
            mfc="white",
            color=color,
            label=lab,
        )
    bx.set(
        ylim=(-0.15, 8.35),
        xlim=(-0.07, 3.1),
        xticks=[0.1, 0.5, 1, 2, 3],
        xticklabels=["0.1", "0.5", "1", "2", "3"],
    )
    bx.set_ylabel("Savings floor (%)", labelpad=2)
    bx.set_xlabel("Allowed nominal premium (%)", labelpad=3)
    bx.legend(loc="best", labelspacing=0.2, handlelength=1.5, handletextpad=0.4, borderpad=0.18)
    save(fig, "tradeoff")


def spending():
    own = json.loads((DATA / "witness.json").read_text("utf8"))["depth3"]
    joint = json.loads((DATA / "shares.json").read_text("utf8"))["depth3"]
    fig = plt.figure(figsize=(6.48, 1.94))
    ax = fig.add_axes([0.085, 0.223, 0.903, 0.686])
    clean(ax)
    x = np.arange(1, 33)
    for j in (8.5, 16.5, 24.5):
        ax.axvline(j, c="#adbccc", lw=0.6, zorder=0)
    for Y, label, offset, marker, color in [
        (own["solo"], "Solo optimum", -0.24, "s", BLUE),
        (joint, "Common allocation", 0, "o", RED),
        (own["full"], "Coordinated optimum", 0.24, "^", TEAL),
    ]:
        shares = np.diag(Y["X"]) * 100
        active = shares > 0.005
        xx, y = x[active] + offset, shares[active]
        ax.vlines(xx, 0, y, color=color, lw=1.2)
        ax.plot(xx, y, color=color, ls="none", marker=marker, ms=3.3, label=label)
    ax.set(
        xlim=(0.2, 32.8),
        ylim=(-0.9, 45),
        xticks=[1, 4, 8, 9, 12, 16, 17, 20, 24, 25, 28, 32],
        yticks=[0, 10, 20, 30, 40],
        xlabel="Meter",
        ylabel="Budget share (%)",
    )
    ax.xaxis.labelpad = 1
    ax.legend(
        loc="upper left",
        ncol=1,
        handlelength=1,
        borderpad=0.25,
        labelspacing=0.2,
        handletextpad=0.45,
    )
    save(fig, "spending")


def overlap():
    records = table("overlap")
    example = {
        row["mode"]: row
        for row in table("overlap_plans")
        if (row["order"], row["tap"], row["first"]) == ("ordered", "4", "1")
    }
    fig = plt.figure(figsize=(7.14, 2.02))
    ax = fig.add_axes([0.064, 0.235, 0.241, 0.58])
    bx = fig.add_axes([0.400, 0.235, 0.245, 0.58])
    cx = fig.add_axes([0.738, 0.235, 0.247, 0.58])
    for pane, label in zip(
        (ax, bx, cx),
        ("Parent cancellation", "Meters on both lines", "Nominal allowance (%)"),
    ):
        clean(pane)
        pane.set_xlabel(label, labelpad=2)

    heading(ax, "(a)  A fractional refit")
    heading(bx, "(b)  Savings at 1% allowance")
    heading(cx, "(c)  Median savings")
    x = np.linspace(0, 1, 301)
    for mode, color, style in [("full", BLUE, "-"), ("0.1", RED, "--")]:
        a, b, c = [float(example[mode][z]) for z in ("a", "b", "c")]
        y = a * x**2 - 2 * c * x + b
        ax.plot(x, y, color=color, ls=style, lw=1.3)
        ax.plot([0, 1], y[[0, -1]], "o", ms=4, mfc="white", mew=1.0, color=color)
        ax.plot(c / a, b - c**2 / a, "D", ms=4, color=color)
    ax.set(
        xlim=(-0.04, 1.04),
        ylim=(6.5, 16),
        xticks=[0, 0.5, 1],
        yticks=[7, 9, 11, 13, 15],
    )
    ax.set_ylabel("Squared distance", labelpad=2)
    ax.text(0.37, 13.6, "Uncapped", color=BLUE)
    ax.text(0.03, 7.23, "0.1% cap", color=RED)

    def savings(tap, pct, order=None):
        data = [
            float(r["vs_tight_lo"])
            for r in records
            if int(r["tap"]) == tap
            and float(r["allowance_pct"]) == pct
            and (order is None or order == r["order"])
        ]
        assert len(data) == (2 if order is None else 1) * (32 // tap)
        return np.array(data)

    taps = [16, 8, 4]
    for i, g in enumerate(taps):
        for j, (order, marker, color) in enumerate(
            [("ordered", "o", TEAL), ("shuffled", "^", GRAY)]
        ):
            vals = savings(g, 1, order)
            xx = i + 0.34 * (j - 0.5) + np.linspace(-0.115, 0.115, len(vals))
            bx.plot(
                xx,
                vals,
                ls="none",
                marker=marker,
                ms=3.5,
                mfc="white",
                mew=0.95,
                color=color,
                label=order.title() if i == 0 else None,
            )
        bx.hlines(
            np.median(savings(g, 1)), i - 0.34, i + 0.34, color=INK, lw=1.15, zorder=1.8
        )
    bx.set(xlim=(-0.47, 2.48), xticks=range(3), xticklabels=[32 - g for g in taps])
    bx.legend(
        loc="upper left",
        handlelength=1.0,
        handletextpad=0.3,
        borderpad=0.05,
        labelspacing=0.22,
    )

    allowed = [0.1, 1, 3, 5]
    for g, m, color, style in [
        (4, "o", BLUE, "-"),
        (8, "s", RED, "--"),
        (16, "^", TEAL, ":"),
    ]:
        y = [np.median(savings(g, p)) for p in allowed]
        cx.plot(
            allowed,
            y,
            color=color,
            ls=style,
            marker=m,
            lw=1.25,
            ms=4,
            mew=1,
            mfc="white",
            label=f"{32 - g} shared",
        )
    cx.set(xlim=(-0.13, 5.2), xticks=allowed, xticklabels=["0.1", "1", "3", "5"])
    cx.legend(
        loc="upper left",
        handlelength=1.25,
        handletextpad=0.3,
        borderpad=0.02,
        labelspacing=0.15,
    )
    for pane in (bx, cx):
        pane.set(ylim=(-1.25, 24.8), yticks=[0, 5, 10, 15, 20])
        pane.set_ylabel("Effort saved (%)", labelpad=2)
    save(fig, "overlap")


if __name__ == "__main__":
    with mpl.rc_context(STYLE):
        feeder()
        convergence()
        probes()
        tradeoff()
        spending()
        overlap()
