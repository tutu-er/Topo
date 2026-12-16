"""Generate the course tables and vector figures from the short run."""
from argparse import ArgumentParser
from collections import Counter
from math import ceil, floor, log10
from pathlib import Path
from shutil import copyfile

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np

from multi.algebra import require
from multi.records import read
from .balance import units
from .course import FILES, inputs

INK, TEAL, AMBER = "#142F48", "#006D6F", "#A44010"
GRID, GREY = "#D3DDE3", "#4E6170"
ROOT = Path(__file__).resolve().parent
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.6, "axes.labelsize": 7.6,
                     "pdf.fonttype": 42, "ps.fonttype": 42, "mathtext.fontset": "dejavusans",
                     "axes.linewidth": .58, "axes.edgecolor": GREY, "axes.labelcolor": INK,
                     "text.color": INK, "xtick.color": INK, "ytick.color": INK,
                     "xtick.labelsize": 7., "ytick.labelsize": 7., "axes.spines.right": False,
                     "axes.spines.top": False, "axes.axisbelow": True,
                     "lines.solid_capstyle": "round", "axes.unicode_minus": False})


def finish(fig, target):
    fig.savefig(target, metadata=dict(CreationDate=None, ModDate=None, Creator="COMP9602"))
    plt.close(fig)


def paths(target):
    fig = plt.figure(figsize=(3.48, 1.01))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(-.5, 3.5), ylim=(0, 1))
    ax.axis("off")
    for i, (name, order, diff) in enumerate([("Flat", "ABC", "0"), ("AB", "ABC", r"$+\Delta$"),
                                             ("AC", "ACB", r"$-\Delta$"), ("BC", "BCA", "0")]):
        ax.text(i, .91, name, ha="center", va="center", weight="bold", size=8)
        ax.text(i, .088, diff, ha="center", va="center", size=8.4, color=TEAL if i in (1, 2) else INK)
        ax.plot([i, i], [.778, .635], color=INK, lw=1.1)
        ax.plot(i, .778, marker="s", ms=3.1, color=INK, zorder=4)
        ax.plot(i, .635, marker="o", ms=2.45, color=INK)
        x = [i-.306, i, i+.306]
        if i == 0:
            for p in x:
                ax.plot([i, p], [.635, .37], color=INK, lw=.93)
        else:
            ax.plot([i, x[2]], [.635, .37], color=INK, lw=.93)
            for p in x[:2]:
                ax.plot([i-.153, p], [.493, .37], color=INK, lw=.93)
            ax.plot([i, i-.153], [.635, .493], color=AMBER, lw=2.5, zorder=3)
        for p, label in zip(x, order, strict=True):
            up = label == "A"
            color = AMBER if up else TEAL
            ax.plot(p, .359, marker="^" if up else "o", color=color,
                    markerfacecolor=color if up else "white", mew=1.1, ms=4., zorder=5)
            ax.text(p, .24, label, size=7.6, va="center", ha="center", color=color, weight="bold")
    finish(fig, target)


def interval(item):
    h = np.asarray(item["trace"])
    require(len(h) == item["it"] and np.all(h[:, 1] >= h[:, 0]-1.e-10), "Wrong iteration trace")
    return np.arange(1, len(h)+1), units(.05)/h[:, 1], units(.05)/h[:, 0]


def bounds(data, target):
    f = plt.figure(figsize=(3.49, 1.79))
    ax = f.add_axes([.126, .21, .307, .577])
    bx = f.add_axes([.594, .21, .384, .577])
    for a in ax, bx:
        a.set_xlabel("Iteration", labelpad=2)
        a.grid(axis="y", c=GRID, lw=.49)
        a.tick_params(length=2., pad=1.5, which="major")
        a.minorticks_off()
    t, lower, upper = interval(data[0]["methods"]["newton"])
    ax.set(xlim=(.88, 4.13), ylim=(238, 292), xticks=t, yticks=[240, 255, 270, 285])
    ax.set_ylabel("Samples", labelpad=1.6)
    ax.fill_between(t, lower, upper, lw=0, color=TEAL, alpha=.09)
    ax.plot(t, upper, "o-", ms=3.1, c=TEAL, lw=1.35, label="Upper")
    ax.plot(t, lower, "s--", ms=3.1, c=AMBER, lw=1.13, markerfacecolor="white", label="Lower")
    ax.legend(loc="lower right", bbox_to_anchor=(1.07, .01), frameon=False,
              borderpad=.08, handlelength=1.45, handletextpad=.33, fontsize=6.95)
    ax.text(.5, 1.23, "Full step", weight="bold", ha="center", va="center",
            transform=ax.transAxes)
    ax.text(.5, 1.075, "3.6 CNY, 2 slots", size=7., ha="center", va="center", transform=ax.transAxes)
    bx.set_xscale("log")
    bx.set_yscale("log")
    bx.set_xlim(.88, 92)
    bx.set_ylim(3.e-8, .55)
    bx.minorticks_off()
    bx.set_xticks([1, 4, 16, 64], ["1", "4", "16", "64"])
    bx.set_yticks([1.e-1, 1.e-3, 1.e-5, 1.e-7])
    for idx, item in enumerate(data):
        for method, color in (("cuts", AMBER), ("newton", TEAL)):
            t, x, y = interval(item["methods"][method])
            bx.plot(t, y/x-1, ls=["-", "--"][idx], c=color, lw=1.23,
                    marker=("o" if method == "newton" else "s"), markevery=[-1], ms=2.9,
                    markerfacecolor=[color, "white"][idx])
    bx.axhline(2e-6, color=GREY, ls=":", lw=.7, zorder=0)
    bx.text(.5, 1.23, "Relative gap", weight="bold", ha="center", va="center",
            transform=bx.transAxes)
    for x, name, col in [(.235, "Full", TEAL), (.752, "LP cuts", AMBER)]:
        bx.text(x, 1.075, name, size=7., color=col, weight="bold",
                ha="center", va="center", transform=bx.transAxes)
    finish(f, target)


def transfer_plot(rule, target):
    # The breakpoints are analytic. Only the two roots depend on the risk.
    fig = plt.figure(figsize=(3.49, 1.45))
    a = fig.add_axes([.133, .24, .825, .713])
    a.set(xlim=(1., 2.), ylim=(14, 44), xticks=np.arange(1., 2.1, .2),
          yticks=[15, 20, 25, 30, 35, 40])
    a.set_xlabel("Paired readings per trial", labelpad=1.8)
    a.set_ylabel("Transfer share (%)", labelpad=2.1)
    a.tick_params(length=2.2, pad=1.3)
    a.grid(axis="y", c=GRID, lw=.49)
    x = np.array([1., rule["slot_switch"], rule["slack_cash_crossing"],
                  rule["time_switch"], 2.])
    s, t = [f["root"] for f in rule["faces"]]
    h, u = np.minimum(t, np.maximum(x*s, x-1)), np.minimum(12/17, 12*x/29)
    z, y = [100*np.minimum(1-j, x-2*j) for j in (h, u)]
    require(abs(y[2]-z[2]) < 1.e-10 and y[0] < z[0] and y[-1] > z[-1], "Reversal")
    a.fill_between(x, y, z, color=TEAL, alpha=.085, lw=0)
    a.plot(x, z, lw=1.5, color=TEAL)
    a.plot(x, y, "--", lw=1.28, color=AMBER)
    a.text(1.055, 36.6, "Joint (5% risk)", weight="bold", size=7.3, color=TEAL)
    a.text(1.29, 18., "Maximin distance", weight="bold", size=7.2, color=AMBER)
    a.plot(x[2], y[2], marker="o", color=INK, ms=3.4, zorder=4)
    a.annotate(r"$k=29/17$", (x[2], y[2]), (1.765, 37.7),
               arrowprops=dict(arrowstyle="-", color=GREY, lw=.7), size=7.5)
    finish(fig, target)


def sci(x):
    e = floor(log10(x))
    return r"$%.2f\cdot10^{%d}$" % (ceil(x/10**e*100)/100, e)


def macros(data, rule):
    rows, ex = data["rows"], data["example"]
    n, o = ex["risk"], ex["distance"]
    small, large = rows[1], rows[2]
    table = []
    statuses = Counter()
    for r in rows:
        statuses.update(r["reference_status"])
        table.append(("%s & $(%g,%d)$ & %.2f & %.2f & %.2f & %d & %d & %d" %
                      ("6" if r["H"] == 4 else "36", r["b"], r["k"], r["neutral"],
                       r["adjusted"], r["upper"], *r["steps"].values())) + r"\\")
    require(statuses == {"optimal": 19, "optimal_inaccurate": 2}, "Check reference disclosure")
    ac = [x for x in data["binary"] if "-BC-" in x["name"]]
    require(len(ac) == 2 and all(v[m]["wrong"] == 0 and v[m]["cost"] == 172.8
                                  for v in ac for m in ("robust", "point")), "Check AC text")
    line = next(t for t in ac if "-21-6-" in t["name"])
    require(48*line["point"]["nhi"] < 1.e-24 and line["point"]["counts"] == [0, 0, 48, 0] and
            all(v["robust"]["counts"] == [0, 48, 0, 0] for v in ac) and
            all(v[m]["right"]+v[m]["open"] == 1000 for v in ac for m in ("point", "robust")),
            "Binary schedule, overlap or path count")

    def count(kind, key):
        return f"{sum(v[kind][key] for v in ac):,}"
    def low(x):
        return f"{floor(x*1e5)/1e5:.5f}"
    slot, time = [f["root"] for f in rule["faces"]]
    require(round(slot, 4) == round(small["final"], 4), "Eight-action and scalar solutions")
    variables = dict(TimeRoot=f"{time:.4f}", SlotRoot=f"{slot:.4f}",
                     BinaryKL=f'{48*line["robust"]["nlo"]:.2f}',
                     CaseCuts=large["steps"]["cuts"], CaseNewton=large["steps"]["newton"],
                     OldK=o["samples"], NewK=n["samples"], OldFail=o["excluded"], NewFail=n["excluded"],
                     OldTransfer=f"{500/29:.2f}", NewTransfer=f'{100*small["allocation"][-1]:.2f}',
                     NewMin=f'{small["final"]:.4f}', SixK=f'{small["upper"]:.2f}',
                     ExtraK=f'{small["upper"]*48/49:.2f}', OldCash=f'{o["cost_per_trial"]*48:g}',
                     NewCash=f'{n["cost_per_trial"]*48:g}', OldLower=low(o["lower"]), AllLower=low(n["lower"]),
                     NewUpper=f'{ceil(max(n["upper"])*1e5)/1e5:.5f}', BoundK=ceil(n["sufficient"]["k_high"]),
                     RoundedK=f'{ceil(100*n["sufficient"]["k_high"])/100:.2f}',
                     DesignRows="\n"+"\n".join(table)+"\n", MaxSteps=max(r["steps"]["newton"] for r in rows),
                     RefErr=sci(max(abs(r[k]/r["upper"]-1) for r in rows for k in ("ref", "repaired"))),
                     WorstGap=sci(max(r["width"] for r in rows)), RobRight=count("robust", "right"),
                     RobOpen=count("robust", "open"), FitRight=count("point", "right"), FitOpen=count("point", "open"))
    return "".join(r"\newcommand{"+"\\"+key+"}{"+str(v)+"}\n" for key, v in variables.items())


def make(source, out, notes=None):
    data = read(source/"summary.json")
    raw = read(source/"calculations.json.gz")
    require(inputs(FILES) == raw["files"], "Create a course record for this source version")
    figures = out/"figures"
    figures.mkdir(exist_ok=True, parents=True)
    rule = read(source/"policy.json")
    from .policy import results
    from probe.model import to_json
    import json
    require(rule == json.loads(json.dumps(results(), default=to_json)), "Recompute the policy first")
    transfer_plot(rule, figures/"policy.pdf")
    paths(figures/"paths.pdf")
    bounds(raw["data"][1]["runs"], figures/"bounds.pdf")
    (out/"generated.tex").write_text(macros(data, rule), encoding="utf8", newline="\n")
    if notes is not None:
        (notes/"figures").mkdir(exist_ok=True, parents=True)
        for file in ("generated.tex", "figures/paths.pdf", "figures/policy.pdf"):
            copyfile(out/file, notes/file)


if __name__ == "__main__":
    c = ArgumentParser(description=__doc__)
    c.add_argument("run", type=Path)
    c.add_argument("--out", type=Path, default=ROOT/"report")
    c.add_argument("--notes", type=Path, help="also prepare a Chinese companion source directory")
    args = c.parse_args()
    make(args.run, args.out, args.notes)
