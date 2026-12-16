"""Vector drawings, charts, numerical macros and table rows for the report."""
import argparse
import csv
from datetime import datetime, timezone
from fractions import Fraction
import json
from pathlib import Path
from shutil import copyfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import rcParams
import numpy as np

from .algebra import require

HERE = Path(__file__).resolve().parent
INK = "#142d46"
BLUE = "#00639a"
ORANGE = "#ab421d"
TEAL = "#00705e"
GREY = "#657489"
LIGHT = "#cfdbe1"
rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.6, "mathtext.fontset": "dejavusans",
                 "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
                 "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": GREY,
                 "axes.linewidth": .65, "lines.linewidth": 1.25, "xtick.major.size": 2.3,
                 "ytick.major.size": 2.3, "xtick.major.width": .6, "ytick.major.width": .6,
                 "pdf.fonttype": 42, "ps.fonttype": 42, "axes.labelpad": 2,
                 "xtick.major.pad": 2, "ytick.major.pad": 2, "legend.fontsize": 7.1,
                 "legend.frameon": False, "legend.borderaxespad": .2, "legend.handlelength": 1.8,
                 "legend.handletextpad": .45, "legend.columnspacing": 1., "legend.labelspacing": .25})


def rows(file):
    with file.open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def get(data, **keys):
    return [r for r in data if all(r[k] == str(v) for k, v in keys.items())]


def only(data, **keys):
    values = get(data, **keys)
    require(len(values) == 1, f"Nonunique selection {keys}")
    return values[0]


def finish(fig, path):
    fig.savefig(path, facecolor="white",
                metadata={"CreationDate": datetime(2026, 12, 16, tzinfo=timezone.utc),
                          "Creator": "COMP9602 | Python, Matplotlib"})
    plt.close(fig)


def schematic(path):
    fig = plt.figure(figsize=(3.49, 1.27))
    ax = fig.add_axes((.01, .01, .98, .98))
    ax.set_xlim(0, 3)
    ax.set_ylim(0, 1)
    ax.axis("off")
    for j, (title, order, output) in enumerate([
        ("Flat", "ABC", r"$(t,\ t)$"), ("A and B", "ABC", r"$(t+\rho,\ t)$"),
        ("A and C", "BAC", r"$(t,\ t+\rho)$")]):
        cx = j+.5
        ax.text(cx, .986, title, ha="center", va="top", size=8, weight="bold")
        xs = cx+np.array([-.305, 0., .305])
        xt = cx if j == 0 else cx+(.085 if j == 1 else -.085)
        ax.plot([xt, xt], [.83, .69], c=INK, linewidth=1.3)
        ax.plot([xt], [.83], "s", color=INK, ms=3)
        ax.plot([xt], [.69], "o", color=INK, ms=2.6)
        for lab, x in zip(order, xs):
            if j and lab in ("A", "B" if j == 1 else "C"):
                pair = np.mean(xs[:2]) if j == 1 else np.mean(xs[1:])
                ax.plot([pair, x], [.536, .356], c=INK)
            else:
                ax.plot([xt, x], [.69, .356], c=INK)
            color = ORANGE if lab == "A" else BLUE
            ax.scatter([x], [.35], s=31, c=color, marker="^" if lab == "A" else "o",
                       zorder=4, linewidth=.5, edgecolor="white")
            ax.text(x, .295, lab, color=color, ha="center", va="top", weight="bold")
        if j:
            ax.plot([xt, pair], [.69, .536], color=ORANGE, linewidth=2.15)
            ax.plot([pair], [.536], "o", color=ORANGE, ms=2.6)
        ax.text(cx, .066, output, va="center", ha="center", fontsize=8.5)
    finish(fig, path)


def bounds(data, path):
    # First longest unreduced run in the fixed input order, no label conditioning.
    base = [r for r in data if r["reduced"] == "0"]
    key = max(base, key=lambda r: int(r["it"]))
    require((key["case"], key["cash"], key["meters"]) == ("n6-62-0", "3.6", "1"),
            "The convergence caption must be updated")
    steps = get(data, **{k: key[k] for k in ("case", "cash", "meters")})
    fig, axs = plt.subplots(1, 2, figsize=(3.51, 1.63), gridspec_kw={"width_ratios": [1, 1]})
    fig.subplots_adjust(left=.115, right=.973, bottom=.217, top=.817, wspace=.45)
    for ax in axs:
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=LIGHT, linewidth=.45)
        ax.set_xticks([1, 4, 8, 12, 16])
        ax.set_xlim(.6, 16.45)
        ax.set_xlabel("LP iteration")
    a = get(steps, reduced=0)
    t = np.array([int(r["it"]) for r in a])
    lo = np.array([float(r["lower"]) for r in a])
    hi = np.array([float(r["upper"]) for r in a])
    ax = axs[0]
    ax.set_ylim(.154, .186)
    ax.set_yticks([.155, .165, .175, .185])
    ax.fill_between(t, lo, hi, color="#dbedf3")
    ax.plot(t, hi, marker="^", ms=2.9, c=ORANGE, label="Upper")
    ax.plot(t, lo, marker="o", ms=2.6, c=BLUE, linestyle="--", label="Lower")
    ax.legend(loc="lower right", borderpad=.1)
    ax.set_title("Full LP bounds", fontsize=7.9, weight="bold", pad=4)
    ax = axs[1]
    ax.set_yscale("log")
    for j, (text, col, marker, style) in enumerate([("Full", INK, "o", "-"), ("Reduced", TEAL, "s", "--")]):
        rr = get(steps, reduced=j)
        ax.plot([int(x["it"]) for x in rr], [float(x["gap"]) for x in rr], linestyle=style,
                marker=marker, c=col, label=text, ms=2.55)
    ax.axhline(2e-7, c=ORANGE, lw=.85, ls=":")
    ax.set_ylim(1e-9, .1)
    ax.set_yticks([1e-1, 1e-3, 1e-5, 1e-7, 1e-9])
    ax.legend(loc="upper right", borderpad=.1)
    ax.set_title("Certified gap", fontsize=7.9, weight="bold", pad=4)
    finish(fig, path)


def budget(data, path):
    fig, axs = plt.subplots(1, 2, figsize=(3.5, 1.72))
    fig.subplots_adjust(left=.09, right=.973, bottom=.23, top=.73, wspace=.32)
    for j, ax in enumerate(axs):
        base = get(data, family=("small", "n6")[j])
        for policy, meter, value, style, label, color, marker in [
                ("robust", 2, "value", "-", "Robust, 2", BLUE, "o"),
                ("robust", 1, "value", "--", "Robust, 1", ORANGE, "^"),
                ("point", 2, "value", ":", "Fit, 2", INK, "s")]:
            rc = get(base, policy=policy, meters=meter)
            ax.plot([float(t["cash"]) for t in rc], [float(t[value]) for t in rc],
                    marker=marker, ms=3, label=label, ls=style, c=color)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=LIGHT, linewidth=.5)
        ax.set_xscale("log")
        ax.set_xlim(1.55, 18.1)
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.set_xticks([1.8, 3.6, 8, 15.6], ["1.8", "3.6", "8", "15.6"])
        ax.tick_params(axis="x", labelsize=7.2)
        ax.set_ylim(0, (.8, .5)[j])
        ax.set_yticks(np.arange(0, (.81, .51)[j], (.2, .1)[j]))
        ax.set_title(("Six homes", "N6")[j], weight="bold", fontsize=8, pad=4)
        ax.set_xlabel("CNY per trial (log scale)", fontsize=7.25)
    fig.legend(*axs[0].get_legend_handles_labels(), ncol=3, loc="upper center", bbox_to_anchor=(.505, 1.012))
    finish(fig, path)


def cycle(path):
    fig = plt.figure(figsize=(3.5, 1.45))
    ax = fig.add_axes((.01, .01, .98, .98))
    ax.set_xlim(-1.92, 6.6)
    ax.set_ylim(-1.8, 1.8)
    ax.axis("off")
    phase = np.pi/2-2*np.pi*np.arange(5)/5
    core = np.stack((np.cos(phase), np.sin(phase)), 1)
    outer = 1.62*core
    for j in range(5):
        nxt = (j+1) % 5
        for x, y in [(core[j], core[nxt]), (outer[j], core[nxt]), (core[j], outer[nxt])]:
            ax.plot([x[0], y[0]], [x[1], y[1]], color=ORANGE if j == 0 else "#738594",
                    lw=1.65 if j == 0 else 1.)
    for points, marker, colour in [(core, "o", BLUE), (outer, "s", INK)]:
        ax.scatter(*points.T, color=colour, s=26, zorder=5, marker=marker, edgecolor="white", lw=.4)
    for x, y, p in [(.45, 1.57, "$b_0$"), (.59, .12, "$a_1$"), (0, .68, "$a_0$"),
                    (1.78, .23, "$b_1$")]:
        ax.text(x, y, p, ha="center", va="center", fontsize=7.5)
    ax.text(4.44, 1.25, "One free component", ha="center", weight="bold", fontsize=8.2)
    for j, s in enumerate([r"$b_0a_1$", r"$a_0a_1$", r"$a_0b_1$"]):
        x = 2.89+1.56*j
        if j:
            ax.plot([x-1.15, x-.41], [.44, .44], c=ORANGE, lw=1.6)
        ax.text(x, .44, s, ha="center", va="center", fontsize=8,
                bbox=dict(boxstyle="round,pad=.23", edgecolor=ORANGE, facecolor="#fff6ee", lw=.75))
    ax.text(4.45, -.46, "Two transfer readings link", ha="center", fontsize=7.7)
    ax.text(4.45, -.97, "three lateral pairs.", ha="center", fontsize=7.7)
    finish(fig, path)


def frontier(data, path):
    x = np.array([int(r["slots"]) for r in data])
    y = np.array([float(Fraction(r["total"])) for r in data])
    require(np.array_equal(x, np.arange(97)), "Reading frontier incomplete")
    fig = plt.figure(figsize=(6.0, 1.86))
    for r, pos in enumerate([(.095, .23, .321, .63), (.54, .23, .445, .63)]):
        ax = fig.add_axes(pos)
        lo, hi = ((59, 66), (62, 96))[r]
        sel = slice(lo, hi+1)
        ax.step(x[sel], y[sel], where="post", color=BLUE, lw=1.3)
        ax.scatter(x[sel], y[sel], color=BLUE, s=10 if r == 0 else 6, zorder=4)
        ax.grid(axis="y", color=LIGHT, linewidth=.5)
        ax.set_axisbelow(True)
        ax.set_title(("First positive separation", "Detail from 62 to 96 slots")[r],
                     fontsize=8.4, weight="bold", loc="left", pad=5)
        ax.set_xlabel("Reading slots")
        ax.set_ylabel(r"$48z_s$")
        ax.set_xticks([59, 60, 61, 62, 64, 66] if not r else [62, 66, 72, 78, 85, 90, 96])
        ax.set_xlim((58.75, 66.25) if not r else (61.1, 96.7))
        ax.set_ylim((-.065, 1.47) if not r else (1.279, 1.335))
        ax.set_yticks([0, .4, .8, 1.2] if not r else [1.28, 1.30, 1.32])
        for i, pos_label in ([(61, (6, -15)), (62, (8, -14))]
                             if not r else [(85, (-28, -15)), (86, (-31, -1)), (96, (-21, -16))]):
            ax.plot(i, y[i], "o", ms=4.8, color=ORANGE, mec="white", mew=.6, zorder=5)
            ax.annotate(f"{y[i]:.3f}", (i, y[i]), xytext=pos_label, textcoords="offset points",
                        size=7.4, color=ORANGE, weight="bold")
    finish(fig, path)


def latex(src, dest):
    data = json.loads((src/"summary.json").read_bytes())
    levels, trials = rows(src/"policies.csv"), rows(src/"grouped.csv")
    lines = ["% Generated from audited results by python -m multi.paper."]
    def command(name, item):
        lines.append("\\newcommand{\\"+name+"}{"+str(item)+"}")
    out = []
    for fam, label in (("small", "Six"), ("n6", "N6")):
        for j, (policy, title) in enumerate([("robust", "Robust"), ("point", "Fitted"),
                                             ("lead", "Lead pair"), ("balanced", "Balanced")]):
            key = dict(family=fam, cash=3.6, meters=2, policy=policy)
            x = only(levels, **key)
            y = only(trials, **key, K=60, tau=4.6)
            out.append(" & ".join([label if not j else "", title, f'{float(x["value"]):.3f}',
                                   f'{float(x["count"]):.3f}', y["right"], y["wrong"], y["abstain"]]))
    command("ReplayRows", "\n"+" \\\\\n".join(out)+r" \\"+"\n")
    timing = []
    for key, label in (("small", "Six"), ("n6", "N6")):
        s = data[key]
        for title, it, seconds in [("Full", "iterations", "full_ms"), ("Reduced", "orbit_steps", "reduced_ms")]:
            a, b, c = s[it]
            timing.append(" & ".join([label if title == "Full" else "", title, str(s["settings"]),
                                      f"{a}/{b:g}/{c}", f"{s[seconds][1]:.2f}", f"{s[seconds][2]:.2f}"]))
    command("TimingRows", "\n"+" \\\\\n".join(timing)+r" \\"+"\n")
    z = data["all"]
    for name, item in {"FullDesigns": z["settings"], "TruthCovered": z["covered"],
                       "TotalStates": z["states"], "FullWarnings": z["status"]["optimal_inaccurate"],
                       "CheckedGates": data["n6"]["all_group_checks"], "LocalTrees": z["candidates"],
                       "ExtremeChecks": z["all_group_checks"], "DirectChecks": data["qcqp"]["tested"],
                       "FastRatio": f"{data['n6']['speedup'][1]:.1f}",
                       "WorstFull": z["iterations"][2], "WorstOrbit": z["orbit_steps"][2],
                       "SmallestSlack": f"{z['min_floor_slack'][0]:.2f}",
                       "MaxPower": f"{z['max_ac_kva'][2]:.2f}",
                       "BestAccuracy": f"{100*data['universal']['positivity']['best_possible_correct']:.1f}",
                       "BestFull": f"{100*data['universal']['dual_meter']['best_possible_correct']:.1f}"}.items():
        command(name, item)
    for K, tag in ((60, "Base"), (600, "Rich")):
        for policy, code in (("robust", "Rob"), ("point", "Fit")):
            r = only(trials, family="n6", cash=3.6, meters=2, policy=policy, K=K, tau=4.6)
            for suffix, field in [("OK", "right"), ("Err", "wrong"), ("Open", "abstain"),
                                  ("Absent", "false_declarations")]:
                command(tag+code+suffix, r[field])
    curve = rows(src/"curve.csv")
    points = {i: Fraction(only(curve, slots=i)["total"]) for i in (61, 62, 96)}
    for name, a, b in [("NextGain", 61, 62), ("RemainingGain", 62, 96)]:
        command(name, f"{100*float(points[b]/points[a]-1):.1f}")
    probability = json.loads((src/"reliability_check.json").read_bytes())
    universal = probability["all_schedules"]
    def percent(name, p):
        if float(p["minimum"]) <= 1:
            raise ValueError("Uncertified probability cutoff")
        command(name, f'{100*float(p["target"]):.2f}')
    percent("AnyPlan", universal[0])
    percent("AnyInteger", universal[1])
    command("MassLower", f'{int(100000*universal[0]["minimum"])/100000:.5f}')
    command("NeedAny", f'{universal[3]["K"]+1:,}')
    ex = probability["specific"]["sweep-61"]
    percent("ManyCap", ex["ceiling"])
    command("NeedSmall", f'{ex["necessary"]["K"]+1:,}')
    command("EnoughSmall", f'{ex["sufficient"]["K"]:,}')
    percent("ManyFull", probability["specific"]["sweep-96"]["ceiling"])
    (dest/"generated.tex").write_text("\n".join(lines)+"\n", encoding="utf8", newline="\n")


def main(src, target):
    figures = target/"figures"
    figures.mkdir(exist_ok=True, parents=True)
    schematic(figures/"paths.pdf")
    bounds(rows(src/"steps.csv"), figures/"bounds.pdf")
    budget(rows(src/"policies.csv"), figures/"budget.pdf")
    cycle(figures/"cycle.pdf")
    latex(src, target)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", type=Path, default=HERE/"results")
    ap.add_argument("--out", type=Path, default=HERE/"report")
    ap.add_argument("--notes", type=Path, help="also prepare illustrations for the Chinese derivation")
    args = ap.parse_args()
    main(args.results, args.out)
    if args.notes:
        fig = args.notes/"figures"
        fig.mkdir(exist_ok=True, parents=True)
        frontier(rows(args.results/"curve.csv"), fig/"curve.pdf")
        for file in ("paths.pdf", "bounds.pdf", "budget.pdf", "cycle.pdf"):
            copyfile(args.out/"figures"/file, fig/file)
