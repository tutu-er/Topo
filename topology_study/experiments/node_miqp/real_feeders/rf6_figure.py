"""The figure of REPORT_RF6.md: D of every weak line after 8 + 3 days without and with targeted orders, and after 20 passive days (mean of the two draws, with both draws).

  python rf6_figure.py FOLDER OUT.png      (the outputs of rf6_probe.py; through the Topo310 environment)"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

INK, SOFT, PALE, GREY, BLUE, ORANGE = "#191919", "#666666", "#d9d9d9", "#8c8c8c", "#257de0", "#f47230"
OHM = {("F34", 0): 2.13, ("F34", 1): 2.09, ("F95", 0): None, ("F95", 1): 1.04, ("F95", 2): 1.04, ("F95", 3): 1.13, ("F36", 0): 1.10, ("F36", 1): .69, ("F36", 2): 1.08, ("F100", 0): 1.48}


def main(folder, out):
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 9, "axes.edgecolor": SOFT, "axes.labelcolor": INK, "xtick.color": SOFT,
                         "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False, "axes.linewidth": .7, "savefig.dpi": 170, "text.color": INK})
    load = lambda n: json.loads((Path(folder)/f"rf6_{n}.json").read_text())
    R = {(r["feeder"], r["draw"], r["plan"]): r for n in ("main", "other") for r in load(n)}
    P = {(r["feeder"], r["draw"]): r for r in load("passive") if r["days"] == 20}
    fig, a = plt.subplots(figsize=(8.6, 4.3))
    y, ticks, prices = 0., [], []
    for x in ("F34", "F95", "F36", "F100"):
        base = R[x, 0, "none"]
        for j, w in enumerate(base["weak"]):
            v = {"none": [R[x, k, "none"]["at"][-1]["D"][w] for k in (0, 1)], "20": [P[x, k]["D"][w] for k in (0, 1)], "all": [R[x, k, "all"]["at"][-1]["D"][w] for k in (0, 1)]}
            prices += [R[x, k, "none"]["at"][-1]["beta"] for k in (0, 1)]
            m = {q: sum(z)/2 for q, z in v.items()}
            a.plot([min(m.values()), max(m.values())], [y, y], color=PALE, lw=1.4, zorder=1)
            for q, c, z in (("none", GREY, 3), ("20", ORANGE, 4), ("all", BLUE, 5)):
                a.plot(v[q], [y, y], color=c, lw=4, alpha=.35, solid_capstyle="round", zorder=2)
                a.plot(m[q], y, "o", color=c, ms=8, mec="white", mew=1.2, zorder=z)
            ohm = OHM[x, j]
            ticks.append((y, f"{x}, {len(base['lines'][w])} customers"+(f", {ohm:.1f} mΩ" if ohm else "")))
            y += 1
        y += .55
    price = sum(prices)/len(prices)
    top = y-.55
    for v, s in ((price, "price"), (price+4.6, "clear")):
        a.axvline(v, color=SOFT, lw=.9, ls=(0, (4, 3)), zorder=0)
        a.text(v, -.85, s, ha="center", va="bottom", fontsize=8.5, color=SOFT)
    a.set_yticks([t for t, _ in ticks], [s for _, s in ticks])
    a.tick_params(axis="y", length=0)
    a.set(ylim=(top-.3, -.8), xlim=(0, 27), xlabel="evidence for the line on error-free readings (rise of RSS/2 without it)")
    a.grid(axis="x", color=PALE, lw=.5)
    a.set_axisbelow(True)
    a.legend(handles=[plt.Line2D([], [], ls="", marker="o", ms=8, mec="white", color=c, label=s) for c, s in ((GREY, "8 + 3 ordinary days"), (BLUE, "8 + 3 days with targeted orders"), (ORANGE, "20 ordinary days"))],
             frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(.45, 1.04), handletextpad=.2)
    fig.savefig(out, bbox_inches="tight")


if __name__ == "__main__":
    main(*sys.argv[1:])
