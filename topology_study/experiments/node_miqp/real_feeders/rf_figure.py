"""The summary figure of REPORT_RF.md: accuracy by length, and the lost points by cause (rf2_measures.json, ev_rf2_*.json). Run through the Topo310 environment.

  python rf_figure.py MEASURES.json OUT.png EV.json ..."""

import collections
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DAYS, FEEDERS = (8, 12, 16, 20), ("F83", "F101", "F100", "F397", "F34", "F95", "F36")
INK, SOFT, PALE, BLUE, ORANGE = "#191919", "#666666", "#d9d9d9", "#257de0", "#f47230"
CAUSES = (("random noise", "random noise", BLUE), ("structural price", "price of a line", ORANGE), ("limited excitation", "too little load variation", "#00b894"), ("search", "search", "#f2a600"))
mean = lambda v: sum(v)/len(v)


def main(measures, out, *ev):
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 9, "axes.edgecolor": SOFT, "axes.labelcolor": INK, "xtick.color": SOFT,
                         "ytick.color": SOFT, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .7, "savefig.dpi": 170, "text.color": INK})
    M = [q for q in json.load(open(measures)) if q["ohm"] == .5]
    acc = lambda x, d, m: mean([100*q["kept"]/q["n"] for q in M if (q["feeder"], q["days"], q["method"]) == (x, d, m)])
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 3.9), gridspec_kw=dict(wspace=.42, width_ratios=(1.1, 1)))
    ends = []
    for x in FEEDERS:
        y = [acc(x, d, "PROP") for d in DAYS]
        a.plot(DAYS, y, color="#a9a9a9", lw=1.1, zorder=2)
        same = next((i for i, (v, _) in enumerate(ends) if abs(v-y[-1]) < .1), None)
        if same is None:
            ends.append((y[-1], x))
        else:
            ends[same] = (y[-1], ends[same][1]+", "+x)
    for m, c in (("PROP", BLUE), ("SB", ORANGE)):
        y = [mean([acc(x, d, m) for x in FEEDERS]) for d in DAYS]
        a.plot(DAYS, y, color=c, lw=2.2, marker="o", ms=6, mec="white", mew=1.2, zorder=4)
        a.annotate(f"{'PROP' if m == 'PROP' else 'SB, the best other method'}, mean {y[0]:.0f}", (8, y[0]), xytext=(0, 8 if m == "PROP" else -13), textcoords="offset points", fontsize=8.5, fontweight="bold")
        ends.append((y[-1], f"mean {y[-1]:.0f}"))
    at = None
    for y, s in sorted(ends):
        at = y if at is None else max(y, at+3.9)
        a.annotate(s, (20, at), xytext=(7, 0), textcoords="offset points", va="center", fontsize=8.5, fontweight="bold" if s.startswith("mean") else None)
    a.set(xticks=DAYS, ylim=(20, 108), yticks=range(20, 101, 20), xlabel="passive days", ylabel="customers in the right place, %", title="Accuracy by length of the record")
    a.grid(axis="y", color=PALE, lw=.6)
    a.set_axisbelow(True)
    F = collections.defaultdict(list)
    for p in ev:
        for r in json.load(open(p)):
            x, _, d = r["key"].split("|")[:3]
            w, c = [max(e["lost"], 1) for e in r["events"]], collections.Counter()
            for e, v in zip(r["events"], w):
                c[e["cause"]] += 100*(r["n"]-r["kept"])/r["n"]*v/sum(w)
            F[x, int(d)].append(c)
    for i, d in enumerate(DAYS):
        base = 0.
        for key, _, color in CAUSES:
            v = mean([mean([c[key] for c in F[x, d]]) for x in FEEDERS])
            b.bar(i, v, bottom=base, color=color, width=.56, edgecolor="white", lw=1.6)
            if v > 1.4:
                b.text(i, base+v/2-.05, f"{v:.1f}", ha="center", va="center", fontsize=8.5 if v > 2 else 7.5, color="#0b0b0b" if key == "search" else "white")
            base += v
        b.text(i, base+.6, f"{base:.1f}", ha="center", fontsize=9, fontweight="bold")
    b.set(xticks=range(4), xticklabels=DAYS, xlabel="passive days", ylabel="points of accuracy lost", title="Why the rest is lost (PROP)", ylim=(0, 34))
    b.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c, label=s) for _, s, c in CAUSES[::-1]], frameon=False, fontsize=8.5, loc="center left", bbox_to_anchor=(1., .5))
    fig.savefig(out, bbox_inches="tight")


if __name__ == "__main__":
    main(*sys.argv[1:])
