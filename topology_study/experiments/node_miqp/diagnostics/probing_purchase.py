"""E12: what a probing day buys (EXPERIMENTS.md section 6, phase E; the user, 2026-12-05: "a figure showing typical
probing purchase or some properties of it"). Reads probe rows only (main_cases full --probe-out, day_replay rows): each
probing day's hourly log (`splits/<k>/days/<d>/hourly`: the hour's order in kW per meter, its cost in CNY, each open
question's gap and its need m, the questions closed, i.e. at a gap of at least m).

The table, per set (A, M) and rung (from the file name's `_x<x>`, else the file's name), over every probing day: CNY a
day (mean, median), order hours, homes ordered, kWh, CNY per kWh, the hour the first question closes (median over the
days where one closes), questions closed at the day's end, questions closed per 100 CNY, and the true cabinet lines
certified at the rung's start and at its end.
The figure (--fig): one typical day, the M case of median cost on the chosen rung among the cases with cabinet lines
(M1, M2s, M2p; the M0 controls have none to certify; 2026-12-05: the median over every M case fell on M0_1 s82), or
--case: (a) the kW ordered from each home per hour, up (+) or down (-) (stacked; the seven largest homes by kWh, the
rest as "other homes"), (b) the CNY per hour, (c) each question's gap per hour against the need m, the questions
closed at the day's end highlighted and labelled.
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/probing_purchase.py ROWS [ROWS ...] [--split K] [--rung LABEL]
        [--case NAME] [--fig PATH]
"""
import argparse
import json
import re
import statistics
from pathlib import Path

INK, INK2, MUTED, SURFACE, GRID = "#0b0b0b", "#52514e", "#898781", "#fcfcfb", "#e6e5e1"
SERIES = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6")   # dataviz palette, slots 1-7
OTHER, QUIET = "#b5b3ad", "#c9c7c1"


def rows_of(path):
    return [json.loads(line) for line in open(path) if line.strip()]


def rung_of(path, k):
    m = re.search(r"_x(\d+)", Path(path).name)
    return f"{m.group(1)} + {k}" if m else Path(path).stem


def set_of(name):
    return "M" if "_M" in name else "A"


def day_stats(S):
    """One dict per probing day of rung S."""
    out = []
    for day in S["days"]:
        hourly = day["hourly"]
        first = next((e["hour"] for e in hourly if e.get("closed")), None)
        closed = len(hourly[-1].get("closed") or {}) if hourly else 0
        out.append(dict(cost=day["cost"], hours=day["hours"], homes=day["homes"], kwh=day["kwh"], first=first,
                        closed=closed))
    return out


def table(groups):
    print("| set | rung | probing days | CNY a day: mean / median | order hours | homes | kWh | CNY per kWh | "
          "first question closed (hour, median) | questions closed at the end | closed per 100 CNY | "
          "cabinet lines certified: start -> end |")
    print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |")
    for (s, rung), cases in sorted(groups.items()):
        days = [d for _, S in cases for d in day_stats(S)]
        cost = [d["cost"] for d in days]
        kwh = sum(d["kwh"] for d in days)
        firsts = [d["first"] for d in days if d["first"] is not None]
        mean = lambda key: statistics.mean(d[key] for d in days)
        c0 = sum(sum(map(bool, S["start"]["certified"])) for _, S in cases)
        c1 = sum(sum(map(bool, S["days"][-1]["certified"])) for _, S in cases)
        lines = sum(len(S["start"]["certified"]) for _, S in cases)
        print(f"| {s} | {rung} | {len(days)} | {statistics.mean(cost):.0f} / {statistics.median(cost):.0f} | "
              f"{mean('hours'):.1f} | {mean('homes'):.1f} | {kwh/len(days):.1f} | "
              f"{sum(cost)/kwh if kwh else float('nan'):.2f} | "
              f"{statistics.median(firsts) if firsts else '-'} ({len(firsts)} of {len(days)}) | {mean('closed'):.1f} | "
              f"{100*sum(d['closed'] for d in days)/sum(cost) if sum(cost) else float('nan'):.1f} | "
              f"{c0} -> {c1} of {lines} |")


def figure(name, rung, S, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    day = S["days"][0]
    hourly = day["hourly"]
    hours = [e["hour"] for e in hourly]
    kwh = {}
    for e in hourly:
        for i, a in (e.get("order") or {}).items():
            kwh[i] = kwh.get(i, 0.)+a
    top = sorted(kwh, key=lambda i: -kwh[i])[:7]
    rest = [i for i in kwh if i not in top]
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK2, "xtick.color": INK2,
                         "ytick.color": INK2, "axes.facecolor": SURFACE, "figure.facecolor": SURFACE})
    fig, ax = plt.subplots(3, 1, figsize=(8, 8), sharex=True, gridspec_kw=dict(height_ratios=(1.1, 0.7, 1.6)))
    for a in ax:
        a.spines[["top", "right"]].set_visible(False)
        a.grid(axis="y", color=GRID, linewidth=0.8)
        a.set_axisbelow(True)
    bottom = [0.]*len(hours)
    series = [(f"meter {i}", [(e.get("order") or {}).get(i, 0.) for e in hourly], c) for i, c in zip(top, SERIES)]
    if rest:
        series.append(("other homes", [sum((e.get("order") or {}).get(i, 0.) for i in rest) for e in hourly], OTHER))
    for label, kw, color in series:
        ax[0].bar(hours, kw, bottom=bottom, width=0.7, color=color, edgecolor=SURFACE, linewidth=1, label=label)
        bottom = [b+k for b, k in zip(bottom, kw)]
    ax[0].axhline(0, color=MUTED, linewidth=0.8)
    ax[0].set_ylabel("kW ordered")
    ax[0].legend(ncol=4, frameon=False, fontsize=8, loc="upper right")
    ax[0].set_title(f"(a) the kW ordered from each home, up (+) or down (-) ({day['homes']} homes, "
                    f"{day['kwh']:.1f} kWh)", loc="left", color=INK, fontsize=9)
    ax[1].bar(hours, [e.get("cost", 0.) for e in hourly], width=0.7, color=SERIES[0])
    ax[1].set_ylabel("CNY")
    ax[1].set_title(f"(b) the CNY per hour ({day['cost']:.1f} CNY in {day['hours']} order hours)", loc="left",
                    color=INK, fontsize=9)
    need = max((v for e in hourly for v in (e.get("need") or {}).values()), default=4.6)
    end_closed = set(hourly[-1].get("closed") or {})
    questions = sorted({q for e in hourly for q in (*(e.get("open") or {}), *(e.get("closed") or {}))})
    ends = []                                  # (end gap, question) of the highlighted questions, labelled below
    for q in questions:
        xs, ys, shut = [], [], []
        for e in hourly:
            g = (e.get("open") or {}).get(q, (e.get("closed") or {}).get(q))
            if g is not None:
                xs.append(e["hour"])
                ys.append(g)
                shut.append(q in (e.get("closed") or {}))
        hi = q in end_closed
        ax[2].plot(xs, ys, color=SERIES[0] if hi else QUIET, linewidth=2 if hi else 1.2, zorder=3 if hi else 2)
        ax[2].scatter([x for x, s in zip(xs, shut) if s], [y for y, s in zip(ys, shut) if s], s=16,
                      color=SERIES[0] if hi else QUIET, edgecolor=SURFACE, linewidth=1, zorder=4)
        if hi:
            ends.append((ys[-1], xs[-1], q))
    lo, top_y = ax[2].get_ylim()
    step, last = 0.045*(top_y-lo), None        # spread the labels so that none overlaps, each with a leader line
    for y, x, q in sorted(ends):
        ly = y if last is None else max(y, last+step)
        last = ly
        ax[2].annotate(q, (x, y), xytext=(23.6+0.6, ly), textcoords="data", fontsize=7, color=INK2, va="center",
                       arrowprops=dict(arrowstyle="-", color=QUIET, linewidth=0.8, shrinkA=0, shrinkB=2))
    ax[2].axhline(need, color=INK2, linestyle=(0, (4, 3)), linewidth=1, zorder=1)
    ax[2].set_ylabel("gap (half-BIC units)")
    ax[2].set_title(f"(c) each question's gap: {len(end_closed)} of {len(questions)} closed at the end "
                    f"(blue, labelled);\ndots: closed in that hour; dashed: the need m = {need:g}", loc="left",
                    color=INK, fontsize=9)
    ax[2].set_xlabel("hour of the probing day")
    ax[2].set_xlim(-0.6, 23.6 + 4.5)
    ax[2].set_xticks(range(0, 24, 2))
    fig.suptitle(f"{name}, {rung}: one probing day", x=0.01, ha="left", color=INK, fontsize=10)
    fig.tight_layout()
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=200)
    print(f"figure: {path}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("rows", nargs="+")
    p.add_argument("--split", type=int, default=1, help="the rungs' probing days, k")
    p.add_argument("--rung", default=None, help="the figure's rung label (default: the first file's)")
    p.add_argument("--case", default=None, help="the figure's case (a part of its name; default: the M case of "
                                                 "median cost on the rung among M1, M2s and M2p)")
    p.add_argument("--fig", default=None)
    args = p.parse_args()
    k = str(args.split)
    groups = {}
    for path in args.rows:
        for r in rows_of(path):
            S = (r.get("splits") or {}).get(k)
            if S and S.get("days"):
                groups.setdefault((set_of(r["feeder"]), rung_of(path, k)), []).append((r["feeder"], S))
    table(groups)
    if args.fig:
        rung = args.rung or rung_of(args.rows[0], k)
        pool = [(n, S) for (s, g), cases in groups.items() if g == rung for n, S in cases
                if (args.case and args.case in n) or (not args.case and s == "M" and "_M0_" not in n)]
        pool.sort(key=lambda c: sum(d["cost"] for d in c[1]["days"]))
        name, S = pool[(len(pool)-1)//2]
        figure(name, rung, S, args.fig)


if __name__ == "__main__":
    main()
