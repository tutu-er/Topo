"""The four figures of P0, from figdata/p0_*.csv alone.   python -B figures.py OUTDIR        needs evidence/style.py on the path
The fifth figure of P0 (its completion over seven values), from figdata/p0_more_*.csv alone.   python -B figures.py p0m OUTDIR
The figure of P1, from results/figdata/P1_all_*.csv alone.   python -B figures.py p1 OUTDIR
The figure of P2, from results/figdata/P2_NAME_*.csv alone.   python -B figures.py p2 OUTDIR NAME        NAME: seed81 or all"""
import csv
import sys
from pathlib import Path

import numpy as np

import style as S

SETTINGS = ("NOORD", "psi/4", "psi", "4 psi")
NAME = {"NOORD": "no orders", "psi/4": "ψ/4", "psi": "ψ", "4 psi": "4ψ", "RAND-H": "RAND-H", "EXC": "EXC"}
RAND, EXC = "#8a63b8", "#2f9e77"                                                 # two colours more than the evidence package has; marks differ too
TITLE = {"M": "Microgrids (M)", "A": "Homes (A)"}


def table(out, name):
    with open(Path(out)/"figdata"/f"{name}.csv", encoding="utf-8", newline="") as g:
        rows = list(csv.DictReader(g))
    num = lambda v: v if not v.replace(".", "", 1).replace("-", "", 2).replace("e", "", 1).isdigit() else float(v)
    return [{k: num(v) for k, v in r.items()} for r in rows]


def accuracy(plt, out):
    """1: accuracy against the money that was settled."""
    T = table(out, "p0_accuracy")
    fig, axes = plt.subplots(1, 2, figsize=(S.WIDTH, 2.55), sharey=True)
    fig.subplots_adjust(left=.075, right=.99, top=.80, bottom=.16, wspace=.06)
    for ax, s, tag in zip(axes, "MA", "ab"):
        R = {r["setting"]: r for r in T if r["set"] == s}
        x, y = ([R[k][f] for k in SETTINGS] for f in ("settled_cny_a_day", "mast"))
        ax.plot(x[:2], y[:2], color=S.ORDERS, lw=1.1, ls=(0, (3, 2)), zorder=2)               # nothing was run between
        ax.plot(x[1:], y[1:], color=S.ORDERS, lw=1.6, zorder=2)
        for k in SETTINGS:
            r = R[k]
            c, m = (S.NOORD, "D") if k == "NOORD" else (S.ORDERS, "o")
            ax.errorbar(r["settled_cny_a_day"], r["mast"], [[r["mast"]-r["lo"]], [r["hi"]-r["mast"]]], fmt=m, ms=5.5, color=c, mec="white", mew=.7, elinewidth=.9, capsize=2, zorder=4)
            if k != "NOORD":
                ax.annotate(NAME[k], (r["settled_cny_a_day"], 100.12), ha="center", va="bottom", fontsize=7.5)
        for k, c, m, dx in (("RAND-H", RAND, "s", -11), ("EXC", EXC, "^", 11)):
            r = R[k]
            ax.errorbar(r["settled_cny_a_day"]+dx, r["mast"], [[r["mast"]-r["lo"]], [r["hi"]-r["mast"]]], fmt=m, ms=5, color=c, mec="white", mew=.7, elinewidth=.9, capsize=2, zorder=3)
        S.title(ax, tag, TITLE[s])
        ax.grid(axis="y")
        ax.set_xlim(-45, 790)
        ax.set_ylim(94.9, 100.55)
        ax.set_xlabel("settled payment, CNY a day (mean of 48 cases)")
    axes[0].set_ylabel("MAST accuracy, % of customers")
    L = plt.Line2D
    fig.legend(handles=[L([], [], color=S.NOORD, marker="D", ls="", ms=5.5, label="NOORD: the day without orders"), L([], [], color=S.ORDERS, marker="o", lw=1.6, ms=5.5, label="PROP at ψ/4, ψ, 4ψ"),
                        L([], [], color=RAND, marker="s", ls="", ms=5, label="RAND-H at PROP's spending (ψ)"), L([], [], color=EXC, marker="^", ls="", ms=5, label="EXC at PROP's spending (ψ)")], loc="upper center", ncol=4, frameon=False, columnspacing=1.4, handletextpad=.5)
    S.save(fig, Path(out)/"figures", "p0_fig1_accuracy")
    plt.close(fig)


def structure(plt, out):
    """2: what of the structure is recovered, against the money."""
    T = table(out, "p0_accuracy")
    K = (("paths", "complete paths", "#1f6fd6", "o", "-"), ("behind", "complete paths behind a cabinet", "#8a63b8", "s", "--"), ("cabinets", "cabinet lines found", "#2f9e77", "^", "-."), ("exact", "trees without any error", "#c05a1c", "v", ":"))
    fig, axes = plt.subplots(1, 2, figsize=(S.WIDTH, 2.75), sharey=True)
    fig.subplots_adjust(left=.075, right=.99, top=.80, bottom=.15, wspace=.06)
    for ax, s, tag in zip(axes, "MA", "ab"):
        R = {r["setting"]: r for r in T if r["set"] == s}
        for f, _, c, m, ls in K:
            x, y = ([R[k][g] for k in SETTINGS] for g in ("settled_cny_a_day", f))
            ax.plot(x[:2], y[:2], color=c, lw=.9, alpha=.45)                                 # nothing was run between
            ax.plot(x[1:], y[1:], color=c, ls=ls, lw=1.5)
            ax.plot(x, y, color=c, marker=m, ls="", ms=5.5, mec="white", mew=.7, zorder=4)
        for k in SETTINGS:
            ax.annotate(NAME[k], (R[k]["settled_cny_a_day"], 21.5), (-9 if k == "NOORD" else 0, 0), textcoords="offset points", ha="left" if k == "NOORD" else "center", fontsize=7)
        S.title(ax, tag, TITLE[s])
        ax.grid(axis="y")
        ax.set_xlim(-45, 790)
        ax.set_ylim(18, 103)
        ax.set_xlabel("settled payment, CNY a day (mean of 48 cases)")
    axes[0].set_ylabel("share recovered, %")
    fig.legend(handles=[plt.Line2D([], [], color=c, marker=m, ls=ls, lw=1.5, ms=5.5, label=n) for _, n, c, m, ls in K], loc="upper center", ncol=4, frameon=False, columnspacing=1.4, handlelength=2.6)
    S.save(fig, Path(out)/"figures", "p0_fig2_structure")
    plt.close(fig)


def hours(plt, out):
    """3: the day hour by hour."""
    T = table(out, "p0_hours")
    look = {"NOORD": (S.NOORD, "-"), "psi/4": ("#7fb2ee", "-"), "psi": (S.ORDERS, "-"), "4 psi": ("#0b3a75", "-"), "RAND-H": (RAND, "--")}
    fig, axes = plt.subplots(2, 3, figsize=(S.WIDTH, 4.0), sharex=True)
    fig.subplots_adjust(left=.065, right=.985, top=.865, bottom=.095, wspace=.24, hspace=.36)
    for row, s in zip(axes, "MA"):
        for ax, (f, title, keys) in zip(row, (("kw", "power ordered, kW", ("psi/4", "psi", "4 psi")), ("open", "open questions", ("NOORD", "RAND-H", "psi/4", "psi", "4 psi")), ("settled_cny", "payment, CNY an hour", ("psi/4", "psi", "4 psi")))):
            for k in keys:
                R = [r for r in T if r["set"] == s and r["setting"] == k]
                ax.plot([r["hour"]+.5 for r in R], [r[f] for r in R], color=look[k][0], ls=look[k][1], lw=1.5)
            if f == "kw":
                R = [r for r in T if r["set"] == s and r["setting"] == "NOORD"]
                ax.plot([0, 24], [R[0]["cap"]]*2, color=S.ORDINARY, lw=.9, ls=(0, (4, 2)))
                ax.annotate("cap of the hour", (12, R[0]["cap"]), (0, 3), textcoords="offset points", ha="center", fontsize=7)
                if s == "M":
                    can = [r["offered_kw"] for r in R]
                    ax.text(.5, .06, f"offered: {min(can):.0f} to {max(can):.0f} kW in every hour", transform=ax.transAxes, ha="center", fontsize=6.7, color=S.GRAY)
                ax.set_ylim(0, 16.5)
            else:
                ax.set_ylim(0)
            S.title(ax, "abcdef"[3*"MA".index(s)+[a is ax for a in row].index(True)], f"{'Microgrids' if s == 'M' else 'Homes'}: {title}")
            ax.grid(axis="y")
            ax.set_xlim(0, 24)
            ax.set_xticks(range(0, 25, 6))
    for ax in axes[1]:
        ax.set_xlabel("hour of the probing day")
    fig.legend(handles=[plt.Line2D([], [], color=look[k][0], ls=look[k][1], lw=1.5, label={"NOORD": "NOORD", "RAND-H": "RAND-H at ψ's spending"}.get(k, "PROP at "+NAME[k])) for k in look], loc="upper center", ncol=5, frameon=False, columnspacing=1.5)
    S.save(fig, Path(out)/"figures", "p0_fig3_hours")
    plt.close(fig)


def difficulty(plt, out):
    """4: what is left wrong, against how hard the case is: by the truth, and by what is known before the day."""
    T = table(out, "p0_classes")
    fig, axes = plt.subplots(1, 2, figsize=(S.WIDTH, 2.75), sharey=True)
    fig.subplots_adjust(left=.075, right=.99, top=.80, bottom=.205, wspace=.06)
    K = (("start", "after 5 ordinary days", S.BASE), ("NOORD", "NOORD", S.NOORD), ("EXC", "EXC", EXC), ("RAND-H", "RAND-H", RAND), ("PROP", "PROP", S.ORDERS))
    for ax, (k, title, label), tag in zip(axes, (("misplaced at the start", "Microgrids, by the truth: errors of the start tree", "customers misplaced at the start"), ("sum of weights", "Microgrids, by what is known before the day", "sum of the question weights at hour 0 (quarters of the cases)")), "ab"):
        R = [r for r in T if r["set"] == "M" and r["indicator"] == k]
        for j, (f, _, c) in enumerate(K):
            v = [r[f] for r in R]
            b = ax.bar(np.arange(len(R))+(j-2)*.165, v, .15, color=c, zorder=3)
            if f in ("NOORD", "PROP"):
                for q, h in zip(b, v):
                    ax.annotate(f"{h:.1f}", (q.get_x()+q.get_width()/2, h), (0, 1.5), textcoords="offset points", ha="center", fontsize=6.3)
        ax.set_xticks(range(len(R)), [f"{str(r['class']).replace('.0', '') if k != 'sum of weights' else r['class']}\n{r['cases']:.0f} cases" for r in R])
        ax.tick_params(axis="x", length=0)
        S.title(ax, tag, title)
        ax.grid(axis="y")
        ax.set_xlabel(label)
    axes[0].set_ylabel("misplaced customers a case")
    fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c, label=n) for _, n, c in K], loc="upper center", ncol=5, frameon=False, columnspacing=1.5, handlelength=1.1, handleheight=.9)
    S.save(fig, Path(out)/"figures", "p0_fig4_difficulty")
    plt.close(fig)


def p1(plt, out):
    """P1: accuracy, structure and certificates against the money, at every value of the evidence in the tables."""
    def rows(name):
        with open(Path(out)/"results/figdata"/f"P1_all_{name}.csv", encoding="utf-8", newline="") as g:
            return {(r[""] if r[""] == "NOORD" else r[""][4:]): r for r in csv.DictReader(g)}
    T, B = rows("p1_accuracy"), rows("p1_spending")
    K, part = list(T), lambda v: [float(t) for t in v.replace("/", " ").split()]
    x = [0., *(float(B[k]["settled, CNY a day"]) for k in K[1:])]
    look = [(S.NOORD, "D"), *[(S.ORDERS, "o")]*(len(K)-1)]
    AT = {"19.53125": (5, "right"), "78.125": (-5, "left"), "312.5": (8, "right"), "625": (-5, "left"), "20000": (4, "right"), "80000": (-4, "left")}      # labels that would touch their neighbour
    fig, axes = plt.subplots(1, 2, figsize=(S.WIDTH, 2.9))
    fig.subplots_adjust(left=.07, right=.985, top=.79, bottom=.145, wspace=.16)
    a = axes[0]
    V = np.array([part(T[k]["MAST, % [95%]"].replace("[", "").replace(",", "").replace("]", "")) for k in K])
    a.plot(x[:2], V[:2, 0], color=S.ORDERS, lw=1.1, ls=(0, (3, 2)), zorder=2)                 # nothing was run between
    a.plot(x[1:], V[1:, 0], color=S.ORDERS, lw=1.5, zorder=2)
    for i, k in enumerate(K):
        c, m = look[i]
        a.errorbar(x[i], V[i, 0], [[V[i, 0]-V[i, 1]], [V[i, 2]-V[i, 0]]], fmt=m, ms=5.5, color=c, mec="white", mew=.7, elinewidth=.9, capsize=2, zorder=4)
        if i:
            a.annotate(f"{float(k):,g}" if float(k) > 100 else f"{float(k):.1f}", (x[i], 100.1), (AT.get(k, (0, ""))[0], 0), textcoords="offset points", ha=AT.get(k, (0, "center"))[1], va="bottom", fontsize=6.7)
    a.set_ylim(94.9, 100.6)
    a.set_ylabel("MAST accuracy, % of customers")
    S.title(a, "a", "Accuracy; above: V in CNY (20,000 = default)")
    b = axes[1]
    Q = (("trees without any error", "#c05a1c", "v", ":", lambda r: 100*float(r["exact trees"])/48), ("complete paths", "#1f6fd6", "o", "-", lambda r: float(r["complete paths, %"])),
         ("cabinet lines found", "#2f9e77", "^", "-.", lambda r: 100*part(r["cabinet lines"])[0]/part(r["cabinet lines"])[1]), ("cabinet lines found and certified", "#8a63b8", "s", "--", lambda r: 100*part(r["certified: correct / wrong"])[0]/part(r["cabinet lines"])[1]))
    for _, c, m, ls, f in Q:
        b.plot(x[1:], [f(T[k]) for k in K[1:]], color=c, ls=ls, lw=1.5)
        b.plot(x[:2], [f(T[k]) for k in K[:2]], color=c, lw=.9, alpha=.45)                     # nothing was run between
        b.plot(x, [f(T[k]) for k in K], color=c, marker=m, ls="", ms=5, mec="white", mew=.6)
    b.set_ylim(0, 103)
    b.set_ylabel("share of all, %")
    S.title(b, "b", "Structure and certificates")
    for ax in axes:
        ax.grid(axis="y")
        ax.set_xlim(-25, 665)
        ax.set_xlabel("settled payment, CNY a day (mean of 48 cases)")
    L = plt.Line2D
    fig.legend(handles=[L([], [], color=S.NOORD, marker="D", ls="", ms=5.5, label="NOORD"), L([], [], color=S.ORDERS, marker="o", lw=1.5, ms=5.5, label="PROP, MAST accuracy")], loc="upper left", bbox_to_anchor=(.06, 1.), ncol=2, frameon=False, columnspacing=1.4, handletextpad=.5)
    fig.legend(handles=[L([], [], color=c, marker=m, ls=ls, lw=1.5, ms=5, label=n) for n, c, m, ls, _ in Q], loc="upper right", bbox_to_anchor=(.995, 1.), ncol=2, frameon=False, columnspacing=1.4, handlelength=2.6)
    S.save(fig, Path(out)/"figures", "p1_fig1_money")
    plt.close(fig)


def p0m(plt, out):
    """P0 completed: money before and after the day's last new leader, and the evidence that came of what was expected, at seven values (M)."""
    T, R = table(out, "p0_more_leader"), table(out, "p0_more_evidence")
    x, lab = np.arange(len(T)), [f"{float(r['V, CNY']):,g}" for r in T]
    fig, (a, b) = plt.subplots(1, 2, figsize=(S.WIDTH, 2.7))
    fig.subplots_adjust(left=.07, right=.985, top=.91, bottom=.155, wspace=.2)
    lo, hi = ([float(r[k]) for r in T] for k in ("before it, CNY a day", "after it, CNY a day"))
    a.bar(x, lo, .62, color=S.ORDERS, edgecolor="white", lw=.8, label="before the last new leader")
    a.bar(x, hi, .62, bottom=lo, color=S.ORDERS, alpha=.38, edgecolor="white", lw=.8, label="after it")
    for i, (u, v) in enumerate(zip(lo, hi)):
        a.annotate(T[i]["money after it, % [95%]"].split(" ")[0]+"%", (i, u+v), ha="center", va="bottom", fontsize=7, xytext=(0, 1.5), textcoords="offset points")
    a.set_ylabel("settled payment, CNY a day")
    a.set_ylim(0, 690)
    S.title(a, "a", "Money; above: share after the last new leader")
    a.legend(loc="upper left", frameon=False, fontsize=7)
    for part, c, m, dx, name in (("after, exact", S.ORDERS, "o", .09, "after the last new leader, exact trees"), ("before", "#5f6368", "D", -.09, "before the last new leader")):
        q = [r for r in R if r["part"] == part]
        y = [100*r["ratio"] for r in q]
        b.errorbar(x+dx, y, [[100*(r["ratio"]-r["lo"]) for r in q], [100*(r["hi"]-r["ratio"]) for r in q]], fmt=m, ms=5.5, color=c, mec="white", mew=.7, elinewidth=.9, capsize=2, label=name)
    b.axhline(100, color="#555555", lw=.8, ls=(0, (3, 2)))
    b.axhline(0, color="#555555", lw=.8)
    b.set_ylim(-45, 145)
    b.set_ylabel("evidence seen, % of expected")
    S.title(b, "b", "Predicted and realised evidence")
    b.legend(loc="upper left", frameon=False, fontsize=7, ncol=1)
    for ax in (a, b):
        ax.grid(axis="y")
        ax.set_xticks(x, lab)
        ax.set_xlabel("value of the evidence V, CNY (default 20,000)")
    S.save(fig, Path(out)/"figures", "p0_fig5_leader_evidence")
    plt.close(fig)


def p2(plt, out, name):
    """P2: PROP and the two rules at the same money, at every level of spending whose days are there; PROP's lead with and without the days whose search missed the true tree."""
    def rows(part, key=""):
        with open(Path(out)/"results/figdata"/f"P2_{name}_5p1_{part}.csv", encoding="utf-8", newline="") as g:
            return {r[key]: r for r in csv.DictReader(g)}
    num = lambda v: [float(t) for t in v.replace("[", "").replace("]", "").replace(",", " ").split()[:3]]
    LEVEL = [V for V in ("312.5", "1250", "5000", "20000") if (Path(out)/"results/figdata"/f"P2_{name}_5p1_V{V}_accuracy.csv").exists()]
    ARMS, say = (("PROP", S.ORDERS, "o"), ("RAND-H", RAND, "s"), ("EXC", EXC, "^")), lambda V: f"{float(V):,g}"
    T, B = {V: rows(f"V{V}_accuracy") for V in LEVEL}, {V: rows(f"V{V}_spending") for V in LEVEL}
    fig, axes = plt.subplots(1, 2, figsize=(S.WIDTH, 2.8))
    fig.subplots_adjust(left=.07, right=.985, top=.80, bottom=.15, wspace=.18)
    a, b = axes
    zero = num(T["5000"]["NOORD"]["MAST, % [95%]"])
    for i, (m, c, k) in enumerate(ARMS):
        x = [float(B[V][m]["settled, CNY a day"]) for V in LEVEL]
        y = [num(T[V][m]["MAST, % [95%]"]) for V in LEVEL]
        a.plot([0, x[0]], [zero[0], y[0][0]], color=c, lw=.9, alpha=.45, zorder=1)              # nothing of this comparison was run between
        a.errorbar([v+7*(i-1) for v in x], [t[0] for t in y], [[t[0]-t[1] for t in y], [t[2]-t[0] for t in y]], fmt=k, ls="-", lw=1.4, ms=5.5, color=c, mec="white", mew=.7, elinewidth=.9, capsize=2, zorder=4-i)
    a.errorbar([0], zero[:1], [[zero[0]-zero[1]], [zero[2]-zero[0]]], fmt="D", ms=5.5, color=S.NOORD, mec="white", mew=.7, elinewidth=.9, capsize=2, zorder=4)
    for V in LEVEL:
        a.annotate(say(V), (float(B[V]["PROP"]["settled, CNY a day"]), 100.1), ha="center", va="bottom", fontsize=6.7)
    a.set_ylim(min(94.9, zero[1]-.2), 100.6)
    a.set_xlim(-25, 665)
    a.set_xlabel("settled payment, CNY a day (mean of the cases)")
    a.set_ylabel("MAST accuracy, % of customers")
    S.title(a, "a", "Accuracy at the same spending; above: V in CNY")
    M = rows("missed", "rule and setting")
    for j, (m, c, k) in enumerate(ARMS[1:]):
        for i, V in enumerate(LEVEL):
            r = M[f"{m}, V = {V}"]
            for dx, col, face in ((-.055, "PROP less the rule, all days: MAST, points", c), (.055, "without the days with a missed tree: MAST, points", "white")):
                d, lo, hi = num(r[col])
                b.errorbar(i+.26*(2*j-1)+dx, d, [[d-lo], [hi-d]], fmt=k, ms=5.5, color=c, mfc=face, mec=c, mew=1., elinewidth=.9, capsize=2)
    b.axhline(0, color="#555555", lw=.8)
    b.set_xticks(range(len(LEVEL)), [f"V = {say(V)}\n{float(B[V]['PROP']['settled, CNY a day']):.0f} CNY a day" for V in LEVEL])
    b.set_xlim(-.55, len(LEVEL)-.45)
    b.set_ylabel("PROP's lead, points of MAST")
    S.title(b, "b", "Lead over each rule; open: search failures left out")
    for ax in axes:
        ax.grid(axis="y")
    L = plt.Line2D
    fig.legend(handles=[L([], [], color=S.NOORD, marker="D", ls="", ms=5.5, label="NOORD"), *(L([], [], color=c, marker=k, lw=1.4, ms=5.5, label=m) for m, c, k in ARMS)], loc="upper left", bbox_to_anchor=(.06, 1.), ncol=4, frameon=False, columnspacing=1.6, handletextpad=.5)
    S.save(fig, Path(out)/"figures", f"p2_fig1_same_money_{name}")
    plt.close(fig)


if __name__ == "__main__":
    plt = S.begin()
    if sys.argv[1] == "p2":
        p2(plt, sys.argv[2], sys.argv[3])
        sys.exit()
    if sys.argv[1] == "p0m":
        p0m(plt, sys.argv[2])
        sys.exit()
    if sys.argv[1] == "p1":
        p1(plt, sys.argv[2])
        sys.exit()
    for f in (accuracy, structure, hours, difficulty):
        f(plt, sys.argv[1])
    print("figures:", *sorted(p.name for p in (Path(sys.argv[1])/"figures").glob("p0_*.pdf")))
