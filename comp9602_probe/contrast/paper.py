"""Generate all vector figures, tables and numerical fields from archived evidence."""
from argparse import ArgumentParser
from pathlib import Path
from shutil import copyfile
from math import ceil

import numpy as np

from joint.paper import AMBER, GREY, GRID, INK, TEAL, finish, plt
from multi.algebra import require
from multi.records import read
from .cycle import cycle
from .proof import signatures
from .study import hashes

ROOT = Path(__file__).resolve().parent


def wiring(file):
    """Four local feeder maps, each with two homes per marked lateral."""
    fig = plt.figure(figsize=(3.50, 1.17))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(-.49, 3.49), ylim=(0, 1))
    ax.axis("off")
    y = signatures(3, [(0, -1, 1, 2), (2, -1, 0, 1)])
    for i, (name, order) in enumerate([("Flat", "ABC"), ("AB", "ABC"),
                                       ("AC", "ACB"), ("BC", "BCA")]):
        ax.text(i, .932, name, ha="center", va="center", weight="bold", size=8)
        ax.plot([i, i], [.82, .708], color=INK, lw=1.02)
        ax.plot(i, .82, marker="s", ms=3., color=INK)
        ax.plot(i, .708, marker="o", ms=2.5, color=INK)
        places = [i-.31, i, i+.31]
        if not i:
            for a in places:
                ax.plot([i, a], [.708, .455], lw=1, color=INK)
        else:
            ax.plot([i, places[-1]], [.708, .455], lw=1, color=INK)
            for a in places[:2]:
                ax.plot([i-.155, a], [.593, .455], lw=1, color=INK)
            ax.plot([i, i-.155], [.708, .593], lw=2.7, color=AMBER)
        for a, label in zip(places, order):
            ax.plot([a-.068, a, a+.068], [.375, .455, .375], lw=.8, color=GREY)
            ax.scatter([a-.068, a+.068], [.375]*2, color=INK, s=5., zorder=5)
            ax.text(a, .268, label, ha="center", va="center", size=7.)
        sym = [str(int(v)).replace("-", "−") for v in y[i]]
        ax.text(i, .087, f"({sym[0]}, {sym[1]})", color=TEAL, weight="bold",
                ha="center", va="center", size=8.1)
    finish(fig, file)


def path(file):
    """The three consecutive graph edges tested by two pulses."""
    fig = plt.figure(figsize=(3.48, .87))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(-.45, 3.45), ylim=(0, 1))
    ax.axis("off")
    for j in range(3):
        ax.plot([j+.115, j+.885], [.50, .50], color=INK if j != 1 else AMBER, lw=1.6)
        if j == 1:
            ax.plot([j+.115, j+.885], [.565, .565], color=AMBER, lw=1.35)
    for j, name in enumerate("abcd"):
        ax.text(j, .506, f"${name}$", ha="center", va="center", size=10.5)
    for left, y, lab, move, color in [(0, .748, r"$P(b\mid a,c)$", .13, TEAL),
                                       (1, .266, r"$P(c\mid b,d)$", -.14, INK)]:
        ax.plot([left, left, left+2, left+2], [y-move*.55, y, y, y-move*.55], color=color, lw=.85)
        ax.text(left+1, y+move, lab, color=color, size=8.2, ha="center", va="center")
    finish(fig, file)


def frontier(design, output):
    rows = design["curves"]
    r = [x for x in rows if x["loss"] is not None]
    n = np.array([x["horizon"] for x in r])
    c = np.array([x["loss"]["cost"] for x in r])
    rr = [x for x in r if x["horizon"] >= 44]
    fig = plt.figure(figsize=(3.5, 1.83))
    ax = fig.add_axes([.143, .232, .822, .722])
    ax.set(xlim=(36.5, 72.5), ylim=(95, 492), xticks=[39, 44, 48, 54, 60, 66, 72],
           yticks=[120, 200, 280, 360, 440])
    ax.grid(axis="y", color=GRID, lw=.5)
    ax.axvspan(36.5, 39, facecolor="#E4E9ED")
    ax.tick_params(length=2.1, pad=2.4)
    ax.set_xlabel("Available trials  N", labelpad=2)
    ax.set_ylabel("Minimum cost (yuan)", labelpad=1.6)
    ax.plot(n, c, color=TEAL, lw=1.65)
    ax.plot([x["horizon"] for x in rr], [x["safe"]["cost"] for x in rr], color=INK, lw=1.6)
    ax.plot([x["horizon"] for x in rr], [x["plain"]["cost"] for x in rr], color=GREY, ls="--", lw=1)
    ax.plot([48, 48], [158.4, 388.8], linestyle=":", lw=1.1, color=AMBER)
    ax.text(49.2, 270, "+230.4", va="center", size=7.4, weight="bold", color=AMBER)
    ax.scatter([48, 48], [388.8, 158.4], c=AMBER, s=14., zorder=7)
    ax.scatter([39, 66], [c[0], c[-1]], color=TEAL, s=12, zorder=6)
    ax.text(50.2, 431, "One loss", va="center", color=TEAL, weight="bold", size=7.45)
    ax.text(63, 280, "237.6", color=TEAL, size=7.35)
    ax.text(58., 182, "No loss", color=INK, weight="bold", size=7.35)
    ax.text(40.7, 379, "388.8", color=TEAL, size=7.35)
    ax.text(41.8, 187, "158.4", color=INK, size=7.2)
    ax.text(50.3, 113, "Basic LP, no loss", size=6.85, color=GREY,
            bbox=dict(facecolor="white", edgecolor="none", pad=.5))
    finish(fig, output)


def scaling(runs, output):
    fig = plt.figure(figsize=(3.5, 1.62))
    ax = fig.add_axes([.141, .258, .824, .701])
    for metric, color, sym, dx, style, txt in [("hit", TEAL, 'o', -.04, "-", "Hit LP"),
                                                 ("sq", AMBER, "s", .04, "--", "Distance LP")]:
        used = [row for row in runs if row["demand"] == 2 and row["metric"] == metric
                and (row["d"], row["horizon"]) in [(4, 5), (5, 9), (6, 11), (7, 15)]]
        x = np.array([v["d"] for v in used])
        require(x.tolist() == [4, 5, 6, 7], "LP plot rows")
        ax.plot(x+dx, [v["iterations"] for v in used], ls=style, marker=sym,
                color=color, label=txt, ms=3.8, lw=1.25)
    ax.set(xlim=(3.77, 7.17), ylim=(0, 360), xticks=[4, 5, 6, 7],
           yticks=[0, 100, 200, 300])
    ax.set_ylabel("Simplex iterations", labelpad=1.5)
    ax.grid(axis="y", color=GRID, lw=.5)
    ax.set_xlabel("Laterals  d", labelpad=1.8)
    ax.tick_params(length=2., pad=2.2)
    ax.legend(loc="upper left", frameon=False, fontsize=7.2, labelspacing=.22, handlelength=1.45)
    ax.text(6.05, 37., "Formula", color=INK, size=7.4)
    ax.plot([4, 7], [0., 0.], color=INK, lw=1.2, clip_on=False)
    finish(fig, output)


def grouped(v):
    return f"{v:,}".replace(",", "{,}")


def path_decode(output):
    """Break one link of a difference cycle. The labels are pairs, not buses."""
    ring = cycle(5)
    letters = "ABCDE"
    q = [int(i in (0, 1, 4) and j in (0, 1, 4)) for i, j in ring.edges]
    xy = np.array([(x, 1) for x in range(5)]+[(x, 0) for x in range(4, -1, -1)], float)
    fig = plt.figure(figsize=(5.78, 1.42))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(-.39, 4.39), ylim=(-.35, 1.35))
    ax.axis("off")
    for a, ((x, y), (i, j)) in enumerate(zip(xy, ring.edges, strict=True)):
        col = TEAL if q[a] else INK
        bg = "#E2F3F1" if q[a] else "#F2F5F7"
        ax.text(x, y, f"{letters[i]}{letters[j]}  {q[a]}", size=9.8, color=col, weight="bold",
                va="center", ha="center", bbox=dict(boxstyle="round,pad=.35", fc=bg, ec=col, lw=.8))
        x2, y2 = xy[(a+1) % len(q)]
        if a == len(q)-1:
            ax.plot([0., 0.], [.21, .79], ls="--", color=AMBER, lw=1.3)
            ax.scatter(0., .5, marker="x", c=AMBER, s=58, lw=2.)
            continue
        delta = q[a]-q[a+1]
        ax.annotate("", xy=(x2, y2), xytext=(x, y),
                    arrowprops=dict(arrowstyle="-|>", color=GREY, lw=.9, shrinkA=20 if y == y2 else 12,
                                    shrinkB=20 if y == y2 else 12))
        ax.text((x+x2)/2+(.19 if x == x2 else 0), (y+y2)/2+(.15 if y == 1 and y2 == 1 else
                -.15 if y == y2 else 0), {1:"+1", 0:"0", -1:"−1"}[delta], color=GREY,
                size=9, va="center", ha="center")
    finish(fig, output)


def generate(folder):
    env = read(folder/"environment.json")
    require(all(env[k] == v for k, v in hashes().items()), "Rerun after any calculation change")
    proofs = read(folder/"proofs.json.gz")
    run = read(folder/"summary.json")
    design = run["design"]
    c = run["cases"]
    cyclic = read(folder/"cycle.json")
    require([r["d"] for r in cyclic] == list(range(4, 13)), "Run all cycle checks")
    vals = {a["horizon"]: a for a in design["curves"]}
    both = vals[48]
    price = both["loss"]["cost"]
    cheap = both["safe"]["cost"]
    normal = design["once"][1]["risk"]
    damaged = next(a["risk"] for a in design["twice"] if len(a["active"]) == 12 and a["n"] == 39)
    require(normal["max_one"] == 44 and normal["max_two"] == 55 and damaged["max_near"] == 8
            and all(v["distinct"] < 4083 for v in proofs["bad"]), "Bound changed")
    d = dict(Cost=f"{price:.1f}", Cheap=f"{cheap:.1f}", Extra=f"{price-cheap:.1f}",
             Basic=f"{both['plain']['cost']:.1f}", FastCap=grouped(damaged["samples"]),
             BinaryMin=grouped(design["scales"]["binary_floor"]),
             Sufficient=grouped(damaged["first_pass"]), SlowErr=f"{100*design['scales']['slow_error']:.2f}\\%",
             OneErr=f"{ceil(1.e5*damaged['upper'])/1000:.3f}\\%",
             ZeroErr=f"{ceil(1.e5*normal['upper'])/1000:.3f}\\%",
             FailCount=grouped(c["n6-67-4"]["history"]["fixed_fails"]),
             MinSlack=f"{c['n6-67-4']['history']['margin']:.2f}",
             ScoreCap=f"{c['n6-67-4']['history']['cap']:,.2f}",
             Feasible=str(design["feasible"]), Checks=str(design["tests"]),
             RobustN=grouped(run["controls"]["total"]["robust"]["right"]),
             PointN=grouped(run["controls"]["total"]["point"]["right"]),
             Early=grouped(run["controls"]["total"]["point"]["open"]))
    rows = []
    d["CycleChecks"] = grouped(sum(v["checks"] for v in cyclic))
    d["CycleRate"] = grouped(cyclic[-1]["samples"])
    for n in (39, 44, 48, 49, 66):
        v = vals[n]["loss"]
        rows.append(f"{n} & {v['p']:.0f} & {v['t']:.0f} & {v['cost']:.1f}")
    d["Plans"] = rows
    rows = []
    for name, v in c.items():
        if v["status"] != "ready":
            continue
        _, seed, level = name.split("-")
        one, two = [v["rates"][k]["correct"] for k in ("1800", "7200")]
        require(all(t["total"] == 1000 and t["undecided"] == 0 for t in v["rates"].values()),
                "Unexpected replay denominator")
        rows.append(f"{seed} & {len(v['active'])} & {level} & {v['erase']+1} & {grouped(one)} & {grouped(two)}")
    d["Replays"] = rows
    d["LpRows"] = [f"{v['d']} & {v['horizon']} & {v['actions']} & {grouped(v['pairs'])} & "
                   f"{v['iterations']} & {v['cost']:.1f}" for v in proofs["small"]
                   if v["metric"] == "hit" and v["demand"] == 2 and v["cost"] is not None
                   and (v["d"], v["horizon"]) in [(4, 5), (5, 9), (6, 11), (7, 15)]]
    lines = []
    for key, v in d.items():
        s = "\n"+"".join(t+" "+r"\\"+"\n" for t in v) if isinstance(v, list) else v
        lines.append(r"\newcommand{\%s}{%s}" % (key, s))
    for sub in ("report", "notes"):
        dest = ROOT/sub
        dest.mkdir(exist_ok=True)
        (dest/"generated.tex").write_text("\n".join(lines)+"\n", encoding="utf8")
        fig = dest/"figures"
        fig.mkdir(exist_ok=True)
        if sub == "report":
            wiring(fig/"maps.pdf")
            path(fig/"path.pdf")
            frontier(design, fig/"frontier.pdf")
            scaling(proofs["small"], fig/"scaling.pdf")
        else:
            path_decode(fig/"cycle.pdf")
            for item in ("maps", "path", "frontier", "scaling"):
                copyfile(ROOT/"report"/"figures"/(item+".pdf"), fig/(item+".pdf"))
    print("Generated", len(rows), "replays and", len(lines), "fields for each document.")


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("evidence", type=Path)
    generate(cli.parse_args().evidence)
