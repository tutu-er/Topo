"""Build both documents' figures and numerical fields from the checked study."""
from argparse import ArgumentParser
from math import ceil
from pathlib import Path
from shutil import copyfile

import numpy as np
from scipy.special import ndtri

from joint.paper import INK, GRID, TEAL, AMBER, GREY, finish, paths, plt
from multi.algebra import require
from multi.records import read
from .model import B, matched_point
from .study import ROWS, hashes


ROOT = Path(__file__).resolve().parent


def policy(rows, dest):
    c, n = ROWS["main"].c[0], ROWS["main"].n
    grid = np.linspace(B/n, B*.993, 1101)
    _, d, rho = np.array([matched_point(c, n, t) for t in grid]).T
    require(np.min(np.diff(rho)) > 0 and d[-1] > 4000, "Plot domain")
    low, high = [rows[k]["rho"] for k in ("cheap", "high")]
    r = rows["main"]
    chosen = r["plan"][-1]
    dp = r["loss"]-chosen
    fig = plt.figure(figsize=(3.5, 1.63))
    left = fig.add_axes([.122, .234, .387, .599])
    right = fig.add_axes([.596, .234, .377, .599])
    for ax, title in [(left, "Price varies"), (right, "Loss limit varies")]:
        ax.set_ylim(-.11, 2.12)
        ax.set_yticks([0, 1, 2])
        ax.grid(axis="y", lw=.5, color=GRID)
        ax.set_title(title, size=7.8, weight="bold", pad=5)
        ax.tick_params(length=2, pad=2)
    left.set_ylabel("Reserve (thousands)", size=7.1, labelpad=1)
    left.set_xlim(.8, 9.2)
    left.set_xticks([1, 3, 5, 7, 9])
    left.set_xlabel("Relative price  $p$", size=7.1, labelpad=1.)
    x = np.r_[1., low, rho[(rho > low) & (rho < high)], high, 9.]
    y = np.r_[2., 2., np.clip((4000-d[(rho > low) & (rho < high)])/1000, 0, 2), 0, 0]
    left.plot(x, y, color=TEAL, lw=1.7)
    left.scatter([low, high], [2., 0.], color=TEAL, s=12., zorder=5)
    left.text(1.12, 1.61, f"{low:.2f}", size=6.8, ha="left", color=TEAL)
    left.text(6.65, .39, f"{high:.2f}", size=6.8, color=TEAL)
    left.scatter([4.], [chosen/1000], marker="D", s=16, color=AMBER, zorder=6)
    right.set_xlim(0., 6.)
    right.set_xticks([0, 2, 4, 6])
    right.set_xlabel("Limit $L$ (thousands)", size=7.1, labelpad=1.)
    right.plot([0., dp/1e3, dp/1e3+2., 6.], [0., 0., 2., 2.], color=TEAL, lw=1.7)
    for key in ("less", "main", "more"):
        x, y = rows[key]["loss"]/1000, rows[key]["plan"][-1]/1000
        require(abs(y-np.clip(x-dp/1000, 0., 2.)) < 1e-5, "Policy values")
        right.scatter([x], [y], marker="D" if key == "main" else "o",
                      s=16 if key == "main" else 12, color=AMBER if key == "main" else TEAL, zorder=5)
    right.plot([4., 4.], [0, chosen/1000], lw=.75, ls=":", color=GREY)
    right.text(.20, 1.57, f"{chosen:,.0f}", size=7., color=AMBER, weight="bold")
    right.plot([1.81, 3.7], [chosen/1000]*2, lw=.8, color=AMBER)
    finish(fig, dest)


def convergence(runs, dest):
    fig = plt.figure(figsize=(3.5, 1.72))
    ax = fig.add_axes([.103, .245, .364, .592])
    gap = fig.add_axes([.602, .245, .376, .592])
    low, up = np.asarray(runs["main"]["single"]["trace"]).T[:2, :8]/1000
    x = np.arange(1, 9)
    ax.fill_between(x, low, up, color="#D8ECEB")
    ax.plot(x, up, "o-", color=TEAL, ms=2.7, lw=1.2)
    ax.plot(x, low, "v--", color=AMBER, ms=2.8, lw=1.1)
    ax.text(4.1, 63.16, "Upper", color=TEAL, size=7.)
    ax.text(4.1, 61.75, "Lower", color=AMBER, size=7.)
    ax.set_xticks([1, 3, 5, 7])
    ax.set_yticks([61.5, 62.5, 63.5])
    ax.set_ylim(61.13, 63.75)
    ax.set_title("Cost in thousands", size=7.5, weight="bold", pad=5)
    gap.set_title("Relative gap", size=7.5, weight="bold", pad=5)
    for k, color, style in [("cheap", INK, "--"), ("high", AMBER, ":"), ("main", TEAL, "-")]:
        row = runs[k]["single"]
        lo, hi = np.array(row["trace"]).T[:2]
        require(np.min(hi-lo) > 0, "Positive numerical gap")
        gap.semilogy(np.arange(1, len(hi)+1), hi/lo-1, ls=style, lw=1.25,
                     color=color, label=f"$p={ROWS[k].price}$")
    gap.set_xticks([1, 9, 17, 25])
    gap.set_yticks([1.e-2, 1.e-5, 1.e-8])
    gap.legend(loc="upper right", frameon=False, fontsize=6.3, handlelength=1.4,
               handletextpad=.42, borderpad=.1, labelspacing=.14)
    for a in [ax, gap]:
        a.grid(axis="y", lw=.5, color=GRID)
        a.tick_params(length=2., pad=1.6, labelsize=6.65)
    fig.text(.525, .038, "Bisection step", ha="center", size=7.45)
    finish(fig, dest)


def recovery(data, dest):
    x, y = data["whole"]["plan"][0], data["whole"]["plan"][-1]
    lo = x-data["loss"]
    fig, ax = plt.subplots(figsize=(5.75, 1.35))
    fig.subplots_adjust(left=.19, bottom=.2, top=.99, right=.97)
    ax.set(xlim=(0, 6000), ylim=(-.53, 2.51), yticks=[2, 1, 0],
           yticklabels=["Sent", "After loss", "After recovery"])
    ax.set_xticks([0, 1000, 2000, 3000, 4000, 5000, 6000])
    ax.tick_params(length=0, pad=4, labelsize=8.8)
    ax.spines.left.set_visible(False)
    ax.grid(axis="x", color=GRID, lw=.5)
    for row, start, width, color in [(2, 0, x, INK), (1, 0, lo, TEAL), (0, 0, lo, TEAL),
                                      (0, lo, y, AMBER)]:
        ax.barh(row, width, left=start, height=.68, color=color)
        ax.text(start+width/2, row, f"{width:,}", ha="center", va="center", color="white",
                weight="bold", size=9.2)
    ax.text(lo+y+115, 0, f"= {lo+y:,}", ha="left", va="center", weight="bold", size=9.)
    finish(fig, dest)


def fields(s):
    R, N, A = s["rows"], s["feeders"], s["aux"]
    t = R["main"]
    w, q = t["whole"], R["high"]["whole"]
    base, cheap, mixed = R["static"]["whole"], R["cheap"]["whole"], R["mixed"]
    six = R["six"]
    speed = A["sampling"]
    n = N["n6-61-4"]
    def num(v, k=0):
        return f"{v:,.{k}f}"
    full = cheap["cost"]+(t["price"]-R["cheap"]["price"])*cheap["plan"][-1]
    require(full < base["cost"] and full > w["cost"], "Full reserve comparison")
    fields = dict(
        SharedRate=num(speed["limits"]["pool"]["min_slots"]),
        FixedRate=num(speed["limits"]["fixed"]["min_slots"]),
        BareRate=num(speed["limits"]["none"]["min_slots"]),
        SlotLimit=num(speed["slots"]), SlotQuota=num(speed["quota"]),
        SlotRequired=num(speed["min_pool"]), SlotPeak=num(speed["peak"]),
        SlotCost=num(speed["slots"]*speed["trials"]+t["price"]*speed["min_pool"]),
        Single=num(six["plan"][0]-six["loss"], 2), SixCost=num(six["whole"]["cost"]),
        DesignCost=num(t["upper"], 2), BaseCost=num(base["cost"]), MainCost=num(w["cost"]),
        FullCost=num(full), CheapCost=num(cheap["cost"]), FirstCount=num(w["plan"][0]),
        LastCount=num(w["plan"][-2]), LeftCount=num(w["plan"][0]-t["loss"]),
        Survive=num(w["plan"][0]-t["loss"]+w["plan"][-1]),
        Reserve=num(w["plan"][-1]), Quota=num(t["plan"][0], 2),
        RawReserve=num(t["plan"][-1], 2), Residual=num(t["loss"]-t["plan"][-1], 2),
        Saved=num(base["cost"]-w["cost"]), Gain=num(100*(1-w["cost"]/base["cost"]), 2),
        Extra=num(full-w["cost"]), ExtraPct=num(100*(1-w["cost"]/full), 2),
        RateLow=num(R["cheap"]["rho"], 3), RateHigh=num(R["high"]["rho"], 3),
        BadRound=num(ceil(R["high"]["upper"])), Remainder=num(q["test"]["surplus"], 3),
        Near=num(q["test"]["cost"]), MixedCost=num(mixed["upper"], 2),
        MixedBase=num(R["mixstatic"]["upper"], 2), MixedWhole=num(mixed["whole"]["cost"]),
        MixedBackup=num(mixed["whole"]["plan"][-1]),
        MixedPct=num(100*(1-mixed["upper"]/R["mixstatic"]["upper"]), 2),
        MixedRise=num(R["mixup"]["upper"], 2), MainP=f"{w['success']:.7f}",
        Alias=num(A["extension"]["labels"]), Add=num(A["extension"]["extra"][0]),
        Expanded=num(A["extension"]["cost"]), LowQuota=num(100*A["outside"]["attainable"], 2),
        LowNaive=num(100*A["outside"]["fictitious"], 2),
        MaxScore=num(n["outside"]["max_score"], 2), GateValue=num(n["outside"]["cap"], 2),
        FitMiss=num(n["outside"]["frozen_misses"]), AltScore=num(n["inside"]["max_score"], 2),
        FlatHits=num(N["n6-61-0"]["correct"]), LineHits=num(n["correct"]),
        RobustHits=num(s["earlier"]["total"]["robust"]["right"]),
        PointHits=num(s["earlier"]["total"]["point"]["right"]),
        RowCount=len(R), LPmin=min(z["rounds"]["planes"] for z in R.values()),
        LPmax=max(z["rounds"]["planes"] for z in R.values()),
        MinSteps=min(z["rounds"]["single"] for z in R.values() if z["method"] == "bisect"),
        MaxSteps=max(z["rounds"]["single"] for z in R.values() if z["method"] == "bisect"),
        MainSteps=t["rounds"]["single"], Cross=len([v for v in R.values() if "single" in v["rounds"]]),
    )
    def tab(name, values):
        fields[name] = "\n"+"".join(" & ".join(map(str,row))+r" \\"+"\n" for row in values)
    tab("PlanRows", [(num(x["loss"]), x["price"], num(x["upper"], 2), num(x["whole"]["plan"][-1]),
                      num(x["whole"]["cost"]), x["rounds"]["single"]) for x in
                     (R[k] for k in ("cheap", "main", "high", "less", "more"))])
    tab("ReplayRows", [(k, v["outside"]["n"], v["outside"]["frozen_misses"],
                        num(v["outside"]["max_score"], 2), num(v["outside"]["cap"], 2),
                        v["correct"], v["errors"]) for k, v in N.items()])
    tab("MixedRows", [(k, num(R[j]["upper"], 2), num(R[j]["whole"]["cost"]),
                       num(R[j]["whole"]["plan"][-1]), R[j]["rounds"]["planes"])
                      for k, j in (("1", "mixlow"), ("2", "mixed"), ("3", "mixup"), ("4", "mixstatic"))])
    require(A["max_gap"] < 2.e-8 and w["success"] > .95, "Report gap and probability")
    require(all(not x["reruns"] for x in R.values()), "Recheck solver diagnostics")
    return "".join("\\newcommand{\\"+k+"}{"+str(v)+"}\n" for k,v in fields.items())


def make(data):
    require(all(read(data/"environment.json")[k] == v for k, v in hashes().items()), "Stale inputs")
    s = read(data/"summary.json")
    macros = fields(s)
    figs = ROOT/"report"/"figures"
    figs.mkdir(parents=True, exist_ok=True)
    paths(figs/"paths.pdf")
    policy(s["rows"], figs/"policy.pdf")
    convergence(read(data/"solutions.json.gz"), figs/"gap.pdf")
    notes = ROOT/"notes"/"figures"
    notes.mkdir(parents=True, exist_ok=True)
    for name in ("paths", "policy", "gap"):
        copyfile(figs/(name+".pdf"), notes/(name+".pdf"))
    recovery(s["rows"]["main"], notes/"recovery.pdf")
    for sub in ("report", "notes"):
        (ROOT/sub/"generated.tex").write_text(macros, encoding="utf8", newline="\n")
    print("Generated figures and table rows from", data)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("data", type=Path)
    make(cli.parse_args().data)
