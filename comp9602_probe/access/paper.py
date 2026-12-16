"""Generate vector figures and LaTeX tables directly from verified results."""
from argparse import ArgumentParser
from collections import Counter
from math import ceil
from pathlib import Path
from shutil import copyfile

import numpy as np
from matplotlib.patches import Polygon
from scipy.special import ndtri

from joint.paper import paths, finish, INK, TEAL, AMBER, GRID, plt
from multi.algebra import require
from multi.records import read, inputs
from .study import EXTRA, CAPS
from .pairing import FILES

ROOT = Path(__file__).resolve().parent


def convergence(data, target):
    fig = plt.figure(figsize=(3.5, 1.60))
    for j, (name, label) in enumerate([("small-21-0", "6 homes"), ("n6-61-0", "36 homes")]):
        row = data[name+"-80-1-0-None-joint"]
        lo, hi, _ = np.asarray(row["trace"]).T
        require(np.all(hi >= lo), "Displayed numerical gap")
        n = np.arange(1, 1+len(lo))
        ax = fig.add_axes([.11+j*.50, .234, .364, .581])
        ax.set_title(label, size=8., weight="bold", pad=3)
        ax.fill_between(n, lo, hi, color="#DBEDEB")
        ax.plot(n, hi, marker="o", color=TEAL, ms=2.45, lw=1.15)
        ax.plot(n, lo, marker="v", color=AMBER, ms=2.55, lw=1., ls="--")
        ax.set_xticks([1, 3, 5, 7, len(lo)])
        ax.set_yticks([128, 131, 134, 137] if not j else [365, 375, 385, 395])
        ax.tick_params(direction="out", length=2, pad=1.5)
        ax.grid(axis="y", color=GRID, lw=.5)
        ax.text(.96,.10,f'Gap {row["bounds"]["gap"]*1.e6:.2f} ppm',
                size=6.4,ha="right",transform=ax.transAxes)
    fig.text(.5,.036,"LP round",ha="center",size=7.3)
    finish(fig,target)


def value(rows, target):
    fig = plt.figure(figsize=(3.5, 1.72))
    ax = fig.add_axes([.142, .249, .812, .68])
    x = np.arange(len(CAPS))
    for n, label, style, colour in [(1,"One restricted meter","o-",TEAL),
                                     (2,"Two restricted meters","s--",AMBER)]:
        vs = [v for v in rows if len(v["limited"]) == n]
        require(tuple(v["cap"] for v in vs) == CAPS, "Cap sequence")
        values = [100*(1-r["joint"]["upper"]/r["mid"]["upper"]) for r in vs]
        ax.plot(x, values, style, label=label, color=colour, ms=3.4, lw=1.35,
                markerfacecolor=colour if n == 1 else "white")
    ax.set(xlim=(-.12,4.12), ylim=(-1.,27.1), yticks=[0,5,10,15,20,25])
    ax.set_xticks(x, labels=CAPS)
    ax.grid(axis="y", color=GRID, lw=.5)
    ax.set_ylabel("Sample reduction (%)", labelpad=2.3)
    ax.set_xlabel("Allowed restricted readings in 48 trials", labelpad=2.)
    ax.tick_params(length=2,pad=1.5)
    ax.legend(loc="lower right",frameon=False,fontsize=6.9,handlelength=1.6,borderpad=.22)
    finish(fig,target)


def regions(d, target):
    """Whitened closest means and the flat tree's triangular decision cell."""
    fig = plt.figure(figsize=(5.65,1.72))
    theta = np.array([np.pi/2, -np.pi/6, 7*np.pi/6])
    rays = np.column_stack((np.cos(theta), np.sin(theta)))
    for j, (h, title) in enumerate([(d/2,"Midpoint"), (-ndtri(.05/3),"Retuned")]):
        ax = fig.add_axes([.012+.5*j,.006,.476,.99])
        ax.set(aspect="equal",xlim=(-6,6),ylim=(-4.61,5.28))
        ax.axis("off")
        ax.add_patch(Polygon(-2*h*rays, fc="#DBEDEB", ec=TEAL, lw=1.1))
        for u, txt in zip(rays, ("AB","AC","BC")):
            ax.plot([0,d*u[0]],[0,d*u[1]],":",color="#8498A4",lw=.9)
            ax.plot(*(u*d),"o",ms=4.4,color=INK)
            ax.text(*(u*(d+.72)),txt,va="center",ha="center",size=7.7,weight="bold")
        ax.plot(0,0,"o",color=TEAL,ms=4.3)
        ax.text(0,-.73,"0",ha="center",va="center",color=TEAL,weight="bold",size=8.2)
        ax.text(.26,h/2,f"{h:.3f}",va="center",color=TEAL,size=7.4)
        ax.text(-5.94,4.47,title,size=8.1,weight="bold")
    finish(fig,target)


def line(values):
    return " & ".join(map(str, values))+r" \\"


def macros(ans, base, ext):
    rows, small, lim, plans = (ans[s] for s in ("rows","six","limits","plans"))
    require(ans["solves"] == 28 and ans["gap"] < 1e-6 and ans["checks"] == 120, "Run totals")
    require(Counter(ans["statuses"]) == {"Solved":3,"AlmostSolved":3} and
            ans["width"] < 6e-6 and ans["retries"] == 1, "Solver diagnostics")
    require(ans["hidden"] == 26 and len(plans) == 2 and ans["slack"] > 58, "Visibility")
    require([p["k"] for p in plans] == [1562,1885] and
            all(max(p["risk_upper"]) < .05 for p in plans), "Schedule")
    mixed, triple = ext["rows"]
    require(mixed["limited"] == [4, 9] and triple["limited"] == [4, 5, 6],
            "Unexpected pairing examples")
    all_runs = [x[z] for x in rows+ext["rows"] for z in ("joint","mid")]
    require(len(all_runs) == 32 and max(x["gap"] for x in all_runs) < 1.e-6
            and sum(x["retries"] for x in all_runs) == 1, "Reported LP widths")
    trials = [x["rounds"] for x in all_runs]
    table, fixed, limited = [], [], []
    for r in rows[:4]:
        a = r["mid_retuned"]["k_high"]
        if r["feeder"].startswith("small") and r["k"] == 1:
            # Evaluate the exact stationary mix to avoid drift from retuning
            # a nearly optimal midpoint plan.
            a = small["midpoint"]["k"]["k_high"]
        f = "6" if r["feeder"].startswith("small") else "36"
        table.append(line([f, f'$({r["b"]:g},{r["k"]})$',
                           "%.2f"%r["mid"]["upper"], "%.2f"%a, "%.2f"%r["dist_retuned"]["k_high"],
                           "%.2f"%r["joint"]["upper"], r["joint"]["rounds"]]))
    for name in ("distance","midpoint","joint"):
        t = small[name]
        label = {"distance": "最大化最小距离", "midpoint": "中点法最优", "joint": "联合设计"}[name]
        fixed.append(line([label, "%.2f"%(100*t["h"]), "%.2f"%(100*t["t"]),
                           "%.2f"%t["mid"]["k_high"], "%.2f"%t["k"]["k_high"]]))
    for r in rows[4:]:
        a,b = r["mid"]["upper"],r["joint"]["upper"]
        limited.append(line([len(r["limited"]),r["cap"],"%.2f"%a,"%.2f"%b,
                             "%.2f"%(b*r["cap"]/48),"%.2f"%(100*(1-b/a))]))
    old = [v for v in base["binary"] if "-BC-" in v["name"]]
    require(len(old) == 2 and all(v[j]["wrong"] == 0 for v in old for j in ("robust","point")),
            "Binary outcomes")
    def count(group,field):
        return f'{sum(v[group][field] for v in old):,}'
    first, second = rows[4], rows[10]
    prev = small["distance"]
    scalars = dict(Least=min(trials), Most=max(trials), FirstK=f'{first["joint"]["upper"]:.2f}',
                   NextK=f'{second["joint"]["upper"]:.2f}', FirstMid=f'{first["mid"]["upper"]:.2f}',
                   NextMid=f'{second["mid"]["upper"]:.2f}', Single=f'{lim["single"]:.2f}',
                   Double=f'{lim["double"]:.2f}', DoubleMid=f'{lim["double_mid"]:.2f}',
                   Gain=f'{100*lim["reduction"]:.2f}', RuleGain=f'{100*(1-prev["k"]["k_high"]/prev["mid"]["k_high"]):.2f}',
                   MixGain=f'{100*(1-small["joint"]["k"]["k_high"]/small["midpoint"]["k"]["k_high"]):.2f}',
                   SixLP=f'{rows[1]["joint"]["upper"]:.2f}', Unrestricted=f'{rows[3]["joint"]["upper"]:.2f}',
                   CappedFour=f'{rows[6]["joint"]["upper"]:.2f}', Flat=f'{100*small["risks"]["flat"]:.2f}',
                   Rival=f'{100*small["risks"]["other"]:.2f}', OneK=plans[0]["k"], TwoK=plans[1]["k"],
                   ACOK=count("robust","right"), ACOpen=count("robust","open"),
                   PointOK=count("point","right"), PointOpen=count("point","open"),
                   MixedK=f'{mixed["joint"]["upper"]:.2f}', Forced=mixed["forced"]["k"],
                   MixedInt=mixed["integer"]["k"], MixedGain=f'{100*mixed["law"]["saving"]:.2f}',
                   ThreeK=f'{triple["joint"]["upper"]:.2f}', ThreeInt=triple["integer"]["k"],
                   ThreeLow=f'{triple["integer"]["ideal"]["k_low"]:.4f}',
                   ThreeHigh=f'{triple["integer"]["full"]["k_high"]:.4f}',
                   Solves=len(trials), Worst=f'{ceil(max(t["gap"] for t in all_runs)*1.e9)/100:.2f}')
    for key,t in (("MainRows",table), ("FixedRows",fixed), ("LimitedRows",limited)):
        scalars[key]="\n"+"\n".join(t)+"\n"
    return "".join(r"\newcommand{"+"\\"+k+"}{"+str(v)+"}\n" for k,v in scalars.items())


def make(folder, baseline):
    ans, records = read(folder/"summary.json"), read(folder/"records.json.gz")
    ext = read(folder/"pairing.json.gz")
    require(records["files"] == inputs(EXTRA) and ext["files"] == inputs(FILES),
            "Regenerate the numerical evidence first")
    out = ROOT/"report"/"figures"
    out.mkdir(exist_ok=True)
    paths(out/"paths.pdf")
    convergence(records["data"],out/"bounds.pdf")
    value(ans["rows"],out/"access.pdf")
    body = macros(ans, read(baseline/"summary.json"), ext)
    for directory in [ROOT/"report",ROOT/"notes"]:
        src = body if directory.name == "notes" else body.split(r"\newcommand{\FixedRows}", 1)[0]
        (directory/"generated.tex").write_text(src,encoding="utf8",newline="\n")
    notes = ROOT/"notes"/"figures"
    notes.mkdir(exist_ok=True)
    for name in ("paths","bounds","access"):
        copyfile(out/(name+".pdf"), notes/(name+".pdf"))
    regions(ans["six"]["risks"]["d"],notes/"regions.pdf")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("--baseline",type=Path,required=True)
    args=parser.parse_args()
    make(args.folder,args.baseline)
