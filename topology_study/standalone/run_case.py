"""Run PROP on one case at one of the paper's experiment points; print the measures and write the row to results/.

    python run_case.py --layout A1 --draw 0 --seed 81                 # 8 + 0: Algorithm 1 on the 8 passive days
    python run_case.py --layout A1 --draw 0 --seed 81 --days 6        # 6 + 0 (--days 5: 5 + 0)
    python run_case.py --layout A1 --draw 0 --seed 81 --start         # the 5 + 0 start of the 5 + 1 rung
    python run_case.py --layout M2p --draw 0 --seed 81 --probe        # 5 + 1 (start, probing day, DUAL) and 6 + 0

x + 0 is Algorithm 1 on the case's first x days (the P2 price's eta_s from all of them). The 5 + 0 start is Algorithm 1
on the first 5 days of the 6-day case, as the rung starts (the study's day_replay starts: refit, eta_s from those 120
hours; on the same readings as 5 + 0, it differs from it only in the certificate of the start's row). 5 + 1 is that
start, one probing day (Algorithm 2) and DUAL at the day's end, judged against 6 + 0, Algorithm 1 on the same 6 days,
case by case.

The measures, in the order of the study's tables: MAST accuracy, right paths, behind cabinets, cabinet lines found,
false lines, F1; then the solver check (the topology search's MIQPs proved and stopped, the stopped ones' gaps in H and
how many are at least m) and the seconds; then the certificates (true cabinet lines certified, false cabinet lines
certified: every false cabinet line of the tree that passes the certificate).
"""
import argparse
import json
import math
import os
import subprocess
import time
from pathlib import Path

for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(key, "1")          # one thread per worker; Gurobi uses Threads=1 in every solve

HERE = Path(__file__).resolve().parent
VERIFIED_H = .01     # alg1.VERIFIED_H (kept here so that reading rows needs no Gurobi)
PASSIVE = 5     # the rung's passive days: 5 + 1 against 6 + 0 (the paper's point; --passive changes it)


def code_version():
    """Only a tracked, clean standalone can supply a reusable Git identity."""
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=HERE, stderr=subprocess.DEVNULL, timeout=30).strip()

    try:
        git("ls-files", "--error-unmatch", "--", "run_case.py", "run_all.py", "alg1.py", "alg2.py",
            "cases.py", "datafp.py", "topo/runs/probe_cert.py")
        commit = git("rev-parse", "--verify", "HEAD").decode("ascii")
        dirty = bool(git("status", "--porcelain", "--untracked-files=all", "--", "."))
        return dict(commit=commit, dirty=dirty)
    except (OSError, subprocess.SubprocessError):
        return dict(commit=None, dirty=None)


def validate_request(point, days, passive, hidden):
    if point not in ("x0", "start", "probe"):
        raise ValueError(f"unknown experiment point: {point}")
    length = days if point == "x0" else passive
    if type(length) is not int or length < 1:
        raise ValueError("days or passive days must be a positive integer")
    if hidden:
        if (len(hidden) != 3 or hidden[0] not in ("board", "cabinet", "end") or
                hidden[2] not in ("homes", "lights", "charger", "pv") or
                type(hidden[1]) not in (int, float) or not math.isfinite(hidden[1]) or hidden[1] <= 0):
            raise ValueError("hidden needs board|cabinet|end, a positive finite share, and homes|lights|charger|pv")


def x0(f, days):
    """x + 0: Algorithm 1 on the case's first `days` days, eta_s from all of them (the study's PTID_ETA_HOURS unset)."""
    import alg1
    import cases
    import alg2
    with alg2.eta(None):
        out = alg1.algorithm1(cases.readings(f, days))
    groups = [sorted(i for i in json.loads(L) if i < f.n) for L, c in out["certified"].items() if c["decided"]]
    return dict(out, **certificates(f, out["tree"], groups), load_accuracy=cases.load_accuracy(f, out["load"]))


def certificates(f, tree, groups):
    """One certificate report for Algorithms 1 and 2 (2026-12-19 audit): `groups` are the meter sets of every cabinet
    line of the output tree that passes the certificate (node_probe2.certify, 60 s; Algorithm 1 certifies every
    cabinet line, alg2.false_certified re-checks every false one: the full check). certified_true: per true cabinet line
    of f.root_lines(), certified or not; false_certified: every certified group that is not a true line (all sizes;
    node_probe2.outcome's `wrong` counts only those over half the meters and is reported as wrong_big)."""
    true = set(map(tuple, f.truth()[0]))
    g = {tuple(sorted(x)) for x in groups}
    false = sorted(list(x) for x in g if x not in true)
    import cases
    return dict(certified_true=[tuple(sorted(L)) in g for L in f.root_lines()], false_certified=false,
                wrong_big=sum(len(x) > f.n/2 for x in false),
                accuracy=cases.accuracy(f, tree, [tuple(sorted(x)) for x in g]))


def run(layout, seed, draw, point="x0", days=8, passive=PASSIVE, hidden=(), plain=True):
    """One experiment point on one case. point "x0": x + 0 with x = days; "start": the (passive + 0) start of the
    rung passive + 1; "probe": the rung passive + 1 (start, probing day, DUAL) and, unless plain is False,
    (passive + 1) + 0 on the same days."""
    validate_request(point, days, passive, hidden)
    import alg2
    import cases
    import datafp
    data = datafp.runtime_fingerprint()
    if point == "x0":
        f = cases.case(layout, seed, draw, hidden=hidden, days=days)
    else:
        days = passive+1
        f = cases.case(layout, seed, draw, hidden=hidden, days=days)
    t0 = time.perf_counter()
    row = dict(case=f.name, layout=layout, seed=seed, draw=draw, point=point, days=days,
               passive=None if point == "x0" else passive, code=code_version(), data=data,
               hidden=list(hidden), plain=bool(plain), config=config())
    if point == "x0" or (point == "probe" and plain):
        row["alg1"] = x0(f, days)
    if point == "start":
        _, _, _, S = alg2.start(f, 1, budget=alg2.BUDGET)
        row["start"] = side(f, S)
    if point == "probe":
        rung = alg2.ladder(f, 1, budget=alg2.BUDGET)
        d = rung["days"][-1]
        row["ladder"] = dict(passive=passive, k=1, start=side(f, rung["start"]),
                             end=side(f, d, cost=d["cost"], settled=d["settled"], hours=d["hours"],
                                      dual={k: d["dual"][k] for k in ("path", "H", "H_N", "H_L", "identical",
                                                                       "shared", "seconds")}),
                             settings=rung["settings"], switches=rung["switches"], seconds=rung["seconds"])
    row["seconds"] = round(time.perf_counter()-t0)
    return row


def config():
    """What this process runs with, read from the live objects (2026-12-19 audit: recorded settings must be the ones
    executed): Algorithm 1's settings, the P2 price's penalty, Gurobi's version, the order cap's share and window."""
    from dataclasses import asdict
    import alg1
    import alg2
    import gurobipy
    from topo.runs import probe_cert
    return dict(alg1=asdict(alg1.settings()), penalty="p2 (folded in topo/)", p_s="2 (folded in topo/)",
                verified_h=alg1.VERIFIED_H, gurobi=".".join(map(str, gurobipy.gurobi.version())),
                budget=list(alg2.BUDGET), order_seconds=probe_cert.ORDER_SECONDS, order_gap=probe_cert.ORDER_GAP,
                order_cap=dict(share=probe_cert.AGG_SHARE, window="the passive hours (the data's)"))


def side(f, x, **more):
    """A rung's start or end: its tree, certificates (the true cabinet lines it certified, in the order of
    f.root_lines(); every false cabinet line that passes the certificate), the unmetered load's place when it is
    modelled, the solver check, the seconds and the measures."""
    groups = [list(L) for L, c in zip(f.root_lines(), x["certified"]) if c]+[list(g) for g in x["false_certified"]]
    return dict(tree=x["tree"], certified=x["certified"], load=x.get("load"), solver=x["solver"],
                seconds=x["seconds"], eta_hours=x["eta_hours"], **certificates(f, x["tree"], groups), **more)


def solver_text(s):
    """The solver check in one cell: the topology search's MIQPs proved / all, and the stopped ones with their gaps in
    H (and how many are at least m)."""
    tree, node = s["topology_tree"], s["topology_node"]
    n, proved = tree["n"]+node["n"], tree["proved"]+node["proved"]
    stopped = tree["gaps_h"]+node["gaps_h"]
    gaps = "" if not stopped else (" (gaps " + ", ".join("none" if g is None else f"{g:.2f}" for g in stopped) +
                                   f" H; {tree['gap_at_least_m']+node['gap_at_least_m']} at least m, "
                                   f"{stopped.count(None)} unknown)")
    verified = tree.get("verified", 0)+node.get("verified", 0)
    return (f"MIQPs {proved}/{n} solver-optimal (status 2, within MIPGap; {verified} with a logged gap at most "
            f"{VERIFIED_H} H), {len(stopped)} stopped{gaps}")


def line(name, a, solver, seconds):
    """One row of measures in the tables' order."""
    pct = lambda x: "-" if x is None else f"{100*x:.1f}%"
    return (f"{name}: MAST accuracy {pct(a['mast'])}, right paths {pct(a['right'])}, behind cabinets "
            f"{pct(a['behind'])}, cabinet lines {a['found']}/{a['cabinets']} found, false lines {a['extra']}, F1 "
            f"{a['f1']:.3f}; {solver_text(solver)}; {seconds:.0f} s; {a['certified']} certified, "
            f"{a['certified_wrong']} false certified")


def show(row):
    if "alg1" in row:
        a = row["alg1"]
        print(line(f"{row['case']} {row['days']}+0", a["accuracy"], a["solver"], a["seconds"]) +
              f" ({len(a['passes'])} passes, {a['stop']})")
    if "start" in row:
        s = row["start"]
        print(line(f"{row['case']} {row['passive']}+0 start", s["accuracy"], s["solver"], s["seconds"]))
    if "ladder" in row:
        L = row["ladder"]
        x, s, e = L["passive"], L["start"], L["end"]
        print(line(f"{row['case']} {x}+0 start", s["accuracy"], s["solver"], s["seconds"]))
        print(line(f"{row['case']} {x}+1 (DUAL: T_{e['dual']['path']})", e["accuracy"], e["solver"], e["seconds"]) +
              f"; committed {e['cost']:.0f} CNY, settled {e['settled']:.0f} CNY, {e['hours']} order hours")
        if "alg1" in row:                                           # x + 1 against (x + 1) + 0, the same Algorithm 1
            d = e["accuracy"]["mast_kept"]-row["alg1"]["accuracy"]["mast_kept"]
            print(f"{row['case']} {x}+1 against {x+1}+0: {'better' if d > 0 else 'worse' if d < 0 else 'equal'} "
                  f"({e['accuracy']['mast_kept']} against {row['alg1']['accuracy']['mast_kept']} of "
                  f"{e['accuracy']['n']} meters kept)")
        for name in ("start", "end"):
            if L[name]["load"] is not None and "path_right" in L[name]["load"]:
                print(f"{row['case']} the load's path at the {name}: {'right' if L[name]['load']['path_right'] else 'wrong'}"
                      f", {'decided' if L[name]['load'].get('decided') else 'open'}")


def out_name(row):
    point = {"x0": f"_{row['days']}p0", "start": f"_start{row['passive']}p0",
             "probe": f"_probe{row['passive']}p1"}[row["point"]]
    return f"{row['case']}{point}.json"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--layout", required=True)
    p.add_argument("--seed", type=int, default=81)
    p.add_argument("--draw", type=int, default=0)
    p.add_argument("--days", type=int, default=8, help="x of x + 0 (8, 6 or 5; default 8)")
    p.add_argument("--start", action="store_true", help="the rung's start: Algorithm 1 on the first --passive days "
                   "of the (--passive + 1)-day case")
    p.add_argument("--probe", action="store_true", help="the rung --passive + 1 (default 5 + 1) with Algorithm 2 and "
                   "DUAL, against Algorithm 1 on the same days")
    p.add_argument("--passive", type=int, default=PASSIVE, help="with --start or --probe: the passive days (default 5)")
    p.add_argument("--only-ladder", action="store_true", help="with --probe: skip the (x + 1) + 0 run")
    p.add_argument("--hidden", default="", help="an unmetered load: place,share,kind (e.g. cabinet,0.10,homes)")
    p.add_argument("--out", default=None)
    a = p.parse_args()
    if a.start and a.probe:
        p.error("select only one of --start and --probe")
    if a.only_ladder and not a.probe:
        p.error("--only-ladder requires --probe")
    point = "probe" if a.probe else "start" if a.start else "x0"
    hidden = ()
    try:
        if a.hidden:
            place, share, kind = [v.strip() for v in a.hidden.split(",")]
            hidden = (place, float(share), kind)
        validate_request(point, a.days, a.passive, hidden)
    except ValueError as exc:
        p.error(str(exc))
    row = run(a.layout, a.seed, a.draw, point, a.days, a.passive, hidden, not a.only_ladder)
    out = Path(a.out) if a.out else HERE/"results"/out_name(row)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(row, default=str), encoding="utf-8")
    show(row)
    print("written", out)


if __name__ == "__main__":
    main()
