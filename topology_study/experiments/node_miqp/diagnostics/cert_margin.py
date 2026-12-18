"""Phase R (2026-12-16, the user: "Reconsider and calibrate m ... Distinguish its roles in leader switching, question
closure and certification"): the certification role offline. A certificate (node_probe2.certify) decides a cabinet
line when its node flip test's lower gap (node_study.node_label's gap_low: a bound over every rival at the node, from
one node MIQP whose limit does not depend on m) and its one-meter gap are both at least m. So one certify per line
gives the certificate at every m: certified at m = ln K iff min(node gap, meter gap) >= ln K.

For each tree it logs, per line, the two gaps:
  the true cabinet lines the tree found (f.root_lines(), as the rows' `certified`), and
  every false cabinet line of the tree (wrong_cert_check.false_cabinets: a cabinet line whose meters are not a true
  line, as the full wrong-certificate check),
on the data the tree was made from (wrong_cert_check's rebuild: Algorithm 1's rows on the case's days; a probing
rung's start on its passive days and each day's tree on those days and the probing day rebuilt from its logged
orders), with the method's limits (Algorithm 1's rows: Settings.cert_seconds or 60 s; probing rows: 60 s). Where an
Algorithm 1 row logs the method's own gaps of the true lines (`cert_gaps`), they are used as logged.
Writes one JSON line per (file, case, arm or side). Run from topology_study:
    python -B experiments/node_miqp/diagnostics/cert_margin.py OUT.jsonl ROWS [ROWS ...] [--arms VA,VAS]
        [--sides start,day 1] [--workers W]
"""
import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wrong_cert_check import false_cabinets, feeder, model_for, name_of     # noqa: E402


def gaps(model, lines, line, n, seconds):
    from ptid.runs.node_probe2 import certify
    c = certify(model, lines, line, n, seconds)
    return dict(node=round(float(c["node_gap"]), 3), meter=round(float(c["meter_gap"]), 3),
                decided=bool(c["decided"]))


def lines_of(model, f, tree, seconds, logged=None):
    """[(kind, size, gaps)] of the tree's found true cabinet lines and its false cabinet lines."""
    from ptid.runs.node_probe2 import meter_lines
    lines, false = false_cabinets(f, tree)
    meter, line_of = meter_lines(lines, f.n)
    out = []
    for j, rl in enumerate(f.root_lines()):
        if rl in line_of:
            g = (logged or [None]*len(f.root_lines()))[j]
            g = dict(node=round(g["node"], 3), meter=round(g["meter"], 3), logged=True) if g else \
                gaps(model, lines, line_of[rl], f.n, seconds)
            out.append(dict(kind="true", size=len(rl), **g))
    for g, C in false.items():
        out.append(dict(kind="false", size=len(g), line=list(g), **gaps(model, lines, C, f.n, seconds)))
    return out


def alg1_job(fn, r, arms):
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import Simulator
    f = feeder(r, 8)
    settings = mc.arm_settings(mc.limits(r.get("limits") or "mid"))
    data, res = None, []
    for a, x in r["arms"].items():
        if a not in arms or "certified" not in x:
            continue
        if data is None:
            data = Simulator(f).history()
        lines, _ = false_cabinets(f, x["tree"])
        seconds = (settings[a].cert_seconds if a in settings else 0.) or 60.
        model = model_for(data, lines, f.n, r.get("load_modelled"))
        res.append(dict(file=Path(fn).name, case=name_of(r), side=a, n=f.n, days=f.hours//24,
                        ncab=len(f.root_lines()), lines=lines_of(model, f, x["tree"], seconds, x.get("cert_gaps"))))
    return res


def rung_job(fn, r, sides):
    from ptid.runs import households, main_cases as mc, probe_cert as P
    from ptid.runs.node_probe2 import SECONDS
    from ptid.runs.node_study import Simulator
    f = feeder(r, 8)
    res = []
    for k, S in sorted(r.get("splits", {}).items()):
        if not S or not S.get("days"):
            continue
        k = int(k)
        f = replace(f, hours=S.get("hours") or f.hours, pf=mc.pf_of(S))
        sim = Simulator(f)
        start = f.hours-24*k
        data = sim.hours(0, start)
        todo = [("start", S["start"], data)]
        kind = households.kind_of(S.get("switches"))
        P.battery_days(f, len(S["days"]), kind)         # the battery world's M days: one (D20 review, F1)
        for d, day in enumerate(S["days"]):
            data = P.rebuild_day(f, sim, data, start+24*d, day["hourly"], kind)
            todo.append((f"day {d+1}", day, data))
        for side, x, dat in todo:
            if side not in sides:
                continue
            lines, _ = false_cabinets(f, x["tree"])
            model = model_for(dat, lines, f.n, x.get("load") is not None)
            res.append(dict(file=Path(fn).name, case=name_of(r), side=side, split=k, n=f.n, days=f.hours//24,
                            ncab=len(f.root_lines()), lines=lines_of(model, f, x["tree"], SECONDS)))
    return res


def main():
    p = argparse.ArgumentParser()
    p.add_argument("out")
    p.add_argument("rows", nargs="+")
    p.add_argument("--arms", default="VA,VAS,VAL0")
    p.add_argument("--sides", default="start,day 1")
    p.add_argument("--workers", type=int, default=4)
    a = p.parse_args()
    arms, sides = set(a.arms.split(",")), set(a.sides.split(","))
    done = set()
    if Path(a.out).exists():                    # resume by (file, case)
        done = {(x["file"], x["case"]) for x in map(json.loads, open(a.out)) if x}
    jobs = []
    with ProcessPoolExecutor(a.workers) as pool:
        for fn in a.rows:
            for r in (json.loads(x) for x in open(fn) if x.strip()):
                if (Path(fn).name, name_of(r)) in done:
                    continue
                jobs.append(pool.submit(rung_job, fn, r, sides) if "splits" in r else
                            pool.submit(alg1_job, fn, r, arms))
        for j in as_completed(jobs):
            res = j.result()
            with open(a.out, "a") as out:
                for x in res:
                    out.write(json.dumps(x)+"\n")
            for x in res:
                print(x["file"], x["case"], x["side"], len(x["lines"]), "lines", flush=True)
    print("done", a.out, flush=True)


if __name__ == "__main__":
    main()
