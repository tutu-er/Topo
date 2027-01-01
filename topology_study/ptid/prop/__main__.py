"""python -m ptid.prop CASE [--seed 81] [--days 6] [--methods PROP NOORD RAND-H RAND-F EXC] [--repetitions 1] [--out FILE.jsonl]
python -m ptid.prop CASE --ordinary [--days 8]

CASE: a layout and a draw, as A1_0 or M2p_1. The start tree is found on all days but the last, the last day is probed by each
method; a spending rule follows PROP's day, so PROP is run first. --ordinary: no probing, Algorithm 1 on all the days. Writes
one row per day, checked before it is written; a refused one goes to FILE.jsonl.refused and ends the run."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from .baselines.spending import spent_by
from .evaluation.accuracy import accuracy
from .evaluation.check import problems
from .resources.cases import LAYOUTS, Case
from .resources.simulator import Simulator
from .run import METHODS, NOORD, PROP, run_day, run_ordinary, start_tree

DEVELOPMENT_SEEDS = range(81, 87)


def main():
    ap = argparse.ArgumentParser(prog="python -m ptid.prop", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case")
    ap.add_argument("--seed", type=int, default=81)
    ap.add_argument("--days", type=int, default=6)
    ap.add_argument("--methods", nargs="+", default=[PROP], choices=METHODS)
    ap.add_argument("--ordinary", action="store_true", help="no probing day: Algorithm 1 on all the days")
    ap.add_argument("--repetitions", type=int, default=1, help="of RAND-H and RAND-F")
    ap.add_argument("--out", type=Path)
    a = ap.parse_args()
    layout, draw = a.case.rsplit("_", 1)
    if layout not in LAYOUTS or a.seed not in DEVELOPMENT_SEEDS or a.days < 2:
        ap.error("a layout of resources.cases.LAYOUTS, a development seed (81 to 86) and at least two days")
    case = Case(layout, a.seed, int(draw), 24*a.days)
    sim = Simulator(case)
    show = lambda name, x: print(f"{name:10} MAST {x['kept']}/{x['n']}  right paths {x['right']}  lines {x['found']}/{x['lines']}, "
                                 f"{x['false']} false  cabinets {x['cabinets_found']}/{x['cabinets']}", flush=True)

    def write(row, end=""):
        if a.out:
            with open(f"{a.out}{end}", "a", encoding="utf-8") as f:
                f.write(json.dumps(row)+"\n")

    def keep(row):
        """Check a row, show it, write it."""
        bad = problems(row)
        if bad:
            write(row, ".refused")
            raise SystemExit(f"{row['method']}: the row is refused: {bad}")
        show(row["method"], row["accuracy"])
        c, e = row["certificate_count"], row.get("economics")
        print(f"{'':10} certified {c['correct']} right, {c['wrong']} wrong of {c['eligible']}"+("" if e is None else (
            f"; {e['hours']} hours with orders, {e['settled']:.0f} CNY, {e['kwh_delivered']:.1f} kWh")), flush=True)
        write(row)

    print(case.name)
    if a.ordinary:
        return keep(run_ordinary(case, sim))
    tree, start = start_tree(case, sim)
    show("start", accuracy(tree, case))
    plan = None
    need_plan = any(m not in (PROP, NOORD) for m in a.methods)
    for method in [m for m in METHODS if m in a.methods or (m == PROP and need_plan)]:
        for k in range(a.repetitions if method.startswith("RAND") else 1):
            row = dict(run_day(case, tree, method, None if method in (PROP, NOORD) else plan, k+1, sim), start=start)
            if method == PROP:
                plan = spent_by(row["day"])
            keep(row)


if __name__ == "__main__":
    main()
