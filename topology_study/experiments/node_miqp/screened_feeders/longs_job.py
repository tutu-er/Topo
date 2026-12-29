"""F34, load x 3, scenarios 1 to 3: the second and third probing day after five ordinary days (PLAN_LONGS.md), for remaining/jobqueue.py. Everything of a day is long_job.py's, unchanged; this file only names
the cases and the two groups.

  base OUT.jsonl                the three cases' data fingerprints, truth and microgrids (made on the PC)
  check BASE.jsonl WORKERS      built again on this machine and compared, and the chain's tests (long_test.py) for each; no search
  day DIR CASE --kind noord|proposed --passive 5 --from DAY1DIR [DAY2DIR]        long_job.py's day
  final GROUPDIR PLAN.json      the finished group; writes SHA256SUMS
  plan FOLDER CODE OUTDIR       the groups LONGS2 (5+2) and LONGS3 (5+3, only after LONGS2 has passed)"""

import json
import os
import sys
from pathlib import Path

import long_job as L

FEEDER, SCENARIOS, X = "F34", (1, 2, 3), 5
FIRST = {1: "X3MB", 2: "X3MA", 3: "X3MB"}                             # the group of the stored start and first day
name = lambda k: f"main_edp_feeder_{FEEDER}{L.KIND}_{k}_n{L.S.METERS[FEEDER]}_s81"
L.FEEDERS, L.name = SCENARIOS, name                                   # long_job.main: the cases that it takes
L.S.cases = lambda: dict(LONGS=[(FEEDER+L.KIND, k, 8, "PROP") for k in SCENARIOS])


def facts(k):
    """long_job.facts for scenario k."""
    make = L.S.make
    L.S.make = lambda layout, _, days: make(layout, k, days)
    try:
        return L.facts(FEEDER)
    finally:
        L.S.make = make


def base(out):
    L.S.base(out)
    Path(str(out)+".facts").write_text(json.dumps({str(k): facts(k) for k in SCENARIOS}, indent=1), encoding="utf-8", newline="\n")


def check(basefile, workers):
    import long_test
    if L.S.check(basefile, workers) or json.loads(Path(basefile+".facts").read_text()) != json.loads(json.dumps({str(k): facts(k) for k in SCENARIOS})):
        return 3
    for k in SCENARIOS:
        long_test.main(FEEDER, None, k)
    return 0


def plan(folder, code, outdir):
    import plan as P
    env = {"PYTHONPATH": f"{code}/topology_study:{code}/topology_study/experiments/node_miqp/diagnostics:{folder}", "PTID_PENALTY": "p2", "PYTHONDONTWRITEBYTECODE": "1", "PIPE_REPAIR": "1",
           "PIPE_COMMIT": os.environ["PIPE_COMMIT"]}
    me = [P.PY, "-B", f"{folder}/longs_job.py"]
    for d, g, after, priority in ((2, "LONGS2", [], 40), (3, "LONGS3", ["LONGS2"], 41)):
        J = [dict(id=f"{q}_{FEEDER}_{k}_{X}p{d}", needs=[], hours=L.DAY[FEEDER], gb=P.gb(L.S.METERS[FEEDER], X+d), cmd=[
            *me, "day", "@DIR", name(k), "--kind", q, "--passive", str(X), "--from", f"{P.RUNS}/PIPE/{FIRST[k]}/jobs/{q}_{FEEDER}{L.KIND}_{k}", *([f"{P.RUNS}/PIPE/LONGS2/jobs/{q}_{FEEDER}_{k}_{X}p2"] if d == 3 else [])])
             for k in SCENARIOS for q in ("proposed", "noord")]
        (Path(outdir)/f"{g}.json").write_text(json.dumps(dict(group=g, priority=priority, after=after, env=env, jobs=J, final=[*me, "final", "@GROUP", f"{P.RUNS}/PIPE/plan/{g}.json"]), indent=1), encoding="utf-8")
        print(f"{g:7s} {len(J):3d} jobs {sum(j['hours'] for j in J):6.1f} job-h, largest {max(j['gb'] for j in J):.1f} GB, after {after or 'nothing'}")


def main(a):
    if a[0] in ("base", "check", "plan"):
        return dict(base=base, check=check, plan=plan)[a[0]](*a[1:])
    if a[0] not in ("day", "final") or a[0] == "day" and (len(a) not in (9, 10) or a[6] != str(X)):        # one or two days before this one
        print("WRONG: arguments", a)
        return 3
    return L.main(a)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
