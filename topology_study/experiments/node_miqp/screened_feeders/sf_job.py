"""The runs of the screened real feeders (PLAN_SF.md, P2 and P3) for remaining/jobqueue.py: one case, one process, one folder. PROP is unchanged.

  base OUT.jsonl                every passive case's data fingerprint, truth and size (made on the PC, checked by every run)
  check BASE.jsonl WORKERS      every prepared case built again on this machine and compared (no solver)
  run DIR KEY BASE.jsonl        PROP or SB on passive days; KEY: layout|draw|days|arm (F34SM|3|20|PROP)
  start DIR CASE                PROP's 5 + 0 start of a probing day
  day DIR CASE --kind noord|proposed --start ROWS      the day and its DUAL end with every check of remaining/jobs.py
  final GROUPDIR PLAN.json      the finished group: digests, settings, cases, data; writes SHA256SUMS
  plan FOLDER CODE OUTDIR       the groups for the queue (FOLDER: this folder's files on the server, CODE: the pinned checkout)

Layouts: S load x 1, S3 load x 3, SM load x 1 with M-Adaptive resources (ptid/runs/screened_case.py). A passive run is real_feeders.solve, as in RF2: arm WGT or SB, limits "mid",
the run budget, repaired R-hat, RNJ and RG at their fixed tolerances. A probing day is remaining/jobs.py's, with sf_tool.py in place of edp_span16.py."""

import json
import os
import sys
import time
import traceback
from dataclasses import replace
from pathlib import Path

ALL, PROBE = ("F83", "F101", "F100", "F397", "F34", "F95", "F36"), ("F101", "F34", "F397", "F95")
METERS = dict(F101=39, F397=59, F34=61, F95=61, F83=43, F100=41, F36=44)
HOURS = dict(F83=2.9, F101=2.5, F100=1.0, F397=3.2, F34=3.3, F95=3.3, F36=2.7)           # PROP on passive days, RF2
SB_HOURS = dict(F397=.2, F34=.6, F95=.4)
DAY = dict(F101=2.0, F397=3.1, F34=4.3, F95=4.7)                                         # a day with its end, E15


def cases():
    """{group: [(layout, draw, days, arm)]}: the passive runs."""
    both = lambda X, kind, D, draws: [(x+kind, k, d, a) for x in X for k in range(draws) for d in D for a in ("PROP", "SB")]
    return dict(SFP20=both(ALL, "S", (20,), 2), SFP8=both(ALL, "S", (8,), 2), SFX20=both(ALL, "S3", (20,), 2), SFX8=both(ALL, "S3", (8,), 2),
                SFH6=both(PROBE, "S", (6,), 2), SFM1=both(PROBE[:2], "SM", (6,), 4), SFM2=both(PROBE[2:], "SM", (6,), 4),
                SFML=[(x+"SM", k, d, "PROP") for x in PROBE for k in range(4) for d in (20, 8)])


def split(key):
    x, k, d, arm = key.split("|")
    return x, int(k), int(d), arm


def make(layout, draw, days):
    import sf_tool
    sf_tool.install()
    from ptid.runs import screened_case as SC
    return replace(SC.make(layout, 81, draw), hours=24*days)


def base(out):
    import real_feeders as RF
    from ptid.runs.node_study import Simulator
    seen = sorted({c[:3] for J in cases().values() for c in J})
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        for x, k, d in seen:
            f = make(x, k, d)
            fh.write(json.dumps(dict(case=f"{x}|{k}|{d}", name=f.name, n=f.n, der=f.der, truth=[list(c) for c in f.truth()[0]], fingerprint=RF.fingerprint(Simulator(f).history())))+"\n")
    print(len(seen), "cases")


def load(path):
    return {r["case"]: r for r in map(json.loads, open(path, encoding="utf-8"))}


def same(c, want):
    import real_feeders as RF
    from ptid.runs.node_study import Simulator
    f = make(*c)
    return (f.name, f.n, f.der, f.start, [list(x) for x in f.truth()[0]]) == (want["name"], want["n"], want["der"], 0, want["truth"]) and RF.same_data(
        RF.fingerprint(Simulator(f).history()), want["fingerprint"])


def check(basefile, workers):
    from concurrent.futures import ProcessPoolExecutor
    B, C = load(basefile), sorted({c[:3] for J in cases().values() for c in J})
    want = [B[f"{x}|{k}|{d}"] for x, k, d in C]
    with ProcessPoolExecutor(int(workers)) as pool:
        ok = list(pool.map(same, C, want))
    print(len(ok), "cases built,", ok.count(False), "differ", [c for c, o in zip(C, ok) if not o])
    return 0 if all(ok) else 3


def solve(key, basefile):
    import jobs
    import real_feeders as RF
    x, k, d, arm = split(key)
    jobs.need(any((x, k, d, arm) in J for J in cases().values()), f"refused: {key}")
    jobs.need(not os.environ.get("PTID_ETA_HOURS") and os.environ.get("PTID_PENALTY") == "p2" and os.environ.get("PIPE_REPAIR") == "1", "the settings of the environment")
    want, f = load(basefile)[f"{x}|{k}|{d}"], make(x, k, d)
    jobs.need([list(c) for c in f.truth()[0]] == want["truth"] and f.name == want["name"] and f.start == 0 and f.der == want["der"], "another case than prepared")
    RF.make = make                                                        # this process holds one job only
    test = os.environ.get("SF_TEST_SECONDS")
    if test:
        RF.R.STEPS = ((float("inf"), float(test)),)
    t = time.time()
    row = RF.solve((x, k, d, arm), want["fingerprint"])
    return dict(row, key=key, truth=want["truth"], repaired=True, test=test, wall=time.time()-t)


def final(D, path):
    import jobs
    jobs.final(D, path)
    n = dict(run=0, start=0, day=0)
    from ptid.runs import screened_case as SC
    for j in json.loads(Path(path).read_text())["jobs"]:
        what, folder = j["cmd"][3], D/"jobs"/j["id"]
        n[what] += 1
        if what == "run":
            r, (x, k, d, arm) = json.loads((folder/"row.json").read_text()), split(j["cmd"][5])
            w = load(j["cmd"][6])[f"{x}|{k}|{d}"]
            jobs.need(r["key"] == j["cmd"][5] and r["truth"] == w["truth"] and r["feeder"]["start"] == 0 and r["test"] is None and r["feeder"]["name"] == w["name"]
                      and all(abs(r["fingerprint"][q][i]-w["fingerprint"][q][i]) < 1e-9*w["fingerprint"][q][1] for q in w["fingerprint"] for i in (0, 1)), f"{j['id']}: another case")
        else:
            r, = jobs.rows(folder/("start.jsonl" if what == "start" else "day.jsonl"))
            jobs.need(jobs.name_of(r) == j["cmd"][5] and "RUN BUDGET: node MIQPs have" not in "".join(
                p.read_text(encoding="utf-8", errors="replace") for p in folder.glob("day.log")), f"{j['id']}: another case or a shortened day")
    print(f"SF CHECK PASSED: {n}")


AGAIN = ("noord_F397SM_1", "noord_F397SM_3", "proposed_F397SM_0", "proposed_F397SM_1", "proposed_F397SM_3")


def plan(folder, code, outdir):
    import plan as P
    env = {"PYTHONPATH": f"{code}/topology_study:{code}/topology_study/experiments/node_miqp/diagnostics:{folder}", "PTID_PENALTY": "p2", "PYTHONDONTWRITEBYTECODE": "1",
           "PIPE_REPAIR": "1", "PIPE_WRAPPER": f"{folder}/sf_tool.py", "PIPE_COMMIT": os.environ["PIPE_COMMIT"]}
    me = [P.PY, "-B", f"{folder}/sf_job.py"]
    order = dict(SFM1=10, SFP20=20, SFM2=30, SFH6=40, SFML=50, SFP8=60, SFX20=70, SFX8=80)
    feeder = lambda x: x.split("S")[0]
    for g, priority in order.items():
        J = [dict(id=f"{a}{d}_{x}_{k}", cmd=[*me, "run", "@DIR", f"{x}|{k}|{d}|{a}", f"{folder}/sf_base.jsonl"], needs=[], hours=HOURS[feeder(x)] if a == "PROP" else SB_HOURS.get(feeder(x), .1),
                  gb=P.gb(METERS[feeder(x)], d)) for x, k, d, a in cases()[g]]
        if g in ("SFM1", "SFM2"):
            for x in PROBE[:2] if g == "SFM1" else PROBE[2:]:
                for k in range(4):
                    c, i = f"main_edp_feeder_{x}SM_{k}_n{METERS[x]}_s81", f"{x}SM_{k}"
                    J.append(dict(id=f"start_{i}", cmd=[*me, "start", "@DIR", c], needs=[], hours=HOURS[x], gb=P.gb(METERS[x], 5)))
                    J += [dict(id=f"{kind}_{i}", cmd=[*me, "day", "@DIR", c, "--kind", kind, "--start", f"@GROUP/jobs/start_{i}/start.jsonl"], needs=[f"start_{i}"], hours=DAY[x], gb=P.gb(METERS[x], 6))
                          for kind in ("noord", "proposed")]
        write = lambda g, priority, J: (Path(outdir)/f"{g}.json").write_text(json.dumps(dict(group=g, priority=priority, after=[], env=env, jobs=J, final=[
            *me, "final", "@GROUP", f"{P.RUNS}/PIPE/plan/{g}.json"]), indent=1), encoding="utf-8")
        write(g, priority, J)
        if g == "SFM2":                               # the days that the first code could not end (a tree without lines) or had not begun
            write("SFM2b", 15, [dict(j, cmd=[c.replace("@GROUP", f"{P.RUNS}/PIPE/SFM2") for c in j["cmd"]], needs=[f"SFM2/{n}" for n in j["needs"]]) for j in J if j["id"] in AGAIN])
        print(f"{g:6s} {len(J):3d} jobs {sum(j['hours'] for j in J):6.1f} job-h, longest {max(j['hours'] for j in J):.1f} h, largest {max(j['gb'] for j in J):.1f} GB")


def main(a):
    if a[0] == "base":
        return base(a[1])
    if a[0] == "plan":
        return plan(*a[1:])
    if a[0] == "check":
        return check(*a[1:])
    os.environ.setdefault("PIPE_WRAPPER", str(Path(__file__).resolve().parent/"sf_tool.py"))
    import jobs
    if a[0] in ("start", "day"):
        import sf_tool
        sf_tool.install()
        from ptid.runs import screened_case as SC
        layout = a[2].split("_")[3]
        if SC.LAYOUTS.get(layout, ("", ""))[1] != "SM":
            print("WRONG: probing days run on the M cases only", a[2])
            return 3
        return jobs.main([*a, "--span16"])
    try:
        if a[0] == "final":
            return final(Path(a[1]), a[2])
        D, t = Path(a[1]), time.time()
        jobs.need(a[0] == "run", f"not a run: {a}")
        D.mkdir(parents=True, exist_ok=True)
        if not (D/"row.json").exists():
            jobs.save(D/"row.json", solve(a[2], a[3]))
        jobs.save(D/"done.json", dict(job=D.name, commit=jobs.PIN, seconds=round(time.time()-t, 1), outputs={"row.json": jobs.sha(D/"row.json")}))
    except jobs.Wrong as e:
        print("WRONG:", e, flush=True)
        return 3
    except AssertionError:                       # wrong data: repeating cannot help
        traceback.print_exc()
        return 3
    except Exception:
        traceback.print_exc()
        return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
