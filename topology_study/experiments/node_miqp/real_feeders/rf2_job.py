"""RF2: PROP and SB on the real feeders with lines from 0.5 milliohm on, 8 / 12 / 16 / 20 passive days from the first hour of the record
(PLAN_RF.md, section 5). One case, one process, one folder, for remaining/jobqueue.py. PROP is unchanged; the runs use the same limits, run
budget, R-hat check and code (fbe496d) as the test of 2026-12-23.

  base ROWS.jsonl OUT.jsonl     every case's data fingerprint, network and the stored row it may use instead (equal data, network, start)
  list                          the runs
  run DIR KEY BASE.jsonl        KEY: layout|draw|days|arm|ohm in milliohm (F34|0|20|PROP|0.5)
  final GROUPDIR PLAN.json      jobs.py's check of a finished group, then start, threshold, network and data of every row

Draw 0 has E15's meter noise. Draw 1 has its own random meter noise (stream 9101): both draws would otherwise share it. So the two draws are
two simulations on the same load record and the same meters (the fixed gain errors are equal), not two feeders."""

import json
import os
import sys
import time
import traceback
from dataclasses import replace
from pathlib import Path

import rf_cases as C

STREAM = {0: None, 1: 9101}
HOURS = dict(F397=3.2, F34=3.4, F95=3.3, F83=2.9, F36=2.9, F100=1.0, F101=2.4, FIEEE=.3)         # stored PROP runs
SB_HOURS = dict(F397=.2, F34=.7, F95=.45, FIEEE=.05)
METERS = dict(F397=68, F34=78, F95=74, F83=51, F36=52, F100=49, F101=50, FIEEE=55)


def cases():
    return [(x, k, d, ohm) for x in C.FEEDERS+C.APART for ohm in ((.5, 1.) if x == "F36" else (.5,)) for k in C.DRAWS for d in C.DAYS]


def cid(x, k, d, ohm):
    return f"{x}_{k}@{d}#{ohm:g}"


def key(x, k, d, arm, ohm):
    return f"{x}|{k}|{d}|{arm}|{ohm:g}"


def streams(k):
    """The random meter noise of draw k, in this process only."""
    from ptid.runs import node_study as NS
    old = NS.Meters.__init__

    def init(self, f):
        old(self, f)
        if STREAM[k] is not None:
            self.f = replace(f, seed=STREAM[k])               # Meters reads its seed and size only for the noise stream
    NS.Meters.__init__ = init
    return old


def fresh(x, k, d, ohm):
    from ptid.runs import node_study as NS
    old = streams(k)
    try:
        f = C.make(x, k, d, 0, ohm*1e-3)
        return f, NS.Simulator(f).history()
    finally:
        NS.Meters.__init__ = old


def base(rows, out):
    import real_feeders as RF
    from ptid.runs.node_study import feeder_dict
    old = {}
    for r in map(json.loads, open(rows, encoding="utf-8")):
        old[r["key"]] = r
    use = 0
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        for x, k, d, ohm in cases():
            f, data = fresh(x, k, d, ohm)
            p, net = RF.fingerprint(data), json.loads(json.dumps(feeder_dict(f), default=list))
            same = {}
            for arm in RF.ARMS:
                r = old.get(f"{x}|{k}|{d}|{arm}")
                if r and RF.same_data(p, r["fingerprint"]):
                    diff = [q for q in net if r["feeder"].get(q) != net[q]]
                    assert not diff and r["feeder"]["start"] == 0, (x, k, d, diff)
                    same[arm] = r["key"]
            use += len(same)
            fh.write(json.dumps(dict(case=cid(x, k, d, ohm), n=f.n, start=f.start, fingerprint=p, truth=[list(c) for c in f.truth()[0]], stored=same))+"\n")
    print(f"{len(cases())} cases, {use} runs stored already")


def load(path):
    return {r["case"]: r for r in map(json.loads, open(path, encoding="utf-8"))}


def todo(B, only=None):
    """The runs still to do: longest first within the queue."""
    return [(x, k, d, a, ohm) for x, k, d, ohm in cases() for a in ("PROP", "SB") if a not in B[cid(x, k, d, ohm)]["stored"]]


def plan(name, path, folder):
    """The group for plan.py."""
    import plan as P
    J = []
    for x, k, d, a, ohm in todo(load(path)):
        i = f"{a}{d}_{x}_{k}"+("_1mohm" if ohm == 1. else "")
        J.append(dict(id=i, cmd=[P.PY, "-B", f"{folder}/rf2_job.py", "run", "@DIR", key(x, k, d, a, ohm), f"{folder}/rf2_base.jsonl"], needs=[],
                      hours=HOURS[x] if a == "PROP" else SB_HOURS.get(x, .1), gb=P.gb(METERS[x], d)))
    g = json.loads(json.dumps(P.group(name, 70, J, env={"PIPE_REPAIR": "1"})).replace(f":{P.Q}\"", f":{folder}\""))
    g["final"] = [P.PY, "-B", f"{folder}/rf2_job.py", "final", "@GROUP", f"{P.RUNS}/PIPE/plan/{name}.json"]
    return g


def solve(name, basefile, steps=None):
    import jobs
    import real_feeders as RF
    import rhat_repair
    x, k, d, arm, ohm = name.split("|")
    k, d, ohm = int(k), int(d), float(ohm)
    want = load(basefile)[cid(x, k, d, ohm)]
    jobs.need((x, k, d, ohm) in cases() and arm in RF.ARMS, f"refused: {name}")
    jobs.need(not os.environ.get("PTID_ETA_HOURS") and os.environ.get("PTID_PENALTY") == "p2", "the penalty's settings")
    rhat_repair.install()
    streams(k)                                                                # this process holds one job only
    RF.make = lambda layout, draw, days: C.make(layout, draw, days, 0, ohm*1e-3)
    if steps:
        RF.R.STEPS = steps
    f = RF.make(x, k, d)
    jobs.need([list(c) for c in f.truth()[0]] == want["truth"] and f.start == 0 and f.n == want["n"], "another network than prepared")
    t = time.time()
    row = RF.solve((x, k, d, arm), want["fingerprint"])
    return dict(row, key=name, ohm=ohm, stream=STREAM[k], truth=want["truth"], repaired=True, wall=time.time()-t)


def final(D, path):
    import jobs
    jobs.final(D, path)
    B, n = load(Path(__file__).resolve().parent/"rf2_base.jsonl"), 0
    for j in json.loads(Path(path).read_text())["jobs"]:
        r = json.loads((D/"jobs"/j["id"]/"row.json").read_text())
        x, k, d, arm, ohm = j["cmd"][5].split("|")
        w = B[cid(x, int(k), int(d), float(ohm))]
        jobs.need(r["key"] == j["cmd"][5] and r["feeder"]["start"] == 0 and r["truth"] == w["truth"] and r["ohm"] == float(ohm)
                  and r["stream"] == STREAM[int(k)] and r["fingerprint"]["Y"][0] and abs(r["fingerprint"]["Y"][1]-w["fingerprint"]["Y"][1]) < 1e-9*w["fingerprint"]["Y"][1],
                  f"{j['id']}: another case")
        n += 1
    print(f"RF2 CHECK PASSED: {n} runs")


def main(a):
    if a[0] == "base":
        return base(a[1], a[2])
    if a[0] == "list":
        J = [(x, k, d, a_, o) for x, k, d, o in cases() for a_ in ("PROP", "SB")]
        print(len(cases()), "cases,", len(J), "runs")
        return
    if a[0] == "plan":
        g = plan("RF2", a[1], a[2])
        Path(a[3]).write_text(json.dumps(g, indent=1), encoding="utf-8")
        print(f"RF2 {len(g['jobs'])} jobs, {sum(j['hours'] for j in g['jobs']):.0f} job-h, longest {max(j['hours'] for j in g['jobs']):.1f} h, "
              f"largest {max(j['gb'] for j in g['jobs']):.1f} GB, PROP runs {sum(j['id'].startswith('PROP') for j in g['jobs'])}")
        return
    import jobs
    try:
        if a[0] == "final":
            return final(Path(a[1]), a[2])
        D = Path(a[1])
        jobs.need(a[0] == "run" and os.environ.get("PIPE_REPAIR") == "1", "not a run of the queue")
        D.mkdir(parents=True, exist_ok=True)
        t = time.time()
        if not (D/"row.json").exists():
            steps = json.loads(os.environ["RF2_TEST_STEPS"]) if os.environ.get("RF2_TEST_STEPS") else None      # small tests only
            jobs.save(D/"row.json", solve(a[2], a[3], steps))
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
