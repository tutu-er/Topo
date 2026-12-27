"""The probing tests of screened real feeders at a scaled load, for remaining/jobqueue.py: every case is a start and two days. PROP is unchanged.
SF_KIND names the study: S3M (the default) load x 3, 12 cases on three feeders (PLAN_X3M.md); S2M load x 2, 8 cases on F101 and F34 (PLAN_X2M.md).

  base OUT.jsonl                every case's data fingerprint, truth, microgrids, sizes and cap (made on the PC)
  check BASE.jsonl WORKERS      every case built again on this machine and compared (no solver)
  start DIR CASE                PROP's 5 + 0 start
  day DIR CASE --kind noord|proposed --start ROWS      the day and its DUAL end with every check of remaining/jobs.py
  final GROUPDIR PLAN.json      the finished group: digests, settings, one world and one start tree a case, complete DUAL ends; writes SHA256SUMS
  plan FOLDER CODE OUTDIR       the study's groups (X3MA: the three priority cases, X3MB: the other nine; X2M: all eight)

The days are screened_feeders/sf_job.py's, on layouts F101S3M, F101S2M, ... (ptid/runs/screened_case.py)."""

import json
import os
import sys
from dataclasses import replace
from pathlib import Path

FIRST = (("F101", 2), ("F34", 2), ("F95", 1))
REST = tuple((x, k) for k in range(4) for x in ("F101", "F34", "F95") if (x, k) not in FIRST)
KIND = os.environ.get("SF_KIND", "S3M")
GROUPS = dict(S3M=dict(X3MA=FIRST, X3MB=REST), S2M=dict(X2M=tuple((x, k) for k in range(4) for x in ("F101", "F34"))))[KIND]
CASES = sum(GROUPS.values(), ())
METERS = dict(F101=39, F34=61, F95=61)
START, DAY = dict(F101=2.4, F34=3.2, F95=3.2), dict(F101=3.7, F34=5.0, F95=5.3)        # hours, measured at x 1 (SFM1, SFM2)
name = lambda x, k: f"main_edp_feeder_{x}{KIND}_{k}_n{METERS[x]}_s81"


def case(x, k, hours=144):
    import sf_tool
    sf_tool.install()
    from ptid.runs import screened_case as SC
    return replace(SC.make(x+KIND, 81, k), hours=hours)


def facts(x, k):
    """What must be equal on every machine."""
    import numpy as np
    import real_feeders as RF
    from ptid.runs import probe_cert as P
    from ptid.runs.node_study import BASE_KW, Simulator
    f = case(x, k)
    sim = Simulator(f)
    g = f.mg()
    return dict(case=f"{x}|{k}", name=f.name, n=f.n, der=f.der, twin=f.twin, scale=f.scale, truth=[list(c) for c in f.truth()[0]], fingerprint=RF.fingerprint(sim.history()),
                mg=[int(i) for i in np.flatnonzero(g[0])], kwp=[round(float(v), 9) for v in g[1]], kw=[round(float(v), 9) for v in g[3]], kwh=[round(float(v), 9) for v in g[4]],
                cap=round(float(P.order_cap(sim.hours(0, 120), replace(f, hours=120))*BASE_KW), 6))


def base(out):
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        for x, k in CASES:
            r = facts(x, k)
            assert r["name"] == name(x, k), r["name"]
            fh.write(json.dumps(r)+"\n")
    print(len(CASES), "cases")


def same(want):
    import real_feeders as RF
    x, k = want["case"].split("|")
    got = facts(x, int(k))
    near = all(len(got[q]) == len(want[q]) and all(abs(a-b) < 1e-8 for a, b in zip(got[q], want[q])) for q in ("kwp", "kw", "kwh")) and abs(got["cap"]-want["cap"]) < 1e-5
    return near and all(got[q] == want[q] for q in ("name", "n", "der", "twin", "scale", "truth", "mg")) and RF.same_data(got["fingerprint"], want["fingerprint"])


def check(basefile, workers):
    from concurrent.futures import ProcessPoolExecutor
    W = [json.loads(z) for z in open(basefile, encoding="utf-8")]
    with ProcessPoolExecutor(min(int(workers), len(W))) as pool:
        ok = list(pool.map(same, W))
    print(len(ok), "cases built,", ok.count(False), "differ", [w["case"] for w, o in zip(W, ok) if not o])
    return 0 if len(W) == len(CASES) and [w["name"] for w in W] == [name(x, k) for x, k in CASES] and all(ok) else 3


def final(D, path):
    import jobs
    jobs.final(D, path)                                     # digests, commit, and one world for a case's two days
    tree = lambda p: sorted(tuple(sorted(C)) for C in jobs.rows(p)[0]["splits"]["1"]["start"]["tree"])
    J = json.loads(Path(path).read_text())["jobs"]
    cases = [tuple(j["cmd"][5].split("_")[3:5]) for j in J if j["cmd"][3] == "start"]
    for layout, k in cases:
        i = f"{layout}_{k}"
        T = [tree(D/"jobs"/f"start_{i}/start.jsonl"), tree(D/"jobs"/f"noord_{i}/day.jsonl"), tree(D/"jobs"/f"proposed_{i}/day.jsonl")]
        jobs.need(T[0] == T[1] == T[2], f"{i}: the days do not share the start tree")
        w = [json.loads((D/"jobs"/f"{q}_{i}/world.json").read_text())["sha256"] for q in ("noord", "proposed")]
        jobs.need(w[0] == w[1], f"{i}: two worlds")
        for q in ("noord", "proposed"):
            F = D/"jobs"/f"{q}_{i}"
            r, = jobs.rows(F/"day.jsonl")
            e = json.loads((F/"end.json").read_text())
            jobs.need(list(e) == [r["feeder"]] and jobs.name_of(r) == f"main_edp_feeder_{i}_n{METERS[layout[:-3]]}_s81", f"{q}_{i}: another case")
            e, H = e[r["feeder"]], r["splits"]["1"]["days"][0]["hourly"]
            jobs.need(all(e["trees"].get(t) is not None for t in ("D", "N:every", "L:every")) and e["why"]["D"]["path"] and e["cert_source"]["D"] is not None, f"{q}_{i}: an incomplete DUAL end")
            jobs.need(len(H) == 24 and (q == "proposed" or not any(h["order"] for h in H)), f"{q}_{i}: hours or orders")
            jobs.need("RUN BUDGET: node MIQPs have" not in (F/"day.log").read_text(encoding="utf-8", errors="replace"), f"{q}_{i}: a shortened day")
    print(f"{KIND} CHECK PASSED: {len(cases)} pairs, each with one start tree, one world and two complete DUAL ends")


def plan(folder, code, outdir):
    import plan as P
    env = {"PYTHONPATH": f"{code}/topology_study:{code}/topology_study/experiments/node_miqp/diagnostics:{folder}", "PTID_PENALTY": "p2", "PYTHONDONTWRITEBYTECODE": "1",
           "SF_KIND": KIND, "PIPE_REPAIR": "1", "PIPE_WRAPPER": f"{folder}/sf_tool.py", "PIPE_COMMIT": os.environ["PIPE_COMMIT"]}
    me = [P.PY, "-B", f"{folder}/x3m_job.py"]
    for g, priority in zip(GROUPS, (10, 20)):
        J = []
        for x, k in GROUPS[g]:
            i = f"{x}{KIND}_{k}"
            J.append(dict(id=f"start_{i}", cmd=[*me, "start", "@DIR", name(x, k)], needs=[], hours=START[x], gb=P.gb(METERS[x], 5)))
            J += [dict(id=f"{q}_{i}", cmd=[*me, "day", "@DIR", name(x, k), "--kind", q, "--start", f"@GROUP/jobs/start_{i}/start.jsonl"], needs=[f"start_{i}"], hours=DAY[x], gb=P.gb(METERS[x], 6))
                  for q in ("proposed", "noord")]
        (Path(outdir)/f"{g}.json").write_text(json.dumps(dict(group=g, priority=priority, after=[], env=env, jobs=J, final=[*me, "final", "@GROUP", f"{P.RUNS}/PIPE/plan/{g}.json"]), indent=1), encoding="utf-8")
        print(f"{g} {len(J)} jobs {sum(j['hours'] for j in J):.1f} job-h, longest {max(j['hours'] for j in J):.1f} h, largest {max(j['gb'] for j in J):.1f} GB")


def main(a):
    if a[0] in ("base", "check", "plan"):
        return dict(base=base, check=check, plan=plan)[a[0]](*a[1:])
    os.environ.setdefault("PIPE_WRAPPER", str(Path(__file__).resolve().parent/"sf_tool.py"))
    import jobs
    if a[0] == "final":
        try:
            return final(Path(a[1]), a[2])
        except jobs.Wrong as e:
            print("WRONG:", e, flush=True)
            return 3
    if a[0] not in ("start", "day") or a[2] not in {name(x, k) for x, k in CASES}:
        print("WRONG: not a job of this plan", a)
        return 3
    import sf_tool
    sf_tool.install()
    return jobs.main([*a, "--span16"])


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
