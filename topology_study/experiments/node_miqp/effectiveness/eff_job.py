"""The jobs of P1 to P3 of the study of probing effectiveness (EXPERIMENTS.md, "Probing effectiveness and spending"): plan files for remaining/jobqueue.py, one job, one group's final check.

  python eff_job.py plan IN CODE OUTDIR                          writes OUTDIR/<group>.json for the fourteen groups
  python eff_job.py start DIR CASE X IN                          PROP's start on X ordinary days (X = 4: P3)
  python eff_job.py day DIR CASE ARM X VALUE START IN [PLAN] [--ref DAY]      one probing day: PROP, NOORD, RAND-H1..5 or EXC1
  python eff_job.py final GROUPDIR PLAN.json X VALUE IN          the group's check

The steps of a day, their tools, settings and checks are jobs.py's (PROP, NOORD) and bm_job.py's (the benchmarks), on the same pinned code; what is new is the value V = psi m (written into the start
row's budget, as for the stored psi/4 and 4 psi days) and X = 4. expect.py tells the two checking tools that know only the earlier values which one to expect, exactly.

  EFV   P1  PROP at V = 312.5, 625, 1250, 2500, 5 + 1                              192 days
  EFVb  P1  PROP at V = 19.53125 and 78.125, 5 + 1 (added after P1 was read)        96 days
  EFM   P2  RAND-H (5 repetitions) and EXC at PROP's spending for V = 5000 (stored PSN days) and 1250 (EFV's days), 5 + 1      2 x 288
  EFMc  P2  the same at PROP's spending for V = 312.5 (EFV's days), 5 + 1 (added 2027-01-02)     288 days
  EFD   P3  4 + 1: the 4 + 0 start, NOORD, PROP, RAND-H, EXC at V = 20000, then PROP, RAND-H, EXC at V = 5000                  48 starts, 720 days
Seed 81 first in each; seeds 82-86 wait for that group's PASSED, which looks at correctness only."""
import json
import os
import re
import subprocess
import sys
import time
import traceback
from pathlib import Path

HERE = Path(__file__).resolve().parent
LAYOUTS = ("M2p", "M2s", "M0", "M1")
SEEDS = {"81": (81,), "8286": (82, 83, 84, 85, 86)}
REPS = {"RAND-H": 5, "EXC": 1}
TAG = {19.53125: "psi19", 78.125: "psi78", 312.5: "psi312", 625.: "psi625", 1250.: "psi1250", 2500.: "psi2500", 5000.: "psi5000", 20000.: "psi20000"}
HOURS = {"PROP": dict(M0=.84, M1=.60, M2s=1.39, M2p=2.5), "NOORD": dict(M0=.75, M1=.5, M2s=1.2, M2p=2.2), "RAND-H": dict(M0=.88, M1=.52, M2s=1.33, M2p=2.74),     # means of the stored days
         "EXC": dict(M0=.85, M1=.50, M2s=1.33, M2p=2.95), "start": dict(M0=.5, M1=.4, M2s=.9, M2p=2.)}                                                             # starts: PROP at 5 days, rounded up


def job_id(arm, V, c):
    import plan as P
    return f"{arm}_{P.short(c)}" if arm in ("start", "NOORD") else f"{arm}_{TAG[V]}_{P.short(c)}"


# ------------------------------------------------------------------ one job
def begin(X, V):
    """jobs.py with this job's ordinary days and value, for its tools and its checks."""
    os.environ.update(PIPE_ETA=str(24*X), EFF_X=str(X), EFF_VALUE=repr(float(V)))
    import jobs
    jobs.WRAPPER = str(HERE/"expect.py")
    return jobs


def start(D, c, X):
    J = begin(X, 20000.)
    pool, layout, draw, seed = J.parts(c)
    J.need(seed in J.SEEDS and layout in LAYOUTS and X == 4, f"refused: {c} {X}")
    J.tool(D, "nofuture", [HERE/"no_future.py", D/"nofuture.json", X, c], "NO FUTURE")
    J.fresh(D, "start", "start.jsonl")
    J.tool(D, "start", ["day_replay.py", "starts", f"cases:dev:{layout}:{seed}:{draw+1 if draw else 2}:WGT", D/"start.jsonl", 1, 1, c, "--days", X+1], "1 starts to rebuild")
    r, = J.rows(D/"start.jsonl")
    J.need(J.name_of(r) == c and r["splits"]["1"]["start"]["hours"] == 24*X, "another case's start, or not on X days")
    J.tool(D, "start_check", ["preflight.py", "rows", D/"start.jsonl", "--step", "start", "--passive-days", X, "--expect", 1, "--start-arm", "WGT", "--commit", J.PIN], "PREFLIGHT PASSED rows")
    return ["start.jsonl", "nofuture.json"]


def day(D, c, arm, X, V, src, IN, plan=None, ref=None):
    J = begin(X, V)
    m = re.fullmatch(r"(PROP|NOORD|RAND-H|EXC)(\d?)", arm)
    J.need(m and J.parts(c)[3] in J.SEEDS and J.parts(c)[1] in LAYOUTS and X in (4, 5) and V in TAG, f"refused: {c} {arm} {X} {V}")
    rule, rep = m[1], int(m[2] or 0)
    J.need((rule in REPS) == (plan is not None) and (rule not in REPS or 1 <= rep <= REPS[rule]), f"refused: {arm} with plan {plan}")
    kind = {"PROP": "proposed" if V == 20000. else "psi", "NOORD": "noord", "RAND-H": "rand-h", "EXC": "exc"}[rule]
    if not (D/"from.jsonl").exists():
        r, = [x for x in J.rows(src) if J.name_of(x) == c]
        b = r["budget"]
        J.need((b["homes"], b["cap_hour"], b["cap_day"], b["value"]) == (None, None, None, 20000.) and r["refit_arm"] == "WGT" and not r["splits"]["1"]["days"]
               and r["splits"]["1"]["start"]["hours"] == 24*X and r["splits"]["1"]["hours"] == 24*(X+1), "not PROP's start with the adopted settings on these days")
        J.save(D/"from.jsonl", dict(r, budget=dict(b, value=V)))
    src = D/"from.jsonl"
    if rule == "NOORD":
        J.fresh(D, "noord", "from_noord.jsonl")
        J.tool(D, "noord", ["noord_starts.py", src, D/"from_noord.jsonl"], "1 NOORD starts")
        src = D/"from_noord.jsonl"
    check = lambda *end: ["preflight.py", "rows", D/"day.jsonl", "--step", "day", "--passive-days", X, "--expect", 1, "--kind", kind, "--start-arm", "WGT", "--day-arm", "VAL0", "--commit", J.PIN, *end]
    J.fresh(D, "day", "day.jsonl")
    J.tool(D, "day", ["day_replay.py", src, D/"day.jsonl", 1, 1, c, J.D3, "--arm", "VAL0", *(["--baseline", f"{rule}:{plan}:{rep}"] if plan else [])], "1 days to replay",
           "not replayed|abandoned|missing data")
    J.tool(D, "day_check", check(), "PREFLIGHT PASSED rows", span16=True)                   # span16: through PIPE_WRAPPER, here expect.py
    if rule == "NOORD":
        J.tool(D, "noord_check", ["noord_check.py", D/"day.jsonl", "--live", "--expect", 1])
    r, = J.rows(D/"day.jsonl")                                                              # a small value may order nothing although questions are open, and a benchmark of such a day too: allowed, and counted
    H = r["splits"]["1"]["days"][0]["hourly"]
    empty = not any(h["order"] for h in H)
    J.need(len(H) == 24 and (rule != "NOORD" or empty), "hours missing, or NOORD ordered")
    J.tool(D, "participants", ["participants_check.py", D/"day.jsonl", "--expect", 1, *(["--no-orders"] if empty else [])], "PARTICIPANTS CHECK PASSED")
    J.tool(D, "world", [J.HERE/"same_world.py", D/"day.jsonl", D/"world.json", *(["--ref", ref] if ref else [])], "SAME WORLD", span16=True)
    J.fresh(D, "dual", "end.json")
    J.tool(D, "dual", ["leader_fixed.py", D/"end.json", D/"day.jsonl", "--dual", "--arms", "D", "--loop-arm", "WG", "--dual-limits", "WGT", "--certs", "--whole-tree", "--audit", "--workers", 1])
    J.tool(D, "dual_check", check("--end", D/"end.json", "--loop-arm", "WG", "--dual-limits", "WGT"), "PREFLIGHT PASSED rows", span16=True)
    J.tool(D, "wrong", ["wrong_cert_check.py", D/"day.jsonl", "--workers", 1], "0 Algorithm 1 rows, 1 probing rows", r"^\s*skipped: ")
    return ["day.jsonl", "end.json", "wrong.log", "world.json"]


# ------------------------------------------------------------------ the finished group
def final(D, path, X, V, IN):
    """jobs.py's check of digests and worlds; of_check.py on every day; baseline_ratio.py on the benchmarks against the PROP days they were planned from."""
    J = begin(X, V)
    J.final(D, path)
    jobs_ = json.loads(Path(path).read_text())["jobs"]
    days = {j["id"]: D/"jobs"/j["id"]/"day.jsonl" for j in jobs_ if not j["id"].startswith("start")}
    plans, tests = {}, []
    for j in jobs_:
        if j["id"] in days:
            r, = J.rows(days[j["id"]])
            J.need(float(r["budget"]["value"]) == j["value"] and r["splits"]["1"]["hours"] == 24*(X+1), f"{j['id']}: value {r['budget']['value']} or days")
        if j.get("plan"):
            plans[j["case"]] = j["plan"].replace("@GROUP", str(D))
    own = [p for i, p in days.items() if not i.startswith(tuple(REPS))]
    base = [p for i, p in days.items() if i.startswith(tuple(REPS))]
    if own:
        tests.append(("of", ["of_check.py", *own, "--expect", len(own), "--json", D/"of.json"], "OF CHECK PASSED"))
    if base:
        with open(D/"plans.jsonl", "w", encoding="utf-8", newline="\n") as g:
            g.writelines(Path(p).read_text(encoding="utf-8").strip()+"\n" for _, p in sorted(plans.items()))
        tests += [("of_base", ["of_check.py", *base, "--expect", len(base), "--plan", D/"plans.jsonl", "--json", D/"of_base.json"], "OF CHECK PASSED"),
                  ("ratio", ["baseline_ratio.py", D/"plans.jsonl", *base, "--reps", "registered"], "BASELINE CHECK PASSED")]
    env = dict(os.environ, PTID_ETA_HOURS=str(24*X), PTID_P0_STRICT="1")
    for log, cmd, word in tests:
        with open(D/f"{log}.log", "w", encoding="utf-8") as fh:
            rc = subprocess.call([sys.executable, "-B", str(J.tools()/cmd[0]), *(str(Path(x).resolve()) if isinstance(x, Path) else str(x) for x in cmd[1:])], cwd=J.tools().parents[2], env=env,
                                 stdout=fh, stderr=subprocess.STDOUT)
        text = (D/f"{log}.log").read_text(encoding="utf-8")
        print(text[-1500:])
        J.need(rc == 0 and word in text, f"{log}: exit {rc}")


# ------------------------------------------------------------------ the groups
def groups(IN, code, commit, home):
    import plan as P
    py, top, run = f"{home}/miniconda3/envs/Topo311/bin/python", code+"/topology_study", f"{home}/runs/PIPE"
    env = {"PYTHONPATH": f"{top}:{top}/experiments/node_miqp/diagnostics:{IN}", "PTID_PENALTY": "p2", "PYTHONDONTWRITEBYTECODE": "1", "PIPE_COMMIT": commit}
    out = {}

    def job(c, arm, X, V, src, plan=None, ref=None, needs=()):
        return dict(id=job_id(arm, V, c), case=c, value=V, plan=plan, hours=HOURS[arm.rstrip("12345")][c.split("_")[3]], gb=P.gb(P.meters(c), X+1), needs=list(needs),
                    cmd=[py, "-B", f"{IN}/eff_job.py", "day", "@DIR", c, arm, str(X), str(V), src, IN, *([plan] if plan else []), *(["--ref", ref] if ref else [])])

    def group(name, priority, X, V, jobs, after):
        assert len({j["id"] for j in jobs}) == len(jobs)
        out[name] = dict(group=name, priority=priority, after=after, env=env, jobs=jobs, final=[py, "-B", f"{IN}/eff_job.py", "final", "@GROUP", f"{run}/plan/{name}.json", str(X), str(V), IN])

    def bench(c, X, V, src, plan, needs=()):
        return [job(c, f"{rule}{i}", X, V, src, plan, plan, needs) for rule, n in REPS.items() for i in range(1, n+1)]

    for part, seeds in SEEDS.items():
        C = [P.name(x, s, k) for s in seeds for x in LAYOUTS for k in (0, 1)]
        starts, prop, late = f"{IN}/starts_new_s{part}.jsonl", f"{IN}/plan_new_s{part}.jsonl", 20*(part != "81")
        wait = lambda g: [] if part == "81" else [g+"81"]
        group("EFV"+part, 10+late//20, 5, 20000., [job(c, "PROP", 5, V, starts, None, prop) for c in C for V in (312.5, 625., 1250., 2500.)], wait("EFV"))
        group("EFVb"+part, 12+late//20, 5, 20000., [job(c, "PROP", 5, V, starts, None, prop) for c in C for V in (19.53125, 78.125)], wait("EFVb"))
        group("EFMa"+part, 20+late, 5, 5000., [j for c in C for j in bench(c, 5, 5000., starts, f"{run}/PSN{part}/jobs/psi5000_{P.short(c)}/day.jsonl")], wait("EFMa"))
        group("EFMb"+part, 21+late, 5, 1250., [j for c in C for j in bench(c, 5, 1250., starts, f"{run}/EFV{part}/jobs/{job_id('PROP', 1250., c)}/day.jsonl")], ["EFV"+part, *wait("EFMb")])
        group("EFMc"+part, 32+late, 5, 312.5, [j for c in C for j in bench(c, 5, 312.5, starts, f"{run}/EFV{part}/jobs/{job_id('PROP', 312.5, c)}/day.jsonl")], ["EFV"+part, *wait("EFMc")])      # after P3 in the queue
        J = []
        for c in C:
            at, own = f"@GROUP/jobs/{job_id('start', 0, c)}/start.jsonl", job_id("PROP", 20000., c)
            J.append(dict(id=job_id("start", 0, c), case=c, hours=HOURS["start"][c.split("_")[3]], gb=P.gb(P.meters(c), 5), needs=[], cmd=[py, "-B", f"{IN}/eff_job.py", "start", "@DIR", c, "4", IN]))
            J += [job(c, a, 4, 20000., at, needs=[job_id("start", 0, c)]) for a in ("PROP", "NOORD")]
            J += bench(c, 4, 20000., at, f"@GROUP/jobs/{own}/day.jsonl", [own])
        group("EFDa"+part, 30+late, 4, 20000., J, wait("EFDa"))
        J = []
        for c in C:
            first, own = f"{run}/EFDa{part}/jobs", job_id("PROP", 5000., c)
            at, ref = f"{first}/{job_id('start', 0, c)}/start.jsonl", f"{first}/{job_id('PROP', 20000., c)}/day.jsonl"
            J.append(job(c, "PROP", 4, 5000., at, None, ref))
            J += bench(c, 4, 5000., at, f"@GROUP/jobs/{own}/day.jsonl", [own])
        group("EFDb"+part, 31+late, 4, 5000., J, ["EFDa"+part, *wait("EFDb")])
    return out


def main(what, *a):
    if what == "plan":
        IN, code, out = a
        commit = Path(os.environ.get("EFF_LOCAL", IN), "commit_new.txt").read_text().strip()
        assert commit.startswith("d10a7409")
        for g, x in groups(IN, code, commit, os.environ.get("EFF_HOME", os.environ.get("HOME"))).items():
            Path(out, g+".json").write_text(json.dumps(x, indent=1))
            print(g, len(x["jobs"]), "jobs", round(sum(j["hours"] for j in x["jobs"]), 1), "job-h, longest", max(j["hours"] for j in x["jobs"]), "most memory", max(j["gb"] for j in x["jobs"]), "GB")
        return 0
    D = Path(a[0])
    import jobs
    try:
        if what == "final":
            return final(D, a[1], int(a[2]), float(a[3]), a[4])
        t = time.time()
        D.mkdir(parents=True, exist_ok=True)
        if what == "start":
            out = start(D, a[1], int(a[2]))
        else:
            a, ref = (a[:a.index("--ref")], a[a.index("--ref")+1]) if "--ref" in a else (a, None)
            out = day(D, a[1], a[2], int(a[3]), float(a[4]), a[5], a[6], *a[7:8], ref=ref)
        jobs.save(D/"done.json", dict(job=D.name, commit=jobs.PIN, outputs={x: jobs.sha(D/x) for x in out}, seconds=time.time()-t))
    except jobs.Wrong as e:
        print(f"WRONG: {e}", flush=True)
        return 3
    except AssertionError:
        traceback.print_exc()
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
