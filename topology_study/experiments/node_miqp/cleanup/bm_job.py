"""BMK81 and BMK8286 (PLAN_BMK81.md, PLAN_BMK8286.md): the three spending benchmarks with the adopted probing settings.
BM_PART=81 (the default) or 8286 says which seeds.

  python bm_job.py day DIR CASE RULE REP IN        one benchmark day: jobs.py's steps for a day, with day_replay's --baseline
  python bm_job.py final GROUPDIR PLAN.json IN     jobs.py's final check, of_check.py and baseline_ratio.py on all days
  python bm_job.py plan IN CODE OUT.json           the group's plan file for jobqueue.py

IN holds starts_new_s<part>.jsonl (PROP's starts, new settings) and plan_new_s<part>.jsonl (the PROP days of CLN<part>: the spending
plans, and the reference for the same demand, noise and start)."""
import json
import os
import subprocess
import sys
import time
import traceback
from pathlib import Path

import jobs
import plan as P

KIND = {"RAND-H": "rand-h", "RAND-F": "rand-f", "EXC": "exc"}
REPS = {"RAND-H": 5, "RAND-F": 2, "EXC": 1}                 # day_replay.BASELINES, the registered repetitions
PART = os.environ.get("BM_PART", "81")
SEEDS = {"81": (81,), "8286": (82, 83, 84, 85, 86)}[PART]
HOURS = {'A1': 0.45, 'A2p': 2.28, 'A2s2': 1.29, 'M0': 0.76, 'M1': 0.46, 'M2p': 2.78, 'M2s': 1.39, 'N0': 0.67}      # mean hours of BMK81's days
FIRST = tuple((r, c) for c in (P.name("A1", SEEDS[0], 0), P.name("M1", SEEDS[0], 0)) for r in KIND)  # these six run before all others
GROUP = "BMK"+PART


def job_id(rule, rep, c):
    return f"{rule}{rep}_{P.short(c)}"


def day(D, c, rule, rep, IN):
    """As jobs.day for PROP; only the kind and the spending plan differ."""
    starts, prop = Path(IN, f"starts_new_s{PART}.jsonl"), Path(IN, f"plan_new_s{PART}.jsonl")
    jobs.need(jobs.parts(c)[3] in SEEDS and rule in KIND and 1 <= rep <= REPS[rule], f"refused: {c} {rule} {rep}")
    if not (D/"from.jsonl").exists():
        r, = [x for x in jobs.rows(starts) if jobs.name_of(x) == c]
        jobs.need(r["budget"]["value"] == 20000. and r["budget"]["homes"] is None and r["refit_arm"] == "WGT", "not PROP's start with the new settings")
        jobs.save(D/"from.jsonl", r)
    check = lambda *end: ["preflight.py", "rows", D/"day.jsonl", "--step", "day", "--passive-days", 5, "--expect", 1, "--kind", KIND[rule],
                          "--start-arm", "WGT", "--day-arm", "VAL0", "--commit", jobs.PIN, *end]
    jobs.fresh(D, "day", "day.jsonl")
    jobs.tool(D, "day", ["day_replay.py", D/"from.jsonl", D/"day.jsonl", 1, 1, c, jobs.D3, "--arm", "VAL0", "--baseline", f"{rule}:{prop}:{rep}"],
              "1 days to replay", "not replayed|abandoned|missing data|ordered nothing")
    jobs.tool(D, "day_check", check(), "PREFLIGHT PASSED rows")
    jobs.tool(D, "participants", ["participants_check.py", D/"day.jsonl", "--expect", 1], "PARTICIPANTS CHECK PASSED")
    jobs.tool(D, "world", [jobs.HERE/"same_world.py", D/"day.jsonl", D/"world.json", "--ref", prop], "SAME WORLD")
    jobs.fresh(D, "dual", "end.json")
    jobs.tool(D, "dual", ["leader_fixed.py", D/"end.json", D/"day.jsonl", "--dual", "--arms", "D", "--loop-arm", "WG", "--dual-limits", "WGT",
                          "--certs", "--whole-tree", "--audit", "--workers", 1])
    jobs.tool(D, "dual_check", check("--end", D/"end.json", "--loop-arm", "WG", "--dual-limits", "WGT"), "PREFLIGHT PASSED rows")
    jobs.tool(D, "wrong", ["wrong_cert_check.py", D/"day.jsonl", "--workers", 1], "0 Algorithm 1 rows, 1 probing rows", r"^\s*skipped: ")
    return ["day.jsonl", "end.json", "wrong.log", "world.json"]


def final(D, path, IN):
    jobs.final(D, path)
    prop, n = Path(IN, f"plan_new_s{PART}.jsonl"), len(json.loads(Path(path).read_text())["jobs"])
    days = sorted(str(p.resolve()) for p in (D/"jobs").glob("*/day.jsonl"))
    jobs.need(len(days) == n == 16*len(SEEDS)*sum(REPS.values()), f"{len(days)} days, {n} jobs")
    env = dict(os.environ, PTID_ETA_HOURS="120", PTID_P0_STRICT="1")
    for log, cmd in (("of", ["of_check.py", *days, "--expect", str(n), "--plan", str(prop), "--json", str((D/"of.json").resolve())]),
                     ("ratio", ["baseline_ratio.py", str(prop), *days, "--reps", "registered"])):
        with open(D/f"{log}.log", "w", encoding="utf-8") as fh:
            rc = subprocess.call([sys.executable, "-B", f"experiments/node_miqp/diagnostics/{cmd[0]}", *cmd[1:]], cwd=jobs.tools().parents[2], env=env,
                                 stdout=fh, stderr=subprocess.STDOUT)
        text = (D/f"{log}.log").read_text(encoding="utf-8")
        print(text[-3000:])
        jobs.need(rc == 0 and {"of": "OF CHECK PASSED", "ratio": "BASELINE CHECK PASSED"}[log] in text, f"{log}: exit {rc}")


def plan(IN, code, out, home):
    code, commit = code+"/topology_study", Path(os.environ.get("CL_LOCAL", IN), "commit_new.txt").read_text().strip()
    assert commit.startswith("d10a7409")
    py, first, J = f"{home}/miniconda3/envs/Topo311/bin/python", [job_id(r, 1, c) for r, c in FIRST], []
    for s, x in ((s, x) for s in SEEDS for x in P.MAIN):
        for k in (0, 1):
            c = P.name(x, s, k)
            for rule, n in REPS.items():
                for rep in range(1, n+1):
                    i = job_id(rule, rep, c)
                    J.append(dict(id=i, cmd=[py, "-B", f"{IN}/bm_job.py", "day", "@DIR", c, rule, str(rep), IN], needs=[] if i in first else first,
                                  hours=HOURS[x], gb=P.gb(P.meters(c), 6)))
    env = {"PYTHONPATH": f"{code}:{code}/experiments/node_miqp/diagnostics:{IN}", "PTID_PENALTY": "p2", "PYTHONDONTWRITEBYTECODE": "1",
           "PIPE_COMMIT": commit, "BM_PART": PART}
    g = dict(group=GROUP, priority=90, after=[], env=env, jobs=J,
             final=[py, "-B", f"{IN}/bm_job.py", "final", "@GROUP", f"{home}/runs/PIPE/plan/{GROUP}.json", IN])
    Path(out).write_text(json.dumps(g, indent=1))
    print(GROUP, len(J), "jobs,", round(sum(j["hours"] for j in J), 1), "job-h, most memory", max(j["gb"] for j in J), "GB")


def main(what, *a):
    if what == "plan":
        return plan(*a, os.environ["HOME"])
    D = Path(a[0])
    try:
        if what == "final":
            return final(D, a[1], a[2])
        t = time.time()
        D.mkdir(parents=True, exist_ok=True)
        out = day(D, a[1], a[2], int(a[3]), a[4])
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
