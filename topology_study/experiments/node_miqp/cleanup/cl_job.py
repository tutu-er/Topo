"""CL81 and CL8286 (PLAN_CL81.md, PLAN_CL8286.md): the plan files of their groups for remaining/jobqueue.py; every job is remaining/jobs.py's "day".

  python cl_job.py plan IN CODE_NEW CODE_OLD OUTDIR     writes OUTDIR/GROUP.json for the groups whose starts are in IN
  python cl_job.py final GROUPDIR PLAN.json             jobs.py's final check, then of_check.py on every day (offers, limits, payments)"""
import json
import os
import subprocess
import sys
from pathlib import Path

import plan as P

GROUPS = dict(CLN81=("new", "s81", "d10a7409", (81,)), CLO81=("old", "s81", "eb22a6ac", (81,)), CLN8286=("new", "s8286", "d10a7409", range(82, 87)))


def groups(IN, new, old, commits, home):
    out = {}
    for g, (tag, part, _, seeds) in GROUPS.items():
        starts = f"starts_{tag}_{part}.jsonl"
        if not Path(os.environ.get("CL_LOCAL", IN), starts).exists():
            continue
        code = dict(new=new, old=old)[tag]+"/topology_study"
        jobs = []
        for s, x in ((s, x) for s in seeds for x in P.MAIN):
            for k in (0, 1):
                c = P.name(x, s, k)
                ref = f"{IN}/{'x5_WGT_M' if x[0] == 'M' else 'x5_WGT_A'}_{part}.jsonl"
                j = P.job(f"{tag}_{P.short(c)}", "day", c, P.DAY[x], 6, "--kind", "proposed", "--start", f"{IN}/{starts}", "--ref", ref)
                j["cmd"][0], j["cmd"][2] = f"{home}/miniconda3/envs/Topo311/bin/python", f"{IN}/jobs.py"
                jobs.append(j)
        env = {"PYTHONPATH": f"{code}:{code}/experiments/node_miqp/diagnostics:{IN}", "PTID_PENALTY": "p2",
               "PYTHONDONTWRITEBYTECODE": "1", "PIPE_COMMIT": commits[tag]}
        out[g] = dict(group=g, priority=40, after=[], env=env, jobs=jobs,
                      final=[f"{home}/miniconda3/envs/Topo311/bin/python", "-B", f"{IN}/cl_job.py", "final", "@GROUP", f"{home}/runs/PIPE/plan/{g}.json"])
    return out


def final(D, path):
    import jobs
    jobs.final(Path(D), path)
    days = sorted(str(p.resolve()) for p in (Path(D)/"jobs").glob("*/day.jsonl"))
    n = len(json.loads(Path(path).read_text())["jobs"])
    jobs.need(len(days) == n, f"{len(days)} days, not {n}")
    env = dict(os.environ, PTID_ETA_HOURS="120", PTID_P0_STRICT="1")
    subprocess.run([sys.executable, "-B", "experiments/node_miqp/diagnostics/of_check.py", *days, "--expect", str(n), "--json", str((Path(D)/"of.json").resolve())],
                   cwd=jobs.tools().parents[2], env=env, check=True)


if __name__ == "__main__":
    if sys.argv[1] == "plan":
        IN, new, old, out = sys.argv[2:]
        commits = {t: Path(IN, f"commit_{t}.txt").read_text().strip() for t in ("new", "old") if Path(IN, f"commit_{t}.txt").exists()}
        for g, x in groups(IN, new, old, commits, os.environ["HOME"]).items():
            assert commits[GROUPS[g][0]].startswith(GROUPS[g][2])
            Path(out, g+".json").write_text(json.dumps(x, indent=1))
            print(g, len(x["jobs"]), "jobs", round(sum(j["hours"] for j in x["jobs"]), 1), "job-h, most memory", max(j["gb"] for j in x["jobs"]), "GB")
    else:
        final(*sys.argv[2:])
