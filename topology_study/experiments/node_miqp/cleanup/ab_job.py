"""The probing results that still need the adopted settings (PLAN_AB.md): plan files for remaining/jobqueue.py. Every job is remaining/jobs.py's.

  python ab_job.py plan IN CODE OUTDIR        writes OUTDIR/<group>.json for the six groups
  python ab_job.py final GROUPDIR PLAN.json   jobs.py's final check; for probing days also of_check.py on every day

PSN: PROP at a quarter and four times psi, 96 cases.   LYN: PROP's day on the four other layouts, 48 cases.
TRN: every builder on the data of PROP, RAND-H, RAND-F, EXC (CLN and BMK days), SB on the first repetition.
IN holds starts_new_s81.jsonl, starts_new_s8286.jsonl, starts_new_lay.jsonl, plan_new_s81.jsonl, plan_new_s8286.jsonl (PROP's days) and ref_lay.jsonl."""
import json
import os
import subprocess
import sys
from pathlib import Path

import plan as P

RULES = (("RAND-H", 5), ("RAND-F", 2), ("EXC", 1))
SEEDS = {"81": (81,), "8286": (82, 83, 84, 85, 86)}
PRIORITY = dict(PSN=50, LYN=51, TRN=52)


def psn(part, IN, runs):
    return [P.job(f"{kind}_{P.short(c)}", "day", c, h*P.DAY[x], 6, "--kind", kind, "--start", f"{IN}/starts_new_s{part}.jsonl", "--ref", f"{IN}/plan_new_s{part}.jsonl")
            for s in SEEDS[part] for x in P.MAIN for k in (0, 1) for c in [P.name(x, s, k)] for kind, h in (("psi5000", 1.1), ("psi80000", 1.1))]


def lyn(part, IN, runs):
    return [P.job(f"proposed_{P.short(c)}", "day", c, P.DAY[x], 6, "--kind", "proposed", "--start", f"{IN}/starts_new_lay.jsonl", "--ref", f"{IN}/ref_lay.jsonl")
            for s in SEEDS[part] for x in P.OTHER for k in (0, 1) for c in [P.name(x, s, k)]]


def trn(part, IN, runs):
    J = []
    for s, x, k in ((s, x, k) for s in SEEDS[part] for x in P.MAIN for k in (0, 1)):
        c = P.name(x, s, k)
        data = [("PROP", f"{runs}/PIPE/CLN{part}/jobs/new_{P.short(c)}/day.jsonl", True)]
        data += [(f"{r}{i}", f"{runs}/PIPE/BMK{part}/jobs/{r}{i}_{P.short(c)}/day.jsonl", i == 1) for r, n in RULES for i in range(1, n+1)]
        J += [P.job(f"{tag}_{P.short(c)}", "transfer", c, .01+sb*P.SB[x], 6, "--rows", path, *(["--sb"] if sb else [])) for tag, path, sb in data]
    return J


def groups(IN, code, commit, home):
    py, code, out = f"{home}/miniconda3/envs/Topo311/bin/python", code+"/topology_study", {}
    for kind, make in (("PSN", psn), ("LYN", lyn), ("TRN", trn)):
        for part in SEEDS:
            jobs = make(part, IN, f"{home}/runs")
            for j in jobs:
                j["cmd"][0], j["cmd"][2] = py, f"{IN}/jobs.py"
            env = {"PYTHONPATH": f"{code}:{code}/experiments/node_miqp/diagnostics:{IN}", "PTID_PENALTY": "p2", "PYTHONDONTWRITEBYTECODE": "1", "PIPE_COMMIT": commit}
            if kind == "TRN":
                env["PTID_ETA_HOURS"] = "120"
            g = kind+part
            out[g] = dict(group=g, priority=PRIORITY[kind]+3*(part != "81"), after=[] if part == "81" else [kind+"81"], env=env, jobs=jobs,
                          final=[py, "-B", f"{IN}/ab_job.py", "final", "@GROUP", f"{home}/runs/PIPE/plan/{g}.json"])
    return out


def final(D, path):
    import jobs
    D, n = Path(D), len(json.loads(Path(path).read_text())["jobs"])
    jobs.final(D, path)
    if D.name.startswith("TRN"):
        jobs.need(len(list((D/"jobs").glob("*/row.json"))) == n, "rows missing")
        return
    days = sorted(str(p.resolve()) for p in (D/"jobs").glob("*/day.jsonl"))
    jobs.need(len(days) == n, f"{len(days)} days, not {n}")
    env = dict(os.environ, PTID_ETA_HOURS="120", PTID_P0_STRICT="1")
    subprocess.run([sys.executable, "-B", "experiments/node_miqp/diagnostics/of_check.py", *days, "--expect", str(n), "--json", str((D/"of.json").resolve())],
                   cwd=jobs.tools().parents[2], env=env, check=True)


if __name__ == "__main__":
    if sys.argv[1] == "plan":
        IN, code, out = sys.argv[2:]
        commit = Path(os.environ.get("AB_LOCAL", IN), "commit_new.txt").read_text().strip()
        assert commit.startswith("d10a7409")
        for g, x in groups(IN, code, commit, os.environ.get("AB_HOME", os.environ["HOME"])).items():
            assert len({j["id"] for j in x["jobs"]}) == len(x["jobs"])
            Path(out, g+".json").write_text(json.dumps(x, indent=1))
            print(g, len(x["jobs"]), "jobs", round(sum(j["hours"] for j in x["jobs"]), 1), "job-h, most memory", max(j["gb"] for j in x["jobs"]), "GB")
    else:
        final(*sys.argv[2:])
