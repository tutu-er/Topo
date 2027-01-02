"""The gates of the study in the job queue (EXPERIMENTS.md, "Gates in the queue", 2027-01-02): seeds 82 to 86 of a comparison start only after seed 81 has passed every check, and the queue sees to it, not a person. Plain Python.

  python gate.py plan IN CODE OUTDIR HOME            writes OUTDIR/<gate>.json for the six gate groups
  python gate.py release PLAN.json                   prints this plan file with its gate added to "after" (eff_gate.sh puts it in the place of the old one, before anything of the group has started)
  python gate.py records DIR GROUP RUNS              one job: is the group complete, and do all its records hold?
  python gate.py window DIR GROUPS SHORT RUNS        one job: the full 4 + 1 check of one case (window.py)
  python gate.py verdict DIR GATE RUNS               the gate group's final command: passes only if every registered check has run on the data that are there now, and held

A gate is a group of its own behind the group that it checks. The queue writes its PASSED only after `verdict`; EFDa8286, EFDb8286 and EFMc8286 have the gate of their seed 81 in "after" and cannot start without it. A check that refuses ends with exit 3:
the gate is held, nothing behind it starts, nothing is repeated. A check that breaks down (memory, disk) is repeated by the queue and cannot pass by itself either.

What must be there is taken from the protocol alone (validation/settings.py, `registered`: cases, methods, repetitions, starts), never from the plan file or from the folder. `records`:
  complete    the plan file, the job folders and the register name the same jobs; each has done.json of the pinned code, with every output, and each output still has its digest; the group has PASSED
  validation  python -m validation (settings, day ends, money, energy and cap, certificates) on the group: as many records as registered
  matched     matched.py on every rule day of the group, for 4 + 1 with the other value's group: as many days as registered
  logs        4 + 1: window.py --logs on every registered case
`window`: start, history, eta, charge, forecasts and the changed future, for the PROP day of every value."""
import hashlib
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from validation import settings  # noqa: E402

GATES = {"EFGa81": (("EFDa81",), True), "EFGb81": (("EFDa81", "EFDb81"), True), "EFGc81": (("EFMc81",), False),                 # gate: (the groups it reads, the last one is the one it checks; the full 4 + 1 check of every case)
         "EFGa8286": (("EFDa8286",), False), "EFGb8286": (("EFDa8286", "EFDb8286"), True), "EFGc8286": (("EFMc8286",), False)}
RELEASES = {"EFDa8286": "EFGa81", "EFDb8286": "EFGb81", "EFMc8286": "EFGc81"}
PIN = settings.D1
OUTPUTS = {"start": {"start.jsonl", "nofuture.json"}, "day": {"day.jsonl", "end.json", "wrong.log", "world.json"}}
RULES = ("RAND-H", "EXC")


class Refused(Exception):
    """A check that did not hold, or something that is missing."""


def need(ok, say):
    if not ok:
        raise Refused(say)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def cases(group):
    return sorted({"_".join(j.split("_")[-3:]) for j in settings.registered(group)})


def few(x):
    x = sorted(x)
    return f"{len(x)}: {', '.join(x[:4])}{' ...' if len(x) > 4 else ''}"


def complete(runs, group):
    """{job: digest of its done.json}, or Refused: nothing missing, nothing more, nothing changed since the job ended."""
    R, want = Path(runs)/"PIPE", set(settings.registered(group))
    need((R/group/"PASSED").exists() and not (R/group/"FAILED").exists(), f"{group} has not passed")
    plan = [j["id"] for j in json.loads((R/f"plan/{group}.json").read_text(encoding="utf-8"))["jobs"]]
    there = {p.name for p in (R/group/"jobs").iterdir()}
    for who, x in (("the plan file", set(plan)), ("the job folder", there)):
        need(x == want, f"{group}: {who} lacks {few(want-x)}; has beyond the register {few(x-want)}")
    need(len(plan) == len(want), f"{group}: a job twice in the plan file")
    out = {}
    for j in sorted(want):
        D = R/group/"jobs"/j
        need((D/"done.json").exists(), f"{group}/{j}: no done.json")
        d = json.loads((D/"done.json").read_text(encoding="utf-8"))
        need(d["job"] == j and d["commit"] == PIN, f"{group}/{j}: done.json is of {d['job']}, code {d['commit'][:8]}")
        need(set(d["outputs"]) == OUTPUTS["start" if j.startswith("start") else "day"], f"{group}/{j}: outputs {sorted(d['outputs'])}")
        for name, h in d["outputs"].items():
            need((D/name).exists() and sha(D/name) == h, f"{group}/{j}: {name} is missing or not the file that the job wrote")
        out[j] = sha(D/"done.json")
    return out


def tool(D, name, cmd, env=None):
    """One of the checks as its own process; its output is kept beside the verdict. Returns (exit, text)."""
    with open(D/f"{name}.txt", "w", encoding="utf-8") as f:
        rc = subprocess.call([sys.executable, "-B", *map(str, cmd)], stdout=f, stderr=subprocess.STDOUT, cwd=HERE.parent, env=dict(os.environ, PYTHONIOENCODING="utf-8", **(env or {})))
    return rc, (D/f"{name}.txt").read_text(encoding="utf-8")


def records(D, group, runs):
    digests = complete(runs, group)
    jobs = [j for j in digests if not j.startswith("start")]
    rc, t = tool(D, "validation", ["-m", "validation", runs, group])
    n = re.search(r"SETTINGS PASSED (\d+) records", t)
    need(rc == 0 and t.rstrip().endswith("VALIDATION PASSED") and n and int(n[1]) == len(jobs), f"{group}: the validation package refuses it, or read {n and n[1]} of {len(jobs)} days (exit {rc}); see validation.txt")
    out = dict(check="records", group=group, done=digests, days=len(jobs))
    both = next((g for g, _ in GATES.values() if g[-1] == group), (group,))
    rules = sum(j.startswith(RULES) for g in both for j in settings.registered(g))
    if rules:
        for g in both[:-1]:
            complete(runs, g)
        rc, t = tool(D, "matched", [HERE/"matched.py", runs, D/"matched", *both])
        n = re.search(r"^MATCHED (\d+) days of (.*?);", t, re.M)
        need(rc == 0 and n and int(n[1]) == rules and n[2] == ", ".join(both), f"{group}: matched.py refuses it, or read {n and n[1]} of {rules} rule days (exit {rc}): {t.strip()[-300:]}")
        out["rule_days"] = rules
    if settings.EFFECT[group]["eta"] == 96:
        rc, t = tool(D, "logs", [HERE/"window.py", D/"logs.json", ",".join(str(Path(runs)/f"PIPE/{g}/jobs") for g in both), 4, "all", "--logs"])
        R = json.loads((D/"logs.json").read_text(encoding="utf-8")) if (D/"logs.json").exists() else []
        per = sum(not j.startswith("start") for g in both for j in settings.registered(g))//len(cases(group))
        need(rc == 0 and sorted(r["case"] for r in R) == cases(group) and all(r["days"] == per and not r["problems"] for r in R), f"{group}: window.py --logs refuses it (exit {rc}): {t.strip()[-300:]}")
        out["logs"] = len(R)
    return out


def window(D, groups, short, runs):
    groups = groups.split(",")
    rc, t = tool(D, "window", [HERE/"window.py", D/"window.json", ",".join(str(Path(runs)/f"PIPE/{g}/jobs") for g in groups), 4, short], dict(PTID_ETA_HOURS="96"))
    if not (D/"window.json").exists():
        need("Traceback" not in t or "ValueError" in t or "AssertionError" in t, f"{short}: {t.strip()[-300:]}")
        raise RuntimeError(t[-600:])                                                                # it broke down: the queue repeats it
    r, = json.loads((D/"window.json").read_text(encoding="utf-8"))
    return dict(check="window", groups=groups, case=short, done={g: done(runs, g, short) for g in groups}, **judge(r, groups, short, rc))


def done(runs, group, short):
    return {j: sha(Path(runs)/f"PIPE/{group}/jobs/{j}/done.json") for j in settings.registered(group) if j.endswith("_"+short)}


def judge(r, groups, short, rc=0):
    """The full check of one case: held on every day, with the PROP day of every value replayed and every hour tested."""
    want = [f"PROP_{t}_{short}" for g in groups for t in settings.EFFECT[g]["value"]]
    days = sum(j.endswith("_"+short) and not j.startswith("start") for g in groups for j in settings.registered(g))
    need(rc == 0 and r["case"] == short and not r["problems"] and r["days"] == days and sorted(r["replayed"]) == sorted(want) and set(r["H_end"]) == set(want) and len(r["hours_tested"]) == 6,
         f"{short}: exit {rc}, {r['days']} of {days} days, replayed {r['replayed']}, hours {r['hours_tested']}, problems {r['problems'][:3]}")
    return dict(eta=r["eta"], eta_of_a_day_more=r["eta_of_a_day_more"], replayed=r["replayed"], hours_tested=r["hours_tested"], largest_difference=r["largest_difference"])


def jobs(gate):
    """{job of the gate: its arguments}: every check that the gate must hold."""
    groups, full = GATES[gate]
    return {f"records_{groups[-1]}": ["records", "@DIR", groups[-1]], **({f"window_{c}": ["window", "@DIR", ",".join(groups), c] for c in cases(groups[-1])} if full else {})}


def verdict(D, gate, runs):
    groups, full = GATES[gate]
    want, there = jobs(gate), {p.name for p in (D/"jobs").iterdir()} if (D/"jobs").exists() else set()
    need(there == set(want), f"{gate}: checks missing {few(set(want)-there)}; beyond the register {few(there-set(want))}")
    now = {g: complete(runs, g) for g in groups}
    for j, a in want.items():
        need((D/"jobs"/j/"done.json").exists(), f"{gate}/{j} has not ended")
        r = json.loads((D/"jobs"/j/"done.json").read_text(encoding="utf-8"))
        need(r["job"] == j and r["held"] is True and r["check"] == a[0], f"{gate}/{j}: its record is of {r['job']}, {r['check']}, held {r['held']}")
        if a[0] == "records":
            need(r["group"] == groups[-1] and r["done"] == now[groups[-1]], f"{gate}/{j}: the days have changed since they were checked")
        else:
            c = a[-1]
            need(r["case"] == c and r["done"] == {g: {k: h for k, h in now[g].items() if k.endswith("_"+c)} for g in groups}, f"{gate}/{j}: another case, or the days have changed since they were checked")
            judge(json.loads((D/"jobs"/j/"window.json").read_text(encoding="utf-8"))[0], list(groups), c)
    out = dict(gate=gate, groups=groups, checks=sorted(want), cases=cases(groups[-1]), days={g: sum(not k.startswith("start") for k in x) for g, x in now.items()}, done=now)
    (D/"GATE.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"GATE HELD {gate}: {len(want)} checks, {len(out['cases'])} cases, days {out['days']}")


def plan(IN, code, out, home):
    py, top = f"{home}/miniconda3/envs/Topo311/bin/python", code+"/topology_study"
    env = {"PYTHONPATH": f"{top}:{top}/experiments/node_miqp/diagnostics", "PTID_PENALTY": "p2", "PTID_P0_STRICT": "1", "PYTHONDONTWRITEBYTECODE": "1"}
    me, runs = f"{IN}/node_miqp/effectiveness/gate.py", f"{IN}/runs"
    for g, (groups, full) in GATES.items():
        J = [dict(id=j, cmd=[py, "-B", me, *a, runs], needs=[], hours=.1 if a[0] == "records" else .2*len(groups), gb=1. if a[0] == "records" else 2.5) for j, a in jobs(g).items()]
        x = dict(group=g, priority=5, after=list(groups), env=env, jobs=J, final=[py, "-B", me, "verdict", "@GROUP", g, runs])
        Path(out, g+".json").write_text(json.dumps(x, indent=1), encoding="utf-8")
        print(g, len(J), "checks of", groups[-1], "after", *groups, "; releases", *([k for k, v in RELEASES.items() if v == g] or ["nothing"]))


def main(what, *a):
    if what == "plan":
        return plan(*a)
    if what == "release":
        x = json.loads(Path(a[0]).read_text(encoding="utf-8"))
        x["after"] = [*x["after"], *({RELEASES[x["group"]]}-set(x["after"]))]
        return print(json.dumps(x, indent=1))
    D = Path(a[0])
    try:
        if what == "verdict":
            return verdict(D, *a[1:])
        D.mkdir(parents=True, exist_ok=True)
        t = time.time()
        r = dict(records=records, window=window)[what](D, *a[1:])
        (D/"done.part").write_text(json.dumps(dict(job=D.name, held=True, **r, seconds=round(time.time()-t, 1)), indent=1), encoding="utf-8")
        os.replace(D/"done.part", D/"done.json")
        print("HELD", D.name)
    except (Refused, settings.Refused) as e:
        print("GATE REFUSED:", e, flush=True)
        return 3


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
