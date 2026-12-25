"""The jobs of the remaining development experiments (PLAN_REMAINING.md) as plan files for jobqueue.py.

  python plan.py OUTDIR [GROUP ...]        writes OUTDIR/<group>.json (all groups without names)
  python plan.py --table [GROUP ...]       jobs and estimated hours by group

Every group is one experiment on seed 81 (the small test) or on seeds 82-86, which wait for the seed-81 group's check.
The hours are means of measured runs of the same kind (sources in PLAN_REMAINING.md); they order the jobs, no more."""

import json
import os
import sys
from pathlib import Path

HOME = os.environ.get("PIPE_HOME", "/home/ubuntu")
PY, Q, CODE = f"{HOME}/miniconda3/envs/Topo311/bin/python", f"{HOME}/PIPEin", f"{HOME}/Topo_P1M/topology_study"
IN, RUNS = f"{HOME}/P1Min", f"{HOME}/runs"
ENV = {"PYTHONPATH": f"{CODE}:{CODE}/experiments/node_miqp/diagnostics:{Q}", "PTID_PENALTY": "p2", "PYTHONDONTWRITEBYTECODE": "1"}
METERS = dict(M2p=74, A2p=74, M2s=68, A2s2=68, M1=52, A1=52, M0=55, N0=55)
MAIN = tuple(METERS)
OTHER = ("A2s", "A1b", "A2s3", "A2p2")
REST = (82, 83, 84, 85, 86)
# hours by layout: PROP at 6 and 8 days, SB at 6 to 8 days, one probing day with its day end and checks
X8 = dict(A1=.11, A2s2=.29, A2p=.42, N0=.12, M1=.13, M2s=.32, M2p=.47, M0=.15, A1b=.13, A2s=.30, A2s3=.28, A2p2=.48)
X6 = dict(A1=.12, A2s2=.33, A2p=.70, N0=.20, M1=.20, M2s=.45, M2p=1.0, M0=.25, A1b=.13, A2s=.35, A2s3=.33, A2p2=.80)
SB = dict(A1=.05, A2s2=.15, A2p=.25, N0=.06, M1=.05, M2s=.17, M2p=.30, M0=.07, A1b=.05, A2s=.15, A2s3=.15, A2p2=.25)
N15 = dict(A1=.21, A2s2=.35, A2p=1.2, N0=.40, M1=.62, M2s=.68, M2p=2.2, M0=.80)     # PROP at noise x1.5, 8 days
X5 = {x: 1.9*h for x, h in X6.items()}                                               # PROP at 5 days (74 h in 96 stored starts)
S5 = dict(A1b=.20, A2s=.35, A2s3=.35, A2p2=1.0)                                      # the 5 + 0 start
DAY = dict(A1=.42, A2s2=1.03, A2p=1.7, N0=.64, M1=.59, M2s=1.2, M2p=2.3, M0=.92, A1b=.45, A2s=1.05, A2s3=1.05, A2p2=1.8)
# more days under more noise: four cases a layout, first those whose own start leaves 18 days, then in seed order
OWN18 = dict(A1=[(86, 1)], A2s2=[(81, 1), (84, 0), (85, 0)], A2p=[(83, 0)], N0=[], M1=[(86, 1)], M2s=[(81, 1), (84, 0), (85, 0)],
             M2p=[(83, 0)], M0=[])


def noise_cases():
    """[(layout, seed, draw, moved)]: 32 cases; moved: the window begins at the data's first or second day instead."""
    out = []
    for x in MAIN:
        own = OWN18[x]
        more = [(s, k) for s in range(81, 87) for k in (0, 1) if (s, k) not in own][:4-len(own)]
        out += [(x, s, k, False) for s, k in own]+[(x, s, k, True) for s, k in more]
    return out


def name(x, s, k):
    if x in METERS:
        return f"main_edp_dev_{x}_{k}_n{METERS[x]}_s{s}"
    return f"main_edp_dev_{x}_{k}_n{OTHER_METERS[x]}_s{s}"


OTHER_METERS = json.loads((Path(__file__).resolve().parent/"other_meters.json").read_text())


def gb(n, days):
    """Memory of a run: the quadratic model's data (6 T n^2 (n + 1) / 2 numbers of 8 bytes) and a margin for the solver."""
    return round(.5+1.1*6*24*days*n*n*(n+1)/2*8/1e9, 2)


def meters(c):
    return int(c.split("_n")[1].split("_")[0])


def job(i, what, c, hours, days, *args, needs=()):
    return dict(id=i, cmd=[PY, "-B", f"{Q}/jobs.py", what, "@DIR", c, *map(str, args)], needs=list(needs), hours=round(hours, 3),
                gb=gb(meters(c), days))


def x0(tag, c, hours, days, arm, *more):
    return job(f"{tag}_{short(c)}", "x0", c, hours, days, "--days", days, "--arm", arm, *more)


def short(c):
    _, _, _, x, k, _, s = c.split("_")
    return f"{x}_{k}_{s}"


def group(g, priority, jobs, after=(), env=None):
    return dict(group=g, priority=priority, after=list(after), env={**ENV, **(env or {})}, jobs=jobs,
                final=[PY, "-B", f"{Q}/jobs.py", "final", "@GROUP", f"{RUNS}/PIPE/plan/{g}.json"])


# ------------------------------------------------------------------ the experiments
def layouts(seeds):
    """P1.2: the four other layouts: 6 + 0 (PROP, SB), SB at 8 + 0, 5 + 0 starts, NOORD and PROP at 5 + 1."""
    J = []
    for s in seeds:
        for x in OTHER:
            for k in (0, 1):
                c = name(x, s, k)
                J += [x0("PROP6", c, X6[x], 6, "PROP"), x0("SB6", c, SB[x], 6, "SB"), x0("SB8", c, SB[x], 8, "SB")]
                J.append(job(f"start_{short(c)}", "start", c, S5[x], 5))
                src = f"@GROUP/jobs/start_{short(c)}/start.jsonl"
                for kind, h in (("noord", .85), ("proposed", 1.)):
                    J.append(job(f"{kind}_{short(c)}", "day", c, h*DAY[x], 6, "--kind", kind, "--start", src,
                                 needs=[f"start_{short(c)}"]))
    return J


def psi(seeds):
    """P2.2: PROP's probing day on the M cases at a quarter and four times the reference value of evidence."""
    return [job(f"{kind}_{short(name(x, s, k))}", "day", name(x, s, k), h*DAY[x], 6, "--kind", kind, "--start",
                f"{IN}/starts_WGT_s8186.jsonl", "--ref", f"{RUNS}/P1M/x5_WGT_M_s8186.jsonl")
            for s in seeds for x in ("M2p", "M2s", "M1", "M0") for k in (0, 1) for kind, h in (("psi5000", .9), ("psi80000", 1.2))]


def transfer(seeds):
    """P2.1: every builder on each probing rule's data, all repetitions; SB on the first repetition of each rule."""
    J = []
    for s in seeds:
        for x in MAIN:
            for k in (0, 1):
                c = name(x, s, k)
                own = f"{IN}/x5_WGT_A_s8186.jsonl" if x[0] != "M" else f"{RUNS}/P1M/x5_WGT_M_s8186.jsonl"
                data = [("PROP", own, True), ("NOORD", f"{IN}/x5_WGTnoord_s8186.jsonl", True)]
                for rule, n in (("RAND-H", 5), ("RAND-F", 2), ("EXC", 1)):
                    run = "P13S81" if s == 81 else "P13S82to86"
                    data += [(f"{rule}{i}", f"{RUNS}/{run}/jobs/{rule}{i}_{short(c)}/day.jsonl", i == 1) for i in range(1, n+1)]
                for tag, path, sb in data:
                    J.append(job(f"{tag}_{short(c)}", "transfer", c, .01+sb*SB[x], 6, "--rows", path, *(["--sb"] if sb else [])))
    return J


def noise(first):
    """P3.1: noise x1.5 with 8, 12 and 18 days, and the normal noise with 8 days, on windows that hold 18 days."""
    J = []
    for x, s, k, moved in noise_cases():
        if (s == 81) != first:
            continue
        c = name(x, s, k)
        at = ["--start-hour", START18[c]] if moved else []
        for arm, H in (("PROP", None), ("SB", SB)):
            for days, f in ((12, 1.3), (18, 1.6)):
                J.append(x0(f"{arm}{days}n15", c, (H or N15)[x]*f*(1.4 if H else 1.), days, arm, "--noise", 1.5, "--budget", *at))
            if moved:                              # the 8 days of an unmoved window are stored rows
                J.append(x0(f"{arm}8n15", c, (H or N15)[x], 8, arm, "--noise", 1.5, "--budget", *at))
                J.append(x0(f"{arm}8n10", c, (H or X8)[x], 8, arm, "--budget", *at))
    return J


START18 = json.loads((Path(__file__).resolve().parent/"start18.json").read_text())


def ablation(seeds):
    """P4.1: PROP without the vote pool, and PROP without the pass of swaps, at 8 + 0 and 6 + 0."""
    return [x0(f"{arm}{d}", name(x, s, k), h*H[x], d, arm, "--budget") for s in seeds for x in MAIN for k in (0, 1)
            for arm, h in (("PROP-votes", 2.), ("PROP-swaps", .9)) for d, H in ((8, X8), (6, X6))]


def greedy(name_, priority, seeds, after=()):
    """P4.3: the labelled baseline PROP-greedy at 8, 6 and 5 passive days; hours from the earlier greedy arm (0.55 of the method's)."""
    J = [x0(f"GREEDY{d}", name(x, s, k), .6*H[x], d, "PROP-greedy") for s in seeds for x in MAIN for k in (0, 1)
         for d, H in ((8, X8), (6, X6), (5, X5))]
    return moved(group(name_, priority, J, after), f"{HOME}/PIPEin6")


def moved(g, folder):
    """The group with this folder's files taken from another folder of the server (used folders are never changed)."""
    return json.loads(json.dumps(g).replace(f"{Q}/", f"{folder}/").replace(f":{Q}\"", f":{folder}\""))


def unmetered(seeds):
    """P4.2: one unmetered load of 5% or 10% at three places, PROP and SB, 8 + 0."""
    KINDS, J = ("homes", "lights", "charger"), []
    for s in seeds:
        for li, x in enumerate(("A1", "A2p")):
            for k in (0, 1):
                for place in ("cabinet", "end", "board"):
                    for share in (.05, .10):
                        h = f"{place}:{share}:{KINDS[(2*li+k) % 3]}"      # as main_cases.hidden_instances
                        for arm, H in (("PROP", X8), ("SB", SB)):
                            J.append(x0(f"{arm}_{place}{round(100*share)}", name(x, s, k), 1.5*H[x], 8, arm, "--budget", "--hidden", h))
    return J


EDP = dict(F397=68, F34=78, F95=74, F83=51, F36=52, F100=49, F101=50)
# PROP's hours at 8 days in ~/runs/RF (2026-12-23, mean of two draws; the run budget sets them, so 5 and 6 days take about as long),
# and E15's hours of a whole probing day (start, day, day end) with 240 s limits (e15_np_x5_81.jsonl), an upper guide for the day itself
EDP8 = dict(F397=3.1, F34=3.4, F95=3.6, F83=2.7, F36=2.8, F100=1.5, F101=2.5)
E15DAY = dict(F397=3.1, F34=4.3, F95=4.7, F83=2.1, F36=2.3, F100=1.3, F101=2.0)
FIRST = tuple(f"EDP1/{kind}_F100_0_s81" for kind in ("noord", "proposed"))       # the small test of a day on a real feeder


def feeders(layouts, draws=(0, 1), first=()):
    """P1.1: the seven real feeders (two draws, seed 81): 6 + 0 (PROP, SB), 5 + 0 starts, NOORD and PROP at 5 + 1. The days
    of every case but the first wait for the first case's two days (`first`)."""
    J = []
    for x in layouts:
        for k in draws:
            c, h = f"main_edp_feeder_{x}_{k}_n{EDP[x]}_s81", EDP8[x]
            J += [x0("PROP6", c, h, 6, "PROP", "--budget", "--span16"), x0("SB6", c, .3, 6, "SB", "--budget", "--span16")]
            J.append(job(f"start_{short(c)}", "start", c, h, 5, "--span16"))
            for kind in ("noord", "proposed"):
                J.append(job(f"{kind}_{short(c)}", "day", c, h+E15DAY[x], 6, "--kind", kind, "--start",
                             f"@GROUP/jobs/start_{short(c)}/start.jsonl", "--span16", needs=[f"start_{short(c)}", *first]))
    return J


Q4 = f"{HOME}/PIPEin4"           # this folder's files of 2026-12-24, with the repaired R-hat (P3/NOTE_RHAT.md)


def repaired(g, priority, jobs):
    """A group whose runs use rhat_repair.py: from PIPEin4, with PIPE_REPAIR=1 and the repair's own final check."""
    x = json.loads(json.dumps(group(g, priority, jobs, env={"PIPE_REPAIR": "1"})).replace(f"{Q}/", f"{Q4}/").replace(f":{Q}\"", f":{Q4}\""))
    x["final"][2] = f"{Q4}/rf_repeat.py"
    return x


def passive_again():
    """The 18 passive real-feeder runs (PROP and SB) on the nine data sets with a wrong R-hat; hours of the stored runs."""
    from rf_repeat import PASSIVE
    H = {("PROP", "F34"): 3.3, ("PROP", "F95"): 3.6, ("PROP", "F83"): 3.2, ("SB", "F34"): .45, ("SB", "F95"): .3, ("SB", "F83"): .05}
    return [dict(id=f"{arm}{d}_{x}_{k}_s81", cmd=[PY, "-B", f"{Q}/rf_repeat.py", "run", "@DIR", f"{x}|{k}|{d}|{arm}", f"{HOME}/RFin/base.jsonl"],
                 needs=[], hours=H[arm, x], gb=gb(EDP[x], d)) for x, k, d in PASSIVE for arm in ("PROP", "SB")]


def more_days(name, first):
    """P1.1b: probing days 2 and 3 of the 14 chains with orders and the 14 without, each after its own day before; and PROP and SB on 7
    passive days, beside 5 + 2. first: the small test (F100, draw 0) and the runs at 7 + 0; else the other 13 cases. Hours: the first day's (loop, day end, checks) without the search that multi_day.py leaves out."""
    LOOP = dict(F397=1.7, F34=1.6, F95=1.4, F83=.7, F36=1.0, F100=.5, F101=.7)
    END = dict(F397=3.8, F34=3.6, F95=3.6, F83=3.4, F36=3.5, F100=1.8, F101=3.3)
    J = []
    for x in EDP:
        for k in (0, 1):
            c, g = f"main_edp_feeder_{x}_{k}_n{EDP[x]}_s81", "EDP1" if (x, k) == ("F100", 0) else "EDP3" if x in ("F34", "F95") else "EDP2"
            if first:
                J += [x0("PROP7", c, EDP8[x], 7, "PROP", "--budget", "--span16"), x0("SB7", c, .3, 7, "SB", "--budget", "--span16")]
            if first != ((x, k) == ("F100", 0)):
                continue
            for kind in ("noord", "proposed"):
                past, need = [f"{RUNS}/PIPE/{g}/jobs/{kind}_{short(c)}"], f"{g}/{kind}_{short(c)}"
                for d in (2, 3):
                    i = f"{kind}{d}_{short(c)}"
                    J.append(dict(id=i, cmd=[PY, "-B", f"{Q5}/multi_day.py", "day", "@DIR", c, "--kind", kind, "--past", *past],
                                  needs=[need], hours=round(LOOP[x]+END[x], 2), gb=gb(EDP[x], 5+d)))
                    past, need = [*past, f"@GROUP/jobs/{i}"], i
    return json.loads(json.dumps(group(name, 13, J, env={"PIPE_REPAIR": "1"})).replace(f":{Q}\"", f":{Q5}\"").replace(f"{Q}/", f"{Q5}/"))


Q5 = f"{HOME}/PIPEin5"

GROUPS = {
    "EDP1": lambda: group("EDP1", 10, feeders(("F100",), (0,))),
    "EDP2": lambda: group("EDP2", 11, feeders(("F34", "F95", "F397", "F36", "F83", "F101"), first=FIRST)+feeders(("F100",), (1,), FIRST)),
    # F34 and F95 of EDP2, held 2026-12-23, and the touched passive runs: with the repaired R-hat (the user, 2026-12-24)
    "EDP3": lambda: repaired("EDP3", 11, feeders(("F34", "F95"), first=FIRST)),
    "RFR": lambda: repaired("RFR", 12, passive_again()),
    # probing days 2 and 3 on the real feeders (the user, 2026-12-24); EDM2 is added after the test of EDM1's first case
    "EDM1": lambda: more_days("EDM1", True),
    "EDM2": lambda: more_days("EDM2", False),
    "LAY81": lambda: group("LAY81", 20, layouts((81,))),
    "LAY8286": lambda: group("LAY8286", 21, layouts(REST), ["LAY81"]),
    "TRA81": lambda: group("TRA81", 30, transfer((81,)), env={"PTID_ETA_HOURS": "120"}),
    "TRA8286": lambda: group("TRA8286", 31, transfer(REST), ["TRA81"], {"PTID_ETA_HOURS": "120"}),
    "PSI81": lambda: group("PSI81", 32, psi((81,))),
    "PSI8286": lambda: group("PSI8286", 33, psi(REST), ["PSI81"]),
    "NOI81": lambda: group("NOI81", 40, noise(True)),
    "NOI8286": lambda: group("NOI8286", 41, noise(False), ["NOI81"]),
    "ABL81": lambda: group("ABL81", 50, ablation((81,))),
    "ABL8286": lambda: group("ABL8286", 51, ablation(REST), ["ABL81"]),
    "UNM81": lambda: group("UNM81", 55, unmetered((81,))),
    # the greedy union search in place of the node MIQP (the user, 2026-12-25)
    "GRD81": lambda: greedy("GRD81", 60, (81,)),
    "GRD8286": lambda: greedy("GRD8286", 61, REST, ["GRD81"]),
    "RF2": lambda: __import__("rf2_job").plan("RF2", f"{HOME}/PIPEin7/rf2_base.jsonl", f"{HOME}/PIPEin7"),       # real_feeders/PLAN_RF.md
}


def main(argv):
    table = argv[:1] == ["--table"]
    names = argv[1:] or list(GROUPS)
    total = [0, 0.]
    for g in names:
        x = GROUPS[g]()
        h = sum(j["hours"] for j in x["jobs"])
        assert len({j["id"] for j in x["jobs"]}) == len(x["jobs"]), g
        assert not any(c.endswith(("_s93", "_s94")) for j in x["jobs"] for c in j["cmd"]), "a reserved seed"
        total = [total[0]+len(x["jobs"]), total[1]+h]
        if not table:
            Path(argv[0]).mkdir(parents=True, exist_ok=True)
            (Path(argv[0])/f"{g}.json").write_text(json.dumps(x, indent=1), encoding="utf-8")
        print(f"{g:9s} {len(x['jobs']):4d} jobs {h:6.1f} job-h, longest {max(j['hours'] for j in x['jobs']):.1f} h, "
              f"memory at most {max(j['gb'] for j in x['jobs']):.1f} GB a job")
    print(f"{'all':9s} {total[0]:4d} jobs {total[1]:6.1f} job-h")


if __name__ == "__main__":
    main(sys.argv[1:])
