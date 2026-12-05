"""Check (b), 2026-12-05 (the user: "Can our proposed method raise new questions during the probe day?"; "run checks
asap"). Offline, evaluation only: the frozen method is not touched.

A probing day asks the one-edit rivals of its working tree T that score within m of T when the questions are built
(hour 0, or a rebuild when a rival beats T by m); under one T no rival joins later. For each probing day whose end
leader is the last build's T (targets.lead == "T", so targets.lead_tree is T), this rebuilds the day's data as the day
had it (the passive days, then the probing hours with their logged orders, to 0.01 kW, as wrong_cert_check.py and
probed_baselines.py rebuild them) and, at the build hour (a control: it must give the asked names back) and at hours
6, 12, 18, 23 and 24 (all data) after it, builds T's one-edit rivals within m on the data so far
(probe_cert.questions, as climb calls it, without the polish: T is already the climbed tree). A rival within m whose
name the build never had is "unasked": its gap to T then, and whether it is closer to the truth than T
(probe_cert.truth_direction: MAST distance and right paths). A rival keeps its name across hours when its edit is the
same (names are edits of T's lines), except the node MIQP's unions ("L<c> other", "new at ..."), whose tree can change
under one name; those are not compared here.
Run from topology_study (PYTHONPATH set); the fast pass (unions left out) is the default, --unions adds them
at hours 12 and 24 only; --summary reads OUT (control, per set and hour, the closer rivals, the rivals that guard
a true cabinet line of T left uncertified):
    python -B unasked_rivals.py OUT ROWS[:DAYS] [ROWS[:DAYS] ...] [--workers W] [--unions]
    python -B unasked_rivals.py --summary OUT     (5 + 1: OUT = phaseB/checkb_unasked_x5.jsonl)
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
from pathlib import Path

import numpy as np

M = 4.6


def case(name, days):
    from ptid.runs import main_cases as mc
    pool, layout, draw, _, seed = name.replace("main_edp_", "").split("_")
    f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
    return f if 24*days == f.hours else replace(f, hours=24*days)


def data_until(f, S, h):
    """The data at the top of hour h of the (single) probing day: the passive days, then hours 0..h-1 with orders."""
    from ptid.runs import probe_cert as P
    from ptid.runs.node_study import BASE_KW, Simulator, join
    sim = Simulator(f)
    start = f.hours-24
    data = sim.hours(0, start)
    for e in S["days"][0]["hourly"][:h]:
        o = e.get("order") or {}
        u = None
        if o:
            u = np.zeros(f.n)
            for i, a in o.items():
                u[int(i)] = a/BASE_KW
        data = join(data, sim.hours(start+e["hour"], 1, u, None if u is None else P.ORDER_TAN*u))
    return data


def unions(k):
    return k.endswith(" other") or k.startswith("new at")


def job(name, days, S, fast, hours):
    """fast: the node MIQP's unions off in this process only (P.NEW_LINES False, node_label's "other" None), so only
    the edits that keep their name are built; else the unions too, each compared with its build by `toward`."""
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc, node_probe, probe_cert as P
    from ptid.runs.node_study import model_of, score
    mc.probe_settings((12, 2000, 30000, 20000), (), "X240")      # as procedure_check: the runs' settings
    if fast:
        P.NEW_LINES = False
        P.node_label = lambda *a, **k: {"other": None}
    f = case(name, days)
    day = S["days"][-1]
    tg, log = day["targets"], day["hourly"]
    if tg["lead"] != "T":
        return dict(case=name, skipped=f"end leader {tg['lead']}")
    T = canonical(tuple(C) for C in tg["lead_tree"])
    b = max([e["hour"] for e in log if e.get("asked")], default=0)
    asked = set(log[b]["open"]) | set(log[b].get("closed") or {})
    built = log[b].get("toward") or {}
    _, load = model_of(data_until(f, S, 0))
    if not load and any(max(C) >= f.n for C in S["start"]["tree"]):
        load = True
    up = node_probe.participants(f)[0]
    out = dict(case=name, build=b, asked=len(asked), fast=fast, hours={})
    for h in [b, *[h for h in hours if h > b]]:
        model, _ = model_of(data_until(f, S, h), load=load)
        trees, _ = P.questions(model, T, P.SECONDS, within=M, up=up)
        H0 = score(model, T)
        now = {k for k in trees if k != "T"}
        miss = {k: trees[k] for k in now - asked if not unions(k)}
        both = {k: trees[k] for k in now & asked if unions(k)} if not fast else {}
        newu = {k: trees[k] for k in now - asked if unions(k)}
        toward = P.truth_direction(f, {"T": T, **miss, **both, **newu}) if (miss or both or newu) else {}
        changed = {k: dict(gap=round(score(model, t)-H0, 2), toward=toward[k], built=built.get(k))
                   for k, t in both.items() if built.get(k) is not None and list(toward[k]) != list(built[k])}
        out["hours"][h] = dict(within=len(now), asked_now=len(now & asked),
                               control_missing=sorted(k for k in asked - now if not unions(k) and not k.startswith("led")),
                               unasked={k: dict(gap=round(score(model, t)-H0, 2), toward=toward.get(k))
                                        for k, t in miss.items()},
                               unions_changed=changed,
                               unions_new={k: dict(gap=round(score(model, t)-H0, 2), toward=toward.get(k))
                                           for k, t in newu.items()})
    return out


def summary(path):
    import statistics
    from ptid.method.sets import canonical
    from ptid.runs.node_probe2 import meter_lines, root_lines
    rows = [json.loads(x) for x in open(path) if "hours" in json.loads(x)]
    bad = [(r["case"], r["build"], r["hours"][str(r["build"])]["control_missing"]) for r in rows
           if r["hours"][str(r["build"])]["control_missing"]]
    print(f"{len(rows)} days checked; control (asked names missing at the build hour): {len(bad)} days {bad}")
    for s in "AM":
        R = [r for r in rows if ("_M" in r["case"]) == (s == "M")]
        print(f"\n=== set {s}: {len(R)} days; build hour median {statistics.median(r['build'] for r in R)}")
        for h in ("6", "12", "18", "23", "24"):
            at = [r for r in R if h in r["hours"]]
            U = [v for r in at for v in r["hours"][h]["unasked"].values()]
            closer = sum(v["toward"][0] > 0 or (v["toward"][0] == 0 and v["toward"][1] > 0) for v in U)
            print(f"  h{h:>2}: within m {sum(r['hours'][h]['within'] for r in at)}, unasked {len(U)} on "
                  f"{sum(bool(r['hours'][h]['unasked']) for r in at)} of {len(at)} days; gaps "
                  f"{sorted(round(v['gap'], 1) for v in U)}; closer to the truth than T {closer}")
        print("  unasked at hour 24 (all data):")
        for r in R:
            u = r["hours"].get("24", {}).get("unasked") or {}
            if not u:
                continue
            name, rung = r["case"], r["rung"]
            days = int(rung.split("_x")[1][0])+1
            row = next(json.loads(x) for x in open(Path(__file__).parents[1]/"phaseB"/f"{rung}_{name[-3:]}.jsonl")
                       if name in x)
            f = case(name, days)
            day = row["splits"]["1"]["days"][-1]
            T = canonical(tuple(C) for C in day["targets"]["lead_tree"])
            _, line_of = meter_lines(T, f.n)
            cab = {T.index(line_of[tuple(sorted(x))]): day["certified"][i] for i, x in enumerate(root_lines(f))
                   if tuple(sorted(x)) in line_of}
            for k, v in sorted(u.items(), key=lambda x: x[1]["gap"]):
                c = int(k.split()[0][1:]) if k.startswith("L") else None
                guard = "" if c not in cab else f"; guards a true cabinet line, certified {cab[c]}"
                first = min(int(h) for h, w in r["hours"].items() if k in w["unasked"])
                print(f"    {name.replace('main_edp_dev_', ''):16s} build h{r['build']:2d} {k:18s} gap {v['gap']:5.2f} "
                      f"[MAST closer, right paths more] {v['toward']} (first h{first}){guard}")


def main():
    args = sys.argv[1:]
    if args[0] == "--summary":
        return summary(args[1])
    workers, fast, hours = 8, "--unions" not in args, (6, 12, 18, 23, 24)
    if not fast:
        args.remove("--unions")
        hours = (12, 24)
    if "--workers" in args:
        i = args.index("--workers")
        workers = int(args[i+1])
        del args[i:i+2]
    out, todo = Path(args[0]), []
    done = {json.loads(x)["case"]+json.loads(x).get("rung", "") for x in open(out)} if out.exists() else set()
    for spec in args[1:]:
        path, days = spec.rsplit(":", 1) if spec[-2:-1] == ":" or spec[-3:-2] == ":" else (spec, "6")
        rung = Path(path).name.split("_s")[0]
        for line in open(path):
            r = json.loads(line)
            S = (r.get("splits") or {}).get("1")
            if S and S.get("days") and r["feeder"]+rung not in done:
                todo.append((r["feeder"], int(days), S, rung))
    print(f"{len(todo)} days to check -> {out}", flush=True)
    with ProcessPoolExecutor(workers) as pool:
        jobs = {pool.submit(job, n, d, S, fast, hours): (n, rung) for n, d, S, rung in todo}
        for j in as_completed(jobs):
            n, rung = jobs[j]
            try:
                row = j.result()
            except Exception as e:
                print(f"{n}: failed: {type(e).__name__}: {e}", flush=True)
                continue
            row["rung"] = rung
            with open(out, "a") as fh:
                fh.write(json.dumps(row)+"\n")
            hs = row.get("hours", {})
            print(f"{rung} {n}: " + (row.get("skipped") or "; ".join(
                f"h{h}: {v['within']} within m, {len(v['unasked'])} unasked, control missing "
                f"{len(v['control_missing'])}" for h, v in hs.items())), flush=True)


if __name__ == "__main__":
    main()
