"""Wrong certificates counted over every false cabinet line: the measure of prediction 3 (main_cases.PREDICTIONS) and
of every "wrong certificates" column (the user, 2026-12-05: "Yes, fix them", after a code review found that the rows
test only false lines over half the meters: main_cases' `extra_decided` and node_probe2.outcome's `wrong`; a smaller
false cabinet line was never certified, so a wrong certificate on it could not be seen). Fixed before E7's rows are
read (EXPERIMENTS.md section 6). Offline: the method and the rows are unchanged.

For every tree that carries certificates, every cabinet line of it (a line that holds two or more lines of the tree,
probe_cert.cabinet_lines: the lines Algorithm 1's line 17 certifies, as the standalone's alg1.py) whose meters are
not a true line is certified as the method certifies (node_probe2.certify: the node flip test and the one-meter
check, both at m), on the data the tree was made from:
  Algorithm 1's rows (main_cases run / full --out): each arm with a certificate (`certified` in its row), on the
      case's days, the limit Settings.cert_seconds or 60 s, as main_cases.one;
  the probing rungs (main_cases full --probe-out, day_replay rows): the start tree on the rung's passive days, and
      each day's end tree on those days and the probing days rebuilt from the logged orders in the rung's world
      (probe_cert.rebuild_day; kW to 1e-6 since 2026-12-06, to 0.01 before: the rebuilt data differ from the run's by
      that rounding), 60 s (node_probe2.SECONDS) as the rows.
The feeder is rebuilt from the row (Algorithm 1's rows hold its settings; a probing row holds the case's name and,
since 2026-12-06, each rung's `hours`; for older probing rows --days gives the days, 8 by default). With --verify, one true cabinet line the row certified is certified again on
each rebuilt day's data, and its one-meter gap is compared with the row's (a check of the rebuild).
Prints, per file and arm (or rung side): trees, false cabinet lines, of them certified (wrong), those in the controls
(M0, N0), and how many of the false lines were over half the meters (the only ones the rows tested); then each false
line certified. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/wrong_cert_check.py ROWS [ROWS ...] [--days D] [--workers W] [--verify]
"""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace


CONTROLS = ("M0", "N0")


def name_of(r):
    return r["feeder"]["name"] if isinstance(r["feeder"], dict) else r["feeder"]


def feeder(r, days):
    """The case of row r: make_main from its name, with the row's days, meter noise and cables (Algorithm 1's rows hold
    them: main_cases.with_settings) or `days` (probing rows); checked against the row's feeder when it holds one."""
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import feeder_dict
    pool, layout, draw, _, seed = name_of(r).replace("main_edp_", "").split("_")
    f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
    d = r["feeder"] if isinstance(r["feeder"], dict) else None
    if d is None:
        return replace(f, hours=24*days) if 24*days != f.hours else f
    f = replace(f, hours=d["hours"], v_noise=d["v_noise"], roots=tuple((tuple(c), x, p) for c, x, p in d["roots"]),
                pf=tuple(d.get("pf", ())))                # rows before 2026-12-06: every load at 0.95
    fd = feeder_dict(f)
    if "pf" not in d:
        fd.pop("pf", None)
    same = json.loads(json.dumps(fd, default=str)) == json.loads(json.dumps(d, default=str))
    if not same:
        raise ValueError(f"{name_of(r)}: the rebuilt feeder differs from the row's")
    return f


def false_cabinets(f, tree):
    """(the tree's lines, {false cabinet line's meters: the line}): the tree's cabinet lines (probe_cert.cabinet_lines,
    over its leaves, with the unmetered load when it holds it) whose meters are not a true line."""
    from ptid.method.sets import canonical
    from ptid.runs.probe_cert import cabinet_lines
    from ptid.runs.node_study import truth
    true = {tuple(sorted(C)) for C in truth(f)[0]}
    lines = canonical(tuple(C) for C in tree)
    meters = {L: tuple(sorted(i for i in L if i < f.n)) for L in cabinet_lines(lines)}
    return lines, {g: L for L, g in meters.items() if g not in true}


def model_for(data, tree, n, load=None):
    """The identification model the tree was certified on: the gate's decision, or the load modelled when the tree holds
    it (leaf n) or the row says so."""
    from ptid.runs.node_study import model_of
    if load is None:
        load = any(max(C) >= n for C in tree) or None
    return model_of(data, load=load)[0] if load is not None else model_of(data)[0]


def certify_all(model, lines, false, n, seconds):
    from ptid.runs.node_probe2 import certify
    out = []
    for g, C in false.items():
        c = certify(model, lines, C, n, seconds)
        out.append(dict(line=list(g), size=len(g), decided=bool(c["decided"]), node=c["node"],
                        node_gap=round(c["node_gap"], 2), meter_gap=round(c["meter_gap"], 2)))
    return out


def alg1_job(r, days, arms):
    """Algorithm 1's arms of one row: [(arm, [false lines with their certificate])]."""
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import Simulator
    f = feeder(r, days)
    settings = mc.arm_settings(mc.limits(r.get("limits") or "mid"))
    todo = [(a, *false_cabinets(f, x["tree"])) for a, x in r["arms"].items()
            if "certified" in x and (not arms or a in arms)]
    data, res = None, []
    for a, lines, false in todo:
        if false and data is None:
            data = Simulator(f).history()
        seconds = (settings[a].cert_seconds if a in settings else 0.) or 60.
        res.append((a, certify_all(model_for(data, lines, f.n, r.get("load_modelled")), lines, false, f.n, seconds)
                    if false else []))
    return name_of(r), f.n, res


def rung_job(r, days, verify):
    """Each probing rung of one row: [(split/side, [false lines with their certificate], verify note)]."""
    from ptid.runs import households, main_cases as mc, probe_cert as P
    from ptid.runs.node_probe2 import SECONDS, certify, meter_lines
    from ptid.runs.node_study import Simulator
    f = feeder(r, days)
    sim, res = Simulator(f), []
    for k, S in sorted(r.get("splits", {}).items()):
        if not S or not S.get("days"):
            continue
        k = int(k)
        fk = replace(f, hours=S.get("hours") or f.hours, pf=mc.pf_of(S))   # the rung's own case length and power
        if fk != f:                                     # factors (rows since 2026-12-06; before: --days, 0.95)
            f, sim = fk, Simulator(fk)
        start = f.hours-24*k
        data = sim.hours(0, start)
        sides = [("start", S["start"], data)]
        kind = households.kind_of(S.get("switches"))    # the world the rung ran in (FLEX_MODEL.md)
        P.battery_days(f, len(S["days"]), kind)         # the battery world's M days: one (D20 review, F1)
        for d, day in enumerate(S["days"]):
            data = P.rebuild_day(f, sim, data, start+24*d, day["hourly"], kind)
            sides.append((f"day {d+1}", day, data))
        for side, x, dat in sides:
            lines, false = false_cabinets(f, x["tree"])
            load = x.get("load") is not None            # outcome() records the load's place only when it is modelled
            note = None
            if verify:
                model = model_for(dat, lines, f.n, load)
                meter, line_of = meter_lines(lines, f.n)
                for rl, ok, gap in zip(f.root_lines(), x["certified"], x.get("meter_gap") or []):
                    if ok and rl in line_of and gap is not None:
                        c = certify(model, lines, line_of[rl], f.n, SECONDS)
                        note = f"meter gap {c['meter_gap']:.2f} against the row's {gap:.2f}"
                        break
            if false:
                model = model_for(dat, lines, f.n, load)
                res.append((f"{k}: {side}", certify_all(model, lines, false, f.n, SECONDS), note))
            else:
                res.append((f"{k}: {side}", [], note))
    return name_of(r), f.n, res


def main():
    p = argparse.ArgumentParser()
    p.add_argument("rows", nargs="+")
    p.add_argument("--days", type=int, default=8, help="the days of a probing row's case (its rows do not hold them)")
    p.add_argument("--arms", default="", help="Algorithm 1's arms to check (default: every arm with a certificate)")
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--verify", action="store_true")
    a = p.parse_args()
    arms = tuple(x for x in a.arms.split(",") if x)
    for fn in a.rows:
        rows = [json.loads(x) for x in open(fn) if x.strip()]
        ladder = [r for r in rows if "splits" in r]
        plain = [r for r in rows if "arms" in r]
        with ProcessPoolExecutor(a.workers) as pool:
            jobs = [pool.submit(alg1_job, r, a.days, arms) for r in plain] + \
                   [pool.submit(rung_job, r, a.days, a.verify) for r in ladder]
            out, skipped = [], []
            for r, j in zip(plain+ladder, jobs):
                try:
                    out.append(j.result())
                except Exception as e:                  # e.g. E5's twins (a hidden source): not a main case
                    skipped.append(f"{name_of(r)}: {e!r}")
        tally, wrong, notes = {}, [], []
        for name, n, res in out:
            control = any(f"_{c}_" in name for c in CONTROLS)
            for item in res:
                key, lines = item[0], item[1]
                key = key.split(": ")[-1] if ": " in key else key       # rung sides pooled over splits
                t = tally.setdefault(key, dict(trees=0, false=0, wrong=0, control_false=0, control_wrong=0, big=0))
                t["trees"] += 1
                t["false"] += len(lines)
                t["wrong"] += sum(x["decided"] for x in lines)
                t["big"] += sum(x["size"] > n/2 for x in lines)
                if control:
                    t["control_false"] += len(lines)
                    t["control_wrong"] += sum(x["decided"] for x in lines)
                wrong += [(name, item[0], x) for x in lines if x["decided"]]
                if len(item) > 2 and item[2]:
                    notes.append(f"{name} {item[0]}: {item[2]}")
        print(f"== {fn}: {len(plain)} Algorithm 1 rows, {len(ladder)} probing rows")
        print("| arm / side | trees | false cabinet lines | certified (wrong) | in the controls: false / wrong | "
              "of the false, over half the meters (the rows tested these) |")
        print("| --- | ---: | ---: | ---: | --- | ---: |")
        for key, t in tally.items():
            print(f"| {key} | {t['trees']} | {t['false']} | {t['wrong']} | {t['control_false']} / "
                  f"{t['control_wrong']} | {t['big']} |")
        for name, key, x in wrong:
            print(f"   WRONG: {name} {key}: line of {x['size']} meters {x['line']} (node {x['node']}, gaps "
                  f"{x['node_gap']}, {x['meter_gap']})")
        for line in notes:
            print(f"   verify: {line}")
        for line in skipped:
            print(f"   skipped: {line}")


if __name__ == "__main__":
    main()
