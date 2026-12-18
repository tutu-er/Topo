"""The spend readout of P0's baselines (2026-12-18, D6 and D22; registered in EXPERIMENTS.md before any row): for each
baseline day (day_replay.py --baseline: RAND-H, RAND-F, EXC) against the proposed day of the same case it was planned
from (PLAN, the proposed day's rows):
  r_S  the settled day ratio, settled CNY of the baseline day / settled CNY of the proposed day (the primary economic
       measure; D6's target: median r_S over all case-repetition days at least 0.95);
  r_C  the committed ratio; and the baseline day's delivered and ordered kWh, meters (homes) ordered, order hours,
       the CNY left unspent after the last plan hour.
Per rule and RAND's fill (probe_cert.FILLS: "repair" registered, the main session's A2 before any row, reported under
the rule's own name; "largest" the labelled spend comparison, reported as "RULE (largest)", never a baseline): the
median, quartiles, minimum and share below 0.95 of r_S over every case-repetition day, r_C beside it, and the per-case
means over the repetitions (D6: averaged within a case before pairing) with their median. Cases whose proposed day
settled 0 CNY are named and left out of the ratios.
Why the baselines under-spend: each plan hour's stop (probe_cert.order_limit: what keeps the order from taking one
more participant; "target": no offer within the CNY left, "cap": offers within the CNY left but none within the power
cap left (the cap binds), "homes": 12 participants, "transformer", "band", "no offer", "open"; "target" / "budget"
also for a plan hour with nothing to buy), counted per rule, with the CNY left in the cap-bound hours; also the order
hours whose summed |u| is within CAP_TOL_KW of the hour's power cap (cap_kw). EXC's MILPs: proved (optimal) and
stopped solves are counted, with the cuts.
Checks (any failure: "BASELINE CHECK FAILED", exit 1): PLAN's rows are proposed days (day_replay.plan_row_problem: no
NOORD, baseline or random day); each day's plan is the plan file's (day_replay.plan_of on the row's basis; RAND-F's
hours recomputed with day_replay.plan_f); orders only in plan hours; no hour's committed CNY above its target by more
than 1e-9 (each hour's logged unrounded `over`); a single row per case, rule, fill and repetition; every RAND row
records its fill, one of probe_cert.FILLS, the same in the split and the day's targets (an EXC row none); every rule
with at least one r_S; every file given holds at least one row (a missing or empty file is never read as no rows of a
rule). --reps registered (P1: RAND-H 1-5, RAND-F 1-2, EXC 1) or --reps 1,2 (a smoke): every case of
PLAN has exactly these repetitions of every rule (and fill) in the rows.
--gate X: also fail when RAND-H's or RAND-F's median r_S on the registered fill ("repair") is below X (the seed-81
smoke's gate, 0.95, D6), when no row of the registered fill is given, or when RAND-H or RAND-F appears in the rows (on
any fill) without a row of the registered fill (the comparison alone never stands in for the gated rule); EXC's median
and the "largest" comparison's are printed against X but not gated (EXC's first objective is the most power, D22).

Run from topology_study:
    python -B experiments/node_miqp/diagnostics/baseline_ratio.py PLAN.jsonl BASELINE.jsonl [...] [--k K] [--gate X]
        [--reps registered|R,...]
"""
from collections import Counter, defaultdict
from pathlib import Path
import statistics
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import day_replay as dr                                  # noqa: E402
from ptid.runs import probe_cert as P                   # noqa: E402
from ptid.runs.node_study import read_rows              # noqa: E402

TARGET = .95                                            # D6: the median settled ratio's target
OVER_TOL = 1e-9                                         # CNY: an hour's committed spend above its target
CAP_TOL_KW = 1e-3                                       # kW: an order hour at its power cap (probe_cert.EXC_TOL_KW)
GATED = ("RAND-H", "RAND-F")                            # --gate's rules (D6's spend-matched baselines), on the
REGISTERED_FILL = P.FILLS[0]                            # registered fill "repair" (A2) only


def day_of(row, k):
    return row["splits"][str(k)]["days"][0]


def label(b):
    """A baseline day's rule as reported: the rule (EXC, or RAND on the registered fill "repair"), with RAND's fill
    when it is the labelled comparison ("RAND-H (largest)"); a RAND row without a fill as "RAND-H (no fill)"."""
    if b["rule"] == "EXC" or b.get("fill") == REGISTERED_FILL:
        return b["rule"]
    return f"{b['rule']} ({b.get('fill') or 'no fill'})"


def gated(rule):
    """Whether --gate reads this reported rule: RAND-H or RAND-F on the registered fill."""
    return rule in GATED


def readout(plan_rows, rows, k=1, reps=None):
    """([one record per baseline day], [problems]): the ratios and the checks of the module's docstring. reps: None
    (no completeness check), "registered" or a list of repetitions every case of PLAN must have."""
    plans = {r["feeder"]: r for r in plan_rows}
    out, problems, seen = [], [], Counter()
    for name, p in plans.items():
        why = dr.plan_row_problem(p, k)
        if why:
            problems.append(f"{name}: {why} (PLAN must hold proposed days)")
    for r in rows:
        S = r["splits"][str(k)]
        b, d = S["baseline"], day_of(r, k)
        name, rule, rep = r["feeder"], label(b), b["rep"]
        seen[(rule, name, rep)] += 1
        if b["rule"] == "EXC" and "fill" in b:
            problems.append(f"{name} EXC rep {rep}: a fill {b['fill']!r} recorded (EXC has none)")
        elif b["rule"] != "EXC":
            logged = (d.get("targets") or {}).get("baseline") or {}
            if b.get("fill") not in P.FILLS:
                problems.append(f"{name} {rule} rep {rep}: fill {b.get('fill')!r} (every RAND row records one of "
                                f"{', '.join(P.FILLS)})")
            elif "fill" in logged and logged["fill"] != b["fill"]:
                problems.append(f"{name} {rule} rep {rep}: the day's targets record the fill {logged['fill']!r}")
        p = plans.get(name)
        if p is None:
            problems.append(f"{name} {rule} rep {rep}: no proposed day in the plan file")
            continue
        plan = dr.plan_of(p, k, b["basis"])
        if b["rule"] == "RAND-F":
            plan = dr.plan_f(plan, name, rep)
        logged = {int(h): c for h, c in b["plan"].items()}
        if logged != plan:
            problems.append(f"{name} {rule} rep {rep}: its plan is not the plan file's")
        outside = [e["hour"] for e in d["hourly"] if e.get("order") and e["hour"] not in logged]
        if outside:
            problems.append(f"{name} {rule} rep {rep}: orders outside the plan hours {outside}")
        over = max((e["baseline"]["over"] for e in d["hourly"] if "over" in e.get("baseline", {})), default=0.)
        if over > OVER_TOL:
            problems.append(f"{name} {rule} rep {rep}: an hour committed {over:.3g} CNY above its target")
        pd = day_of(p, k)
        exc = Counter()
        for e in d["hourly"]:
            for s in e.get("baseline", {}).get("status", ()):
                exc["proved" if s == "optimal" else "stopped"] += 1
            exc["cuts"] += sum(e.get("baseline", {}).get("cuts", ()))
        hours = [e["baseline"] for e in d["hourly"] if "baseline" in e]
        at_cap = sum(1 for e in d["hourly"] if e.get("order") and "cap_kw" in e.get("baseline", {})
                     and e["baseline"]["kw"] >= e["baseline"]["cap_kw"]-CAP_TOL_KW)
        stops = Counter(x.get("stop", "not logged") for x in hours)
        out.append(dict(feeder=name, rule=rule, rep=rep, basis=b["basis"],
                        r_S=d["settled"]/pd["settled"] if pd["settled"] > 0 else None,
                        r_C=d["cost"]/pd["cost"] if pd["cost"] > 0 else None,
                        settled=d["settled"], committed=d["cost"], plan_settled=pd["settled"],
                        plan_committed=pd["cost"],
                        target=sum(logged.values()), unspent=d["targets"]["baseline"]["unspent"],
                        kwh=d["kwh"], kwh_delivered=d["kwh_delivered"], homes=d["homes"], hours=d["hours"],
                        plan_hours=len(logged), over=over, exc=dict(exc), at_cap=at_cap, stops=dict(stops),
                        cap_left_cny=sum(x.get("left_cny", 0.) for x in hours if x.get("stop") == "cap"),
                        repairs=sum(x.get("repairs", 0) for x in hours)))
    problems += [f"{name} {rule} rep {rep}: {n} rows" for (rule, name, rep), n in seen.items() if n > 1]
    if reps is not None:
        for rule in sorted({x["rule"] for x in out}):
            want = dr.reps_of(rule.split(" ")[0]) if reps == "registered" else list(reps)
            for name in sorted(plans):
                got = sorted(rep for (r_, n_, rep) in seen if r_ == rule and n_ == name)
                if got != want:
                    problems.append(f"{name} {rule}: repetitions {got}, not {want}")
    return out, problems


def quantiles(x):
    q = np.percentile(x, [25, 50, 75]) if x else [float("nan")]*3
    return dict(n=len(x), q1=float(q[0]), median=float(q[1]), q3=float(q[2]), min=min(x, default=float("nan")),
                below=sum(v < TARGET for v in x)/len(x) if x else float("nan"))


def summary(records):
    """{rule: the distribution of r_S and r_C, the per-case means of r_S, totals, the zero-settled cases}."""
    by = defaultdict(list)
    for x in records:
        by[x["rule"]].append(x)
    out = {}
    for rule, xs in sorted(by.items()):
        rs = [x["r_S"] for x in xs if x["r_S"] is not None]
        rc = [x["r_C"] for x in xs if x["r_C"] is not None]
        cases = defaultdict(list)
        for x in xs:
            if x["r_S"] is not None:
                cases[x["feeder"]].append(x["r_S"])
        means = {c: statistics.mean(v) for c, v in sorted(cases.items())}
        exc, stops = Counter(), Counter()
        for x in xs:
            exc.update(x["exc"])
            stops.update(x["stops"])
        out[rule] = dict(r_S=quantiles(rs), r_C=quantiles(rc), case_means=means,
                         case_median=statistics.median(means.values()) if means else float("nan"),
                         zero=sorted({x["feeder"] for x in xs if x["r_S"] is None}),
                         reps=sorted({x["rep"] for x in xs}), days=len(xs),
                         settled=sum(x["settled"] for x in xs), committed=sum(x["committed"] for x in xs),
                         plan_settled=sum(x["plan_settled"] for x in xs), unspent=sum(x["unspent"] for x in xs),
                         kwh=sum(x["kwh"] for x in xs), kwh_delivered=sum(x["kwh_delivered"] for x in xs),
                         homes=sum(x["homes"] for x in xs), hours=sum(x["hours"] for x in xs),
                         plan_hours=sum(x["plan_hours"] for x in xs), over=max(x["over"] for x in xs), exc=dict(exc),
                         at_cap=sum(x["at_cap"] for x in xs), stops=dict(stops),
                         cap_left_cny=sum(x["cap_left_cny"] for x in xs), repairs=sum(x["repairs"] for x in xs))
    return out


def main(argv):
    k, gate, reps = 1, None, None
    for flag in ("--k", "--gate", "--reps"):
        if flag in argv:
            i = argv.index(flag)
            value, argv = argv[i+1], argv[:i]+argv[i+2:]
            if flag == "--k":
                k = int(value)
            elif flag == "--gate":
                gate = float(value)
            else:
                reps = value if value == "registered" else [int(x) for x in value.split(",")]
    plan_rows = read_rows(argv[0])
    given = [(path, read_rows(path)) for path in argv[1:]]         # read_rows: [] for a missing file
    rows = [r for _, rs in given for r in rs]
    records, problems = readout(plan_rows, rows, k, reps)
    problems = [f"{path}: no rows (a missing or empty file)" for path, rs in [(argv[0], plan_rows), *given]
                if not rs] + problems
    print(f"{'case':34} {'rule':16} rep  r_S    r_C    settled  plan_set committed unspent kWh_del homes hours/plan")
    for x in sorted(records, key=lambda x: (x["rule"], x["feeder"], x["rep"])):
        f = lambda v: "  n/a" if v is None else f"{v:.3f}"
        print(f"{x['feeder'][9:]:34} {x['rule']:16} {x['rep']:3} {f(x['r_S']):6} {f(x['r_C']):6} {x['settled']:8.1f} "
              f"{x['plan_settled']:8.1f} {x['committed']:9.1f} {x['unspent']:7.1f} {x['kwh_delivered']:7.1f} "
              f"{x['homes']:5} {x['hours']}/{x['plan_hours']}")
    ok = bool(records)
    for rule, s in summary(records).items():
        r, c = s["r_S"], s["r_C"]
        print(f"\n{rule}: {s['days']} days (reps {s['reps']}); r_S median {r['median']:.3f}, quartiles {r['q1']:.3f}-"
              f"{r['q3']:.3f}, min {r['min']:.3f}, below {TARGET}: {r['below']:.1%} of {r['n']}; r_C median "
              f"{c['median']:.3f}, min {c['min']:.3f}")
        print(f"  per-case means of r_S (over reps): median {s['case_median']:.3f}; "
              + ", ".join(f"{n[9:]} {v:.3f}" for n, v in s["case_means"].items()))
        print(f"  settled {s['settled']:.1f} of the plan's {s['plan_settled']:.1f} CNY, committed "
              f"{s['committed']:.1f}, unspent {s['unspent']:.1f}; kWh {s['kwh']:.1f} ordered, {s['kwh_delivered']:.1f} "
              f"delivered; homes {s['homes']}, order hours {s['hours']} of {s['plan_hours']} plan hours; largest hour "
              f"over its target {s['over']:.3g} CNY" + (f"; EXC MILPs {s['exc']}" if rule == "EXC" else ""))
        print(f"  plan hours by stop (what kept the order from one more participant): {s['stops']}; cap-bound "
              f"(\"cap\": offers within the CNY left, none within the power cap left) {s['stops'].get('cap', 0)} of "
              f"{s['plan_hours']}, {s['cap_left_cny']:.1f} CNY left in them; order hours within {CAP_TOL_KW*1e3:.0f} W "
              f"of the cap {s['at_cap']} of {s['hours']}" + (f"; repairs {s['repairs']}" if gated(rule) else ""))
        if s["zero"]:
            print("  the proposed day settled 0 CNY (left out of the ratios):", ", ".join(s["zero"]))
        if not r["n"]:
            problems.append(f"{rule}: no r_S (every proposed day settled 0 CNY)")
        if gate is not None:
            passed = r["n"] > 0 and r["median"] >= gate
            why = ("" if gated(rule) else " (reported, not gated: EXC buys the most power first, D22)"
                   if rule == "EXC" else " (reported, not gated: the labelled spend comparison, not the registered "
                                         "fill)")
            print(f"  gate: median r_S {r['median']:.3f} {'>=' if passed else '<'} {gate}{why}")
            ok = ok and (passed or not gated(rule))
    if gate is not None and not any(gated(x["rule"]) for x in records):
        problems.append(f"--gate {gate}: no RAND-H or RAND-F row of the registered fill {REGISTERED_FILL!r} to gate")
    if gate is not None:                        # each gated rule in the rows (on any fill) needs registered-fill rows
        for rule in sorted({x["rule"].split(" ")[0] for x in records} & set(GATED)):
            if not any(x["rule"] == rule for x in records):
                problems.append(f"--gate {gate}: {rule} has no row of the registered fill {REGISTERED_FILL!r} (only "
                                f"{', '.join(sorted({x['rule'] for x in records if x['rule'].startswith(rule)}))})")
    for p in problems:
        print("PROBLEM", p)
    ok = ok and not problems
    print("BASELINE CHECK PASSED" if ok else "BASELINE CHECK FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
