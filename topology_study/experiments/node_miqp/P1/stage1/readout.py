"""Seed 81 P1.3 readout. Run after G1 with topology_study on PYTHONPATH.

python -B readout.py OUTPUT_DIR

The day records describe the purchases. All reported accuracy and certificate
comparisons use the final DUAL tree, including the full check on reused trees.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean, stdev

import numpy as np

import ptid

sys.path.insert(0, str(Path(ptid.__file__).resolve().parents[1] /
                       "experiments/node_miqp/diagnostics"))
import wgt_readout as ro
from ptid.method.sets import canonical


REPS = {"RAND-H": 5, "EXC": 1, "RAND-F": 2}
TWINS = {"M1": "A1", "M2s": "A2s2", "M2p": "A2p", "M0": "N0"}
LAYOUTS = tuple(TWINS.values()) + tuple(TWINS)
REUSED = {"M2p_1", "M1_0", "M2p_0", "M2s_0", "A2p_0"}
BOOT_N, BOOT_SEED = 20000, 813
STOPS = ("target", "cap", "homes", "band", "transformer", "no offer", "budget", "open")
ACC = ("kept", "n", "right", "rb", "nb", "cab", "cabs", "false", "f1", "exact",
       "certified", "found", "wrong", "full_wrong")
ECON = ("settled", "committed", "kwh_delivered", "hours", "homes", "unique",
        "up", "down", "plan_hours", "plan_total", "unspent")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def div(x, y):
    return x / y if y else None


def distribution(seq):
    xs = [x for x in seq if x is not None]
    d = dict(n=len(xs), missing=len(seq)-len(xs))
    if not xs:
        return d
    q = np.percentile(xs, [0, 25, 50, 75, 100])
    d.update(zip(("min", "q1", "median", "q3", "max"), map(float, q)))
    return dict(d, mean=mean(xs), sd=stdev(xs) if len(xs) > 1 else None,
                below_095=sum(x < .95 for x in xs), fraction_below_095=mean(x < .95 for x in xs))


def sign_test(diff):
    pos, neg = sum(1 for x in diff if x > 1e-10), sum(1 for x in diff if x < -1e-10)
    n = pos + neg
    tail = sum(math.comb(n, k) for k in range(min(pos, neg)+1))
    return dict(better=pos, worse=neg, tied=len(diff)-n,
                p=min(1., 2*tail/(2**n)) if n else 1.)


def read_rows(path):
    return [json.loads(x) for x in path.read_text(encoding="utf-8").splitlines() if x.strip()]


def metadata(name):
    a, b, pool, layout, draw, size, seed = name.split("_")
    require((a, b, pool, seed) == ("main", "edp", "dev", "s81") and
            layout in LAYOUTS and draw in ("0", "1") and size.startswith("n"), name)
    return dict(layout=layout, group="M" if layout in TWINS else "A",
                cluster=TWINS.get(layout, layout)+"_"+draw, short=layout+"_"+draw)


def solver(rec):
    # Keep node counts directly comparable with P1.2M. Also include the tree MIQPs
    # in the all-proved restriction, excluding auxiliary local/bound calculations.
    solves = {"topology": [], "certificate": []}
    for phase, logs in rec["solve_log"].items():
        part = "certificate" if phase == "certificate" else "topology"
        solves[part].extend(x for x in logs if x["kind"] in ("node", "tree"))
    require(solves["topology"] and rec["node_h"], "missing DUAL solve log")
    out = {}
    for part, logs in solves.items():
        for kind in ("node", "tree"):
            xs = [x for x in logs if x["kind"] == kind]
            gaps = [x.get("gap") for x in xs if x["status"] != 2]
            out[part+"_"+kind] = dict(proved=len(xs)-len(gaps), stopped=len(gaps), gaps_h=gaps)
    return out


def accuracy(name, rec):
    m = ro.measures(name, rec["trees"]["D"])
    got = set(m.pop("meters"))
    truth = set(canonical(ro.case(name).truth()[0]))
    m["f1"] = div(2*len(got & truth), len(got)+len(truth)) if got or truth else 1.
    m["exact"] = int(got == truth)
    source = rec["cert_source"]["D"]
    if source["logged"]:
        cert = dict(rec["logged_certs"], **source["full"])
    else:
        cert = rec["outcomes"]["D"][1]
    require(cert["full_wrong"] == len(cert["full"]), f"{name}: incomplete full check")
    m.update({k: cert[k] for k in ("certified", "found", "wrong", "full_wrong")})
    return dict(m, wrong_lines=cert["full"], cert_reused=source["logged"])


def day_record(r, rec, rule, rep):
    name = r["feeder"]
    s = r["splits"]["1"]
    day, = s["days"]
    hourly = day["hourly"]
    orders = [(j, u) for h in hourly for j, u in (h.get("order") or {}).items()]
    base = [h["baseline"] for h in hourly if "baseline" in h]
    targets = day["targets"].get("baseline", {})
    if rule != "PROP":
        b = s["baseline"]
        require((b["rule"], b["rep"], b["basis"]) == (rule, rep, "settled"), name)
        require(len(base) == targets["plan_hours"], f"{name}: missing planned hours")
    require(len(hourly) == 24 and len(orders) == day["homes"], f"{name}: incomplete orders")
    return dict(feeder=name, rule=rule, rep=rep, **metadata(name), **accuracy(name, rec),
                solver=solver(rec), settled=day["settled"], committed=day["cost"],
                kwh_delivered=day["kwh_delivered"], hours=day["hours"], homes=day["homes"],
                unique=len(set(j for j, u in orders)), up=sum(u > 0 for j, u in orders),
                down=sum(u < 0 for j, u in orders), stop=dict(Counter(h["stop"] for h in base)),
                exc_status=dict(Counter(code for h in base for code in h.get("status", []))),
                plan_hours=targets.get("plan_hours", day["hours"]),
                plan_total=targets.get("plan_total", day["settled"]), unspent=targets.get("unspent", 0.),
                path=rec["why"]["D"]["path"])


def load(root):
    plan = read_rows(root/"plan.jsonl")
    ends = json.loads((root/"prop_end.json").read_text(encoding="utf-8"))
    require(len(plan) == len(ends) == 16 and set(ends) == {r["feeder"] for r in plan}, "PROP cases")
    meta = {n: metadata(n) for n in ends}
    require(len({m["short"] for m in meta.values()}) == 16, "duplicate layout/draw")
    prop = {r["feeder"]: day_record(r, ends[r["feeder"]], "PROP", 1) for r in plan}
    jobs = defaultdict(lambda: defaultdict(list))
    reused, old_wrong = {}, {}
    for path in sorted((root/"jobs").glob("*/day.jsonl")):
        r, = read_rows(path)
        s, name = r["splits"]["1"]["baseline"], r["feeder"]
        rule, rep = s["rule"], s["rep"]
        require(rule in REPS and name in prop, str(path))
        end = json.loads(path.with_name("end.json").read_text(encoding="utf-8"))
        require(set(end) == {name}, f"wrong DUAL end: {path}")
        x = day_record(r, end[name], rule, rep)
        for ratio, key in (("r_S", "settled"), ("r_C", "committed"), ("r_E", "kwh_delivered")):
            x[ratio] = div(x[key], prop[name][key])
        jobs[rule][name].append(x)
        if rep == 1 and x["short"] in REUSED:
            reused[path.parent.name] = hashlib.md5(path.read_bytes()).hexdigest()
        lines = path.with_name("wrong.log").read_text(encoding="utf-8").splitlines()
        hits = [line.strip() for line in lines if line.strip().startswith("WRONG:")]
        if hits:
            old_wrong[path.parent.name] = hits
    for rule, count in REPS.items():
        for name in prop:
            require(sorted(x["rep"] for x in jobs[rule][name]) == list(range(1, count+1)),
                    f"missing or repeated {rule} for {name}")
    require(len(reused) == 15, "expected 15 reused days")
    return prop, jobs, reused, old_wrong


def solver_counts(xs):
    by = {}
    for key in ("topology_node", "topology_tree", "certificate_node", "certificate_tree"):
        logs = [x["solver"][key] for x in xs]
        gaps = [g for log in logs for g in log["gaps_h"]]
        known = [g for g in gaps if g is not None]
        by[key] = dict(proved=sum(log["proved"] for log in logs), stopped=len(gaps),
                       largest_gap_h=max(known, default=None), unknown_gaps=len(gaps)-len(known),
                       gap_ge_m=sum(g >= ro.M for g in known))
    return by


def pooled(rows, fields):
    return {k: sum(mean(x[k] for x in xs) for xs in rows) for k in fields}


def acc_table(rows):
    t = pooled(rows, ACC)
    t.update(mast=div(t["kept"], t["n"]), paths=div(t["right"], t["n"]),
             behind=div(t["rb"], t["nb"]), mean_f1=div(t.pop("f1"), len(rows)))
    return t


def economics(rows, ref):
    totals = pooled(rows, ECON)
    totals.update(per_hour=div(totals["homes"], totals["hours"]))
    days = [x for xs in rows for x in xs]
    stops, statuses = Counter(), Counter()
    for x in days:
        stops.update(x["stop"])
        statuses.update(x["exc_status"])
    out = dict(totals=totals, plan_stops_raw=dict(stops), exc_status=dict(statuses))
    if ref:
        for k, field in (("r_S", "settled"), ("r_C", "committed"), ("r_E", "kwh_delivered")):
            out[k] = distribution([x[k] for x in days])
            out[k]["aggregate"] = div(totals[field], ref["totals"][field])
    return out


def proved(x, include_certs=False):
    return all(not v["stopped"] for k, v in x["solver"].items()
               if include_certs or k.startswith("topology"))


def paired(prop, jobs, names):
    """Case-weighted paired effects and meter-weighted pooled percentages."""
    p, b = [[prop[n]] for n in names], [jobs[n] for n in names]
    a, z = acc_table(p), acc_table(b)
    out = dict(cases=len(names), names=names, PROP=a, baseline=z)
    if not names:
        return out
    pairs = defaultdict(list)
    diffs = []
    for n in names:
        x = prop[n]
        d = x["kept"]-mean(y["kept"] for y in jobs[n])
        diffs.append(d)
        pairs[x["cluster"]].append([d, 100*d/x["n"], x["n"], 1])
    # Sample the full twin pair together. For a sensitivity containing just one
    # member of a pair the cluster contributes only that retained member.
    v = np.array([np.sum(pair, axis=0) for pair in pairs.values()], dtype=float)
    rng = np.random.default_rng(BOOT_SEED)
    ns = len(v)
    sample = v[rng.integers(ns, size=(BOOT_N, ns))].sum(axis=1)
    estimates = np.column_stack((sample[:, 0]/sample[:, 3], sample[:, 1]/sample[:, 3],
                                 100*sample[:, 0]/sample[:, 2]))
    ci = np.percentile(estimates, (2.5, 97.5), axis=0).T
    point = [mean(diffs), v[:, 1].sum()/len(names), 100*sum(diffs)/a["n"]]
    out["effects"] = {k: dict(delta=float(point[i]), ci95=ci[i].tolist() if ns > 1 else None)
                      for i, k in enumerate(("meters", "case_pp", "pooled_pp"))}
    out.update(case_sign=sign_test(diffs), clusters=ns, cluster_sign=sign_test(v[:, 0]/v[:, 3]))
    return out


def summarize(prop, by_rule, names):
    out = dict(cases=len(names), PROP=economics([[prop[n]] for n in names], None),
               prop_solver=solver_counts([prop[n] for n in names]), rules={})
    for rule in REPS:
        rows = by_rule[rule]
        days = [x for n in names for x in rows[n]]
        matched = [n for n in names if prop[n]["settled"] > 0 and mean(x["r_S"] for x in rows[n]) >= .95]
        optimal = [n for n in names if all(proved(x) for x in [prop[n], *rows[n]])]
        strict = [n for n in names if all(proved(x, True) for x in [prop[n], *rows[n]])]
        affected = [dict(name=n, rep=x["rep"], difference=prop[n]["kept"]-x["kept"])
                    for n in names for x in rows[n] if not (proved(prop[n]) and proved(x))
                    and any(prop[n][k] != x[k] for k in ACC)]
        out["rules"][rule] = dict(economics=economics([rows[n] for n in names], out["PROP"]),
                                  solver=solver_counts(days), stopped_differences=affected,
                                  full=paired(prop, rows, names), matched=paired(prop, rows, matched),
                                  proved=paired(prop, rows, optimal), proved_incl_certs=paired(prop, rows, strict))
    return out


def fmt(value, digits=2):
    return "–" if value is None else f"{value:.{digits}f}".rstrip("0").rstrip(".") or "0"


def pct(x):
    return "–" if x is None else f"{x*100:.2f}%"


def effect(x):
    iv = x["ci95"]
    return fmt(x["delta"], 3) + (f" [{fmt(iv[0], 3)}, {fmt(iv[1], 3)}]" if iv else "")


def signs(x):
    return f"{x['better']}/{x['worse']}/{x['tied']} (p={x['p']:.4g})"


def table(lines, title, headers, rows):
    lines.extend(["", title, "", "| " + " | ".join(headers) + " |",
                  "|" + "---|"*len(headers)])
    for row in rows:
        require(len(row) == len(headers), f"bad table width: {title}")
        lines.append("| " + " | ".join(map(str, row)) + " |")


def comparison_lines(lines, group, g):
    lines.append(f"\n## {group} ({g['cases']} cases)")
    effects, detail, log = [], [], []
    for rule, comp in g["rules"].items():
        for subset in ("full", "matched", "proved", "proved_incl_certs"):
            pair = comp[subset]
            if not pair["cases"]:
                effects.append([rule, subset, "0"]+["–"]*7)
                continue
            p, b = pair["PROP"], pair["baseline"]
            eff = pair["effects"]
            effects.append([rule, subset, pair["cases"], pct(p["mast"]), pct(b["mast"]),
                            effect(eff["meters"]), effect(eff["pooled_pp"]), effect(eff["case_pp"]),
                            signs(pair["case_sign"]), signs(pair["cluster_sign"])])
            def both(key, fun=fmt):
                return fun(p[key])+" / "+fun(b[key])
            detail.append([rule, subset, both("paths", pct), both("behind", pct),
                           both("cab")+f" of {p['cabs']}", both("false"), both("mean_f1", pct),
                           both("exact"), both("certified"), both("found"),
                           both("wrong"), both("full_wrong")])
        for item in comp["stopped_differences"]:
            log.append(f"{rule} {ro.short(item['name'])} rep {item['rep']} "
                       f"({item['difference']:+d} meters)")
    table(lines, "### Paired MAST effects", ["Rule", "Subset", "n", "PROP", "Baseline",
          "Mean Δ meters [95%]", "Pooled Δ pp [95%]", "Case Δ pp [95%]", "Case +/−/=",
          "Cluster +/−/="], effects)
    table(lines, "### Other metrics, PROP / baseline",
          ["Rule", "Subset", "Paths", "Behind", "Cabinets", "Extra", "F1", "Exact",
           "Certified", "Found", "Wrong in row", "Full wrong"], detail)
    days, stats, stops, solves = [], [], [], []
    for label in ["PROP", *REPS]:
        obj = g["rules"].get(label)
        econ = obj["economics"] if obj else g["PROP"]
        ss = obj["solver"] if obj else g["prop_solver"]
        for kind, summary in ss.items():
            if summary["proved"] + summary["stopped"]:
                solves.append([label, kind, summary["proved"], summary["stopped"],
                               fmt(summary["largest_gap_h"], 4), summary["gap_ge_m"], summary["unknown_gaps"]])
        t = econ["totals"]
        days.append([label, *[fmt(t[k]) for k in
                     ("plan_total", "settled", "committed", "unspent", "kwh_delivered", "hours",
                      "homes", "per_hour", "unique", "up", "down")]])
        if not obj:
            continue
        for key in ("r_S", "r_C", "r_E"):
            x = econ[key]
            stats.append([label, key, x["n"], *[fmt(x.get(k), 4) for k in
                          ("min", "q1", "median", "q3", "max", "aggregate")],
                          pct(x.get("fraction_below_095"))])
        ss = econ["plan_stops_raw"]
        stops.append([label, sum(ss.values()), *[ss.get(k, 0) for k in STOPS],
                      sum(v for k, v in ss.items() if k not in STOPS)])
    table(lines, "### DUAL solver status, all repetitions",
          ["Rule", "MIQP", "Proved", "Stopped", "Max stopped gap (H)", "≥4.6 H", "Unknown gap"], solves)
    lines += ["", "Accuracy differences involving a stopped topology solve, with PROP minus baseline meters. "
              "The differences may also reflect the policies themselves.",
              "", ", ".join(log) or "None."]
    table(lines, "### Procurement totals, repetitions averaged per case",
          ["Rule", "Plan CNY", "Settled CNY", "Committed CNY", "Unspent CNY", "Delivered kWh",
           "Hours", "Participant-hours", "Per hour", "Distinct per case, summed", "Up", "Down"], days)
    table(lines, "### Ratios to PROP, distribution over all case-repetitions",
          ["Rule", "Ratio", "n", "Min", "Q1", "Median", "Q3", "Max", "Aggregate", "<0.95"], stats)
    table(lines, "### Plan hours by stop reason, all repetitions",
          ["Rule", "Total", *STOPS, "Other"], stops)
    lines += ["", "EXC purchase solver statuses across both stages of its objective — " +
              str(g["rules"]["EXC"]["economics"]["exc_status"])]


def write_report(root, result):
    lines = ["# P1.3 stage 1 · seed 81 · 5 + 1",
             "", "16 development cases, 128 baseline days and 128 DUAL endings. "
             "RAND-H (five repetitions) and EXC (one) use PROP’s planned hours and settled amounts. "
             "RAND-F (two) also shuffles timing. Its timing contrast is limited by the number of occupied hours.",
             "", "Positive effects favor PROP. MAST, path and behind-cabinet percentages pool meters. "
             "Other counts sum within-case repetition means. All comparisons use the DUAL D tree. "
             "The restricted row count and the full wrong-certificate count are shown separately.",
             "", "Full uses every case. Matched keeps mean settled ratio ≥0.95 for that rule. "
             "Proved requires all DUAL topology node and tree MIQPs proved for PROP and every repetition. "
             "Proved_incl_certs also requires the recorded DUAL certificate MIQPs proved.",
             "", "Effects are PROP minus baseline after averaging repetitions by case. "
             "Intervals are paired percentile bootstrap intervals over layout/draw clusters "
             f"({BOOT_N:,} resamples, seed {BOOT_SEED}). A and M twins stay together. "
             "The sign tests are exact and two-sided on nonzero differences in meters kept, "
             "using cluster means for the pooled test. Ties have p=1 when all pairs tie. "
             "Seed 81 has eight twin clusters and four physical layouts, with shared hourly noise within "
             "meter counts. Inference is exploratory.",
             "", "Plan CNY is PROP’s settled expenditure, actual settlement follows delivery. "
             "r_S, r_C and r_E divide settled CNY, committed CNY and delivered kWh by PROP’s. "
             "Zero denominators are omitted from distributions. Aggregate ratios use summed case means. "
             "Per-hour participation counts meter orders per order hour. Up and down count signed orders."]
    for group, summary in result["groups"].items():
        comparison_lines(lines, group, summary)
    layouts, reps, errors = [], [], []
    for layout, values in result["layouts"].items():
        for rule, pair in values.items():
            p, b = pair["PROP"], pair["baseline"]
            layouts.append([layout, rule, pair["cases"], pct(p["mast"]), pct(b["mast"]),
                            fmt(p["kept"]-b["kept"]), fmt(p["cab"]), fmt(b["cab"]),
                            fmt(p["false"]), fmt(b["false"])])
    table(lines, "## Full sample by layout",
          ["Layout", "Rule", "n", "PROP", "Baseline", "Net meters", "PROP cab.", "Base cab.",
           "PROP extra", "Base extra"], layouts)
    for name, case in result["cases"].items():
        for rule in REPS:
            a = case["repetition_stats"][rule]
            reps.append([ro.short(name), rule, case["PROP"]["kept"], fmt(a["kept"]["mean"]),
                         fmt(a["kept"]["sd"]), fmt(a["mast_pp"]["sd"]),
                         fmt(a["r_S"].get("mean"), 4), fmt(a["r_S"].get("sd"), 4)])
        for x in [case["PROP"], *[r for rule in REPS for r in case[rule]]]:
            if x["full_wrong"] or x["wrong"]:
                errors.append([ro.short(name), x["rule"], x["rep"], x["wrong"], x["full_wrong"],
                               json.dumps(x["wrong_lines"], ensure_ascii=False)])
    table(lines, "## Repetition variability by case (sample SD)",
          ["Case", "Rule", "PROP kept", "Mean kept", "SD kept", "SD pp", "Mean r_S", "SD r_S"], reps)
    if errors:
        table(lines, "## Final wrong certificates",
              ["Case", "Rule", "Rep", "Row", "Full", "Full check details"], errors)
    else:
        lines += ["", "## Final wrong certificates", "", "None in either count."]
    lines += ["", "The separate wrong.log checks cover start and intermediate day trees. "
              "REPORT.json preserves their findings separately from the final counts.",
              "", "The 15 reused day-file checksums and all case-repetition records are in REPORT.json."]
    (root/"REPORT.md").write_text("\n".join(lines)+"\n", encoding="utf-8")
    (root/"REPORT.json").write_text(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False,
        default=lambda x: x.item())+"\n", encoding="utf-8")


def main(root):
    prop, jobs, reused, old_wrong = load(root)
    result = dict(seed=81, reps=REPS, bootstrap=dict(resamples=BOOT_N, seed=BOOT_SEED),
                  reused_md5=reused, intermediate_wrong_log=old_wrong, groups={}, layouts={}, cases={})
    for group in ("A", "M", "A + M"):
        names = [n for n in sorted(prop) if prop[n]["group"] == group or group == "A + M"]
        result["groups"][group] = summarize(prop, jobs, names)
    for layout in LAYOUTS:
        names = [n for n in sorted(prop) if prop[n]["layout"] == layout]
        result["layouts"][layout] = {r: paired(prop, jobs[r], names) for r in REPS}
    for n in sorted(prop):
        stats = {}
        for rule in REPS:
            xs = jobs[rule][n]
            stats[rule] = dict(kept=distribution([x["kept"] for x in xs]),
                               mast_pp=distribution([100*x["kept"]/x["n"] for x in xs]),
                               r_S=distribution([x["r_S"] for x in xs]))
        result["cases"][n] = dict(PROP=prop[n], repetition_stats=stats,
                                  **{r: jobs[r][n] for r in REPS})
    write_report(root, result)
    print(f"Stage 1 readout written to {root} (16 cases, 128 baseline days)")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
