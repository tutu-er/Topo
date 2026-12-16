"""Turn the audited numerical records into compact, inspectable results."""
import argparse
from collections import Counter
import csv
from fractions import Fraction
import json
import math
from pathlib import Path
from statistics import median

from scipy.special import ndtr, ndtri

from .algebra import G, require, symmetric_value
from .records import BUDGETS, CHANNELS, POLICIES, REPLAYS, read


def write_csv(path, rows):
    with path.open("w", encoding="utf8", newline="") as file:
        writer = csv.DictWriter(file, rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def brief(values):
    x = list(values)
    return [min(x), median(x), max(x)]


def tests(u):
    return dict(histories=len(u), replays=sum(r["n"] for r in u),
                right=sum(r["right"] for r in u), wrong=sum(r["wrong"] for r in u),
                abstain=sum(r["abstain"] for r in u))


def ideal_accuracy(den, H, tau=4.6):
    """Bounds under the ideal Gaussian model. Failure includes an open verdict."""
    x = 48*G()*float(den)
    hi = float(ndtr(math.sqrt(x/2)))
    lo = max(0., 1-(H-1)*ndtr((tau-x)/math.sqrt(2*x))) if x else 0.
    z = ndtri(1-.05/(H-1))
    return dict(value=float(den), total_D=x, best_possible_correct=hi,
                guaranteed_correct=lo, need_K95=math.ceil(60*2*ndtri(.95)**2/x) if x else None,
                sufficient_K95=math.ceil(30*(z+math.sqrt(z*z+2*tau))**2/x) if x else None)


def extract(root, out):
    out.mkdir(exist_ok=True, parents=True)
    audit = read(root/"audit.json")
    names = read(root/"local/status.json")["completed"]
    require(names == [x["case"] for x in audit["cases"]] and len(names) == 24, "Audit incomplete")
    records, full, levels, plans, replays, traces, cases, qcqp = [], [], [], [], [], [], [], []
    for name in names:
        row, f, bench = [read(root/d/(name+".json.gz")) for d in ("local", "full", "benchmark")]
        data = row["model"]
        kind = name.split("-")[0]
        states = data["screen"]["controls"]
        truth = row["truth"]
        cases.append(dict(case=name, family=kind, d=data["d"], homes=data["n"],
                          active=len(data["devices"]), lead=data["lead"], truth=truth["mask"],
                          binary=truth["in_binary"], covered=truth["in_family"],
                          parameter_in_own_set=truth["impedance"], cap=data["cap"],
                          margin=data["cap"]-truth["score"], allowance=data["allowance"], beta=data["beta"],
                          candidates=data["candidates"], pairs=data["pairs"], actions=data["offers"],
                          rows=bench["rows"], columns=bench["columns"],
                          build_ms=bench["build_s"]*1000, reduced_build_ms=bench["reduced_s"]*1000,
                          states=len(states), box_margin=min(x["margin"] for x in states),
                          min_box_pu=min(x["vmin"] for x in states), max_box_pu=max(x["vmax"] for x in states),
                          min_ac_pu=min(x["min_pu"] for x in row["ac"]),
                          max_ac_pu=max(x["max_pu"] for x in row["ac"]),
                          max_ac_kva=max(x["ac_kva_pu"]*200 for x in row["ac"]),
                          min_floor_slack=min(pt["slack"] for r in data["trees"].values()
                                              for pt in r["points"]), extremal=len(f["witnesses"]),
                          ext_slack=f["smallest_slack"], blind_edges=len(f.get("blind", [])),
                          admits_plan="actual_plans" in f))
        for p in f.get("actual_plans", []):
            full.append(dict(case=name, slots=p["slots"], cost=p["cost"], fraction=p["fraction"],
                             distinct=p["distinct"], positive=p["positive"], **ideal_accuracy(p["normalized"], 4083)))
        for x in row["checks"]:
            qcqp.append(dict(case=name, **{k: x[k] for k in ("role", "policy", "pair", "projected",
                                                            "lo", "hi", "repair", "status")}))
        for p, s in zip(row["solutions"], bench["results"]):
            u, v, a, c = p["robust"], s["exchange"], p["reference"], s["conic"]
            b, k = p["b"]/10, p["k"]
            key = dict(case=name, family=kind, cash=b, meters=k)
            x, y = (1000*median(t) for t in zip(*s["times"]))
            records.append(dict(**key, lower=u["lower"], upper=u["upper"], gap=u["gap"],
                                iterations=u["iterations"], full_ms=x, reduced_ms=y, speedup=x/y,
                                orbit_lo=v["lower"], orbit_hi=v["upper"], orbit_gap=v["gap"],
                                orbit_steps=v["iterations"], reference=a["value"], ref_status=a["status"],
                                ref_diff=abs(a["value"]-u["lower"]), ref_feas=a["infeasibility"],
                                ref_shortfall=a["shortfall"], dual=c["value"], dual_lo=c["lower"],
                                dual_hi=c["upper"], dual_gap=c["gap"], dual_status=c["status"]))
            for j, z in enumerate((u, v)):
                for step in z["trace"]:
                    traces.append(dict(**key, reduced=j, it=step["it"], rows=step["rows"],
                                       lower=step["lower"], upper=step["upper"], gap=step["gap"]))
            for policy, q in p["plans"].items():
                plans.append(dict(**key, policy=policy, continuous=q["value"], count=q["rounded"],
                                  exact=q["exact"], paid=q["money"], used=q["reads"], idle=q["idle"]))
        for q in row["replay"]:
            replays.append(dict(case=name, covered=truth["in_family"], family=kind,
                                cash=q["b"]/10, meters=q["k"], K=q["samples"], tau=q["tau"],
                                policy=q["policy"], right=q["right"], wrong=q["wrong"], abstain=q["abstain"],
                                n=q["n"], D=q["distance"], zero_pairs=q["zero_pairs"], bound=q["ideal_lower"]))
    for fam in ("small", "n6"):
        for b in BUDGETS:
            for k in CHANNELS:
                for policy in POLICIES:
                    v = [r for r in plans if (r["family"], r["cash"], r["meters"], r["policy"]) ==
                         (fam, b/10, k, policy)]
                    levels.append(dict(family=fam, cash=b/10, meters=k, policy=policy, n=len(v),
                                       value=median(r["continuous"] for r in v), count=median(r["count"] for r in v),
                                       zero=sum(r["count"] == 0 for r in v)))
    group = []
    for fam in ("small", "n6"):
        for b, k in REPLAYS:
            for K in (60, 1, 600):
                for tau in (4.6, 0.):
                    for p in POLICIES:
                        v = [r for r in replays if (r["family"], r["cash"], r["meters"], r["K"],
                             r["tau"], r["policy"]) == (fam, b/10, k, K, tau, p)]
                        covered = tests([r for r in v if r["covered"]])
                        other = [r for r in v if not r["covered"]]
                        group.append(dict(family=fam, cash=b/10, meters=k, K=K, tau=tau, policy=p, **covered,
                                          outside=sum(r["n"] for r in other),
                                          false_declarations=sum(r["n"]-r["abstain"] for r in other)))
    out_rows = dict(cases=cases, certificates=records, plans=plans, grouped=group, policies=levels,
                    sharp=full, qcqp=qcqp, steps=traces, decisions=replays)
    for key, values in out_rows.items():
        write_csv(out/(key+".csv"), values)
    stats = {}
    for tag in ("small", "n6", "all"):
        rec = [x for x in records if tag in ("all", x["family"])]
        sample = [x for x in cases if tag in ("all", x["family"])]
        stats[tag] = dict(histories=len(sample), settings=len(rec), states=sum(x["states"] for x in sample),
                          candidates=sum(x["candidates"] for x in sample), offers=sum(x["actions"] for x in sample),
                          covered=sum(x["covered"] for x in sample), binary=sum(x["binary"] for x in sample),
                          estimated=sum(x["parameter_in_own_set"] for x in sample),
                          all_group_checks=sum(x["extremal"] for x in sample),
                          status=dict(Counter(x["ref_status"] for x in rec)),
                          dual_status=dict(Counter(x["dual_status"] for x in rec)),
                          **{k: brief(x[k] for x in rec) for k in
                             ["iterations", "orbit_steps", "full_ms", "reduced_ms", "speedup", "gap", "orbit_gap",
                              "ref_diff", "ref_shortfall", "ref_feas", "dual_gap"]},
                          **{k: brief(x[k] for x in sample) for k in
                             ["rows", "pairs", "columns", "actions", "build_ms", "reduced_build_ms",
                              "min_floor_slack", "ext_slack", "box_margin", "min_box_pu", "max_box_pu",
                              "min_ac_pu", "max_ac_pu", "max_ac_kva"]})
    one = [x for x in cases if x["family"] == "n6" and x["admits_plan"]]
    stats["universal"] = dict(available=len(one), physical=[z["case"] for z in one],
                              positivity=ideal_accuracy(Fraction(25, 1236), 4083),
                              dual_meter=ideal_accuracy(Fraction(191, 6912), 4083),
                              relaxed=[dict(b=b/10, k=k, **ideal_accuracy(symmetric_value(12, b, k)[0], 4083))
                                       for b in BUDGETS for k in CHANNELS])
    jobs = read(root/"perspective.json.gz")["jobs"]
    stats["qcqp"] = dict(tested=len(qcqp), widest=max(z["hi"]-z["lo"] for z in qcqp),
                         statuses=dict(Counter(x["status"] for x in qcqp)),
                         perspective_jobs=len(jobs), perspective_gap=max(x["full"]["gap"] for x in jobs))
    stress = [dict(name=z["name"], projected=z["projection"]["lower"], actual=z["full"]["lower"],
                   upper=z["full"]["upper"], KL=z["low_KL"], lo=z["trunk"]["lo_mohm"],
                   hi=z["trunk"]["hi_mohm"], inside=z["truth"]["truth_in_set"])
              for z in jobs if "trunk" in z]
    write_csv(out/"control.csv", stress)
    stats["audit"] = {k: audit[k] for k in ("traces", "decisions", "raw_max", "full_cases")}
    (out/"summary.json").write_text(json.dumps(stats, indent=2, allow_nan=False)+"\n",
                                    encoding="utf8", newline="\n")
    print("Rows", {k: len(v) for k, v in out_rows.items()})


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root", type=Path)
    ap.add_argument("out", type=Path)
    options = ap.parse_args()
    extract(options.root, options.out)
