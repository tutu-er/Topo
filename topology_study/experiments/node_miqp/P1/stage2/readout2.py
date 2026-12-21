"""P1.3 stage 2. Run after G1, from topology_study with PYTHONPATH=$PWD.

python -B readout2.py OUTPUT_DIR --first /home/ubuntu/runs/P13S81

Uses the original readout.py next to this script. STAGE2 covers seeds 82-86.
REPORT also includes the verified first stage. No file in --first is written.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
from unittest.mock import patch

import readout as ro1
from readout import REPS, div, fmt, pct, require, signs, table

FIRST_HASH = "8c4b558c7a216a7f7a4a97ed59c01863f324125d0491a7b0f5a51c11b563c7fe"
SECOND = (82, 83, 84, 85, 86)
GROUPS = ("A", "M", "A + M")
SIZES = {"A1": 52, "A2s2": 68, "A2p": 74, "N0": 55}


def names_for(seeds):
    return {f"main_edp_dev_{layout}_{draw}_n{SIZES[ro1.TWINS.get(layout, layout)]}_s{seed}"
            for seed in seeds for layout in ro1.LAYOUTS for draw in (0, 1)}


def metadata(name):
    # The stage-1 name parser accepts only s81. Its layout and draw rules
    # still apply. Include the seed in every case label and twin cluster.
    prefix, suffix = name.rsplit("_s", 1)
    seed = int(suffix)
    require(seed in (81, *SECOND), f"unregistered input {name}")
    meta = original_metadata(prefix + "_s81")
    meta["cluster"] += f"_s{seed}"
    meta["short"] += f"_s{seed}"
    return dict(meta, seed=seed)


original_metadata = ro1.metadata


def case_results(prop, jobs, name):
    stats = {}
    for rule in REPS:
        xs = jobs[rule][name]
        stats[rule] = dict(kept=ro1.distribution([x["kept"] for x in xs]),
                           mast_pp=ro1.distribution([100*x["kept"]/x["n"] for x in xs]),
                           r_S=ro1.distribution([x["r_S"] for x in xs]))
    return dict(PROP=prop[name], repetition_stats=stats, **{r: jobs[r][name] for r in REPS})


def load_first(root):
    raw = (root / "REPORT.json").read_bytes()
    require(hashlib.sha256(raw).hexdigest() == FIRST_HASH, "stage-1 report changed")
    old = json.loads(raw)
    prop, jobs, reused, wrong = ro1.load(root)
    require(set(prop) == names_for([81]) and reused == old["reused_md5"] and
            wrong == old["intermediate_wrong_log"], "stage-1 scope or reuse changed")
    # Match all policy records before adding the seed to the in-memory labels.
    for name in prop:
        record = case_results(prop, jobs, name)
        require(json.loads(json.dumps(record, default=lambda x: x.item())) == old["cases"][name],
                f"stage-1 DUAL or procurement changed: {name}")
        prop[name].update(metadata(name))
        for rule in REPS:
            for row in jobs[rule][name]:
                row.update(metadata(name))
    return prop, jobs, reused, wrong


def load_next(root):
    plan = ro1.read_rows(root / "plan.jsonl")
    ends = json.loads((root / "prop_end.json").read_text(encoding="utf-8"))
    require(len(plan) == 80 and set(ends) == {x["feeder"] for x in plan} == names_for(SECOND),
            "expected exactly 80 distinct PROP plans and matching DUAL records for seeds 82-86")
    jobs = {rule: defaultdict(list) for rule in REPS}
    wrong = {}
    # Use the exact day_record implementation with only its s81 parser extended.
    # This is a single-process postprocessor. No generation or solver call occurs.
    with patch.object(ro1, "metadata", metadata):
        prop = {r["feeder"]: ro1.day_record(r, ends[r["feeder"]], "PROP", 1) for r in plan}
        for path in sorted((root / "jobs").glob("*/day.jsonl")):
            row, = ro1.read_rows(path)
            b, name = row["splits"]["1"]["baseline"], row["feeder"]
            rule, rep = b["rule"], b["rep"]
            require(name in prop and rule in REPS and 1 <= rep <= REPS[rule], str(path))
            require(("fill" not in b) if rule == "EXC" else b.get("fill") == "repair", str(path))
            end = json.loads(path.with_name("end.json").read_text(encoding="utf-8"))
            require(set(end) == {name}, f"unexpected DUAL case in {path.parent}")
            rec = ro1.day_record(row, end[name], rule, rep)
            for ratio, field in [("r_S", "settled"), ("r_C", "committed"), ("r_E", "kwh_delivered")]:
                rec[ratio] = div(rec[field], prop[name][field])
            jobs[rule][name].append(rec)
            lines = path.with_name("wrong.log").read_text(encoding="utf-8").splitlines()
            hits = [s.strip() for s in lines if s.strip().startswith("WRONG:")]
            if hits:
                wrong[path.parent.name] = hits
    return prop, jobs, {}, wrong


def combine(first, second):
    p, j, reused, old_wrong = first
    q, k, new_reuse, new_wrong = second
    require(not (set(p) & set(q)) and not new_reuse and not (set(old_wrong) & set(new_wrong)),
            "overlapping stages or unexpected reuse")
    return {**p, **q}, {r: {**j[r], **k[r]} for r in REPS}, reused, {**old_wrong, **new_wrong}


def summarize(sample, seeds):
    prop, jobs, reused, wrong = sample
    require(set(prop) == names_for(seeds), "missing cases or unexpected seeds")
    require(len(reused) == (15 if 81 in seeds else 0), "incorrect reuse count")
    clusters = defaultdict(list)
    for name, row in prop.items():
        require(row["cluster"] == metadata(name)["cluster"], name)
        clusters[row["cluster"]].append(row["group"])
        for rule, count in REPS.items():
            xs = jobs[rule][name]
            require(sorted(x["rep"] for x in xs) == list(range(1, count + 1)),
                    f"missing or repeated {rule} for {name}")
    require(len(clusters) == 8 * len(seeds) and all(sorted(v) == ["A", "M"] for v in clusters.values()),
            "each seed/layout/draw cluster must contain exactly one A and one M case")
    result = dict(seeds=list(seeds), reps=REPS, clusters=len(clusters),
                  baseline_days=len(prop)*sum(REPS.values()), bootstrap=dict(
                      resamples=ro1.BOOT_N, seed=ro1.BOOT_SEED, unit="seed / twin layout / draw"),
                  reused_md5=reused, intermediate_wrong_log=wrong, groups={}, layouts={}, by_seed={}, cases={})
    if 81 in seeds:
        result["stage1_report_sha256"] = FIRST_HASH
    names = sorted(prop)
    for group in GROUPS:
        members = [n for n in names if group == "A + M" or prop[n]["group"] == group]
        result["groups"][group] = ro1.summarize(prop, jobs, members)
    for layout in ro1.LAYOUTS:
        members = [n for n in names if prop[n]["layout"] == layout]
        result["layouts"][layout] = {r: ro1.paired(prop, jobs[r], members) for r in REPS}
    for seed in seeds:
        groups = {}
        for group in GROUPS:
            members = [n for n in names if prop[n]["seed"] == seed
                       and (group == "A + M" or prop[n]["group"] == group)]
            groups[group] = ro1.summarize(prop, jobs, members)
        result["by_seed"][str(seed)] = groups
    for name in names:
        result["cases"][name] = case_results(prop, jobs, name)
    return result


def markdown(result):
    seeds = result["seeds"]
    cases = result["cases"]
    n = len(cases)
    days = result["baseline_days"]
    title = "Stages 1 and 2" if 81 in seeds else "Stage 2"
    lines = [f"# P1.3 · {title} · seeds {seeds[0]}–{seeds[-1]} · 5 + 1",
             "", f"{n} development cases, {days} baseline days and {days} baseline DUAL endings. "
             f"Each case uses five RAND-H days, one EXC day and two RAND-F days. "
             f"PROP bought orders in {result['groups']['A + M']['PROP']['totals']['hours']} of {24*n} hours. "
             "RAND-H and EXC use PROP’s hours and settled spending targets. RAND-F also shuffles the hours.",
             "", "All scores and final certificates refer to the DUAL D tree. Positive differences favor PROP. "
             "Results average repetitions per case first. MAST and path percentages pool meters. "
             "Matched restricts comparisons to mean settled ratios of at least 0.95 for that case and rule. "
             "Proved requires proved DUAL topology MIQPs on both sides across all repetitions. "
             "Proved_incl_certs additionally checks recorded certificate solves.",
             "", f"Paired percentile bootstrap intervals use {ro1.BOOT_N:,} samples with seed {ro1.BOOT_SEED}. "
             f"The {result['clusters']} clusters pair the A and M twins for each seed, layout and draw. "
             "Sign tests are exact and two-sided, omit ties and use mean meter differences for clusters. "
             "The four physical layouts recur. Cases with the same seed and meter count share hourly noise. "
             "Inference is exploratory.",
             "", "r_S, r_C and r_E divide settled spend, committed spend and delivered energy by PROP’s. "
             "Distributions omit zero denominators. Aggregate ratios divide sums of within-case means. "
             "Participant-hours count meter orders. Up and down refer to the sign of an order."]
    with patch.object(ro1.ro, "short", lambda name: cases[name]["PROP"]["short"]):
        for group, summary in result["groups"].items():
            ro1.comparison_lines(lines, group, summary)
    rows = []
    for seed, groups in result["by_seed"].items():
        for group, summary in groups.items():
            for rule, comp in summary["rules"].items():
                pair = comp["full"]
                p, b = pair["PROP"], pair["baseline"]
                rows.append([seed, group, rule, pair["cases"], pct(p["mast"]), pct(b["mast"]),
                             fmt(p["kept"]-b["kept"]), fmt(p["cab"]), fmt(b["cab"]),
                             fmt(p["full_wrong"]), fmt(b["full_wrong"]), signs(pair["cluster_sign"]),
                             pct(comp["economics"]["r_S"]["aggregate"])])
    table(lines, "## Results by seed",
          ["Seed", "Set", "Rule", "Cases", "PROP", "Baseline", "Net meters", "PROP cab.", "Base cab.",
           "PROP wrong", "Base wrong", "Cluster +/−/=", "Spend ratio"], rows)
    rows = []
    for layout, values in result["layouts"].items():
        for rule, pair in values.items():
            p, b = pair["PROP"], pair["baseline"]
            rows.append([layout, rule, pair["cases"], pct(p["mast"]), pct(b["mast"]),
                         fmt(p["kept"]-b["kept"]), fmt(p["cab"]), fmt(b["cab"]),
                         fmt(p["false"]), fmt(b["false"])])
    table(lines, "## Results by layout",
          ["Layout", "Rule", "Cases", "PROP", "Baseline", "Net meters", "PROP cab.", "Base cab.",
           "PROP extra", "Base extra"], rows)
    rows, errors = [], []
    for case in cases.values():
        tag, kept = case["PROP"]["short"], case["PROP"]["kept"]
        for rule in REPS:
            stats = case["repetition_stats"][rule]
            avg = stats["kept"]["mean"]
            rows.append([tag, rule, kept, fmt(avg), fmt(kept-avg), fmt(stats["kept"]["sd"]),
                         fmt(stats["mast_pp"]["sd"]), fmt(stats["r_S"].get("mean"), 4),
                         fmt(stats["r_S"].get("sd"), 4)])
        for rec in [case["PROP"], *[x for rule in REPS for x in case[rule]]]:
            if rec["full_wrong"] or rec["wrong"]:
                errors.append([tag, rec["rule"], rec["rep"], rec["wrong"], rec["full_wrong"],
                               json.dumps(rec["wrong_lines"], ensure_ascii=False)])
    table(lines, "## Case differences and repetition variability (sample SD)",
          ["Case", "Rule", "PROP kept", "Mean kept", "Net meters", "SD kept", "SD pp",
           "Mean r_S", "SD r_S"], rows)
    if errors:
        table(lines, "## Final wrong certificates", ["Case", "Rule", "Rep", "Row", "Full", "Details"], errors)
    else:
        lines.extend(["", "## Final wrong certificates", "", "None in either count."])
    lines.extend(["", f"The JSON contains all case-repetition records, {len(result['reused_md5'])} reused "
                  "day-file checksums and the separate intermediate-tree wrong.log findings."])
    return "\n".join(lines)+"\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--first", type=Path, required=True)
    args = parser.parse_args()
    require(args.output.resolve() != args.first.resolve(), "the two directories must be different")
    first = load_first(args.first)
    second = load_next(args.output)
    for label, sample, seeds in (("STAGE2", second, SECOND), ("REPORT", combine(first, second), (81, *SECOND))):
        result = summarize(sample, seeds)
        md = markdown(result)
        js = json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False, default=lambda x: x.item())
        (args.output / (label+".md")).write_text(md, encoding="utf-8")
        (args.output / (label+".json")).write_text(js+"\n", encoding="utf-8")
        print(f"{label} written: {len(result['cases'])} cases, {result['baseline_days']} days, "
              f"{result['clusters']} twin clusters", flush=True)


if __name__ == "__main__":
    main()
