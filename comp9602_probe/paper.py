"""Rebuild the paper's tables and vector figures from compact results alone."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import mean, median

import plots

HERE = Path(__file__).resolve().parent
PLANS = ("robust", "point")
ACTIONS = ("idle", "A", "C", "transfer")


def check(condition, msg):
    if not condition:
        raise ValueError(msg)


def decode(a):
    if a in ("True", "False"):
        return a == "True"
    if a == "":
        return None
    try:
        return int(a)
    except ValueError:
        try:
            return float(a)
        except ValueError:
            return a


def table(src, name):
    with (src / name).open(encoding="utf8", newline="") as stream:
        return [{k: decode(v) for k, v in r.items()} for r in csv.DictReader(stream)]


def tally(rows, policy="robust", detector="closest", mismatch=False):
    keys = ("h0", "h1", "abstain") if mismatch else ("right", "wrong", "abstain")
    totals = tuple(sum(x[f"{policy}_{detector}_{k}"] for x in rows) for k in keys)
    check(sum(totals) == 1000 * len(rows), "Check decision denominator")
    return totals


def plans(rows, policy="robust"):
    return Counter(tuple(x[f"{policy}_counts_{a}"] for a in ACTIONS) for x in rows)


def score(rows, name):
    lo, hi = [mean(x[f"{name}_integer_{bound}"] for x in rows) for bound in ("lo", "hi")]
    check(hi - lo < 1e-8 and round(hi, 5) == round(lo, 5), "Uncertain score rounding")
    return lo


def make(src, report):
    info = json.loads((src / "summary.json").read_text(encoding="utf8"))
    for f, h in info["tables"].items():
        check(sha256((src / f).read_bytes()).hexdigest() == h, f"Hash mismatch for {f}")
    boxes = json.loads((src / "box_check.json").read_text(encoding="utf8"))
    check(boxes["box_extrema"] == 14688 and boxes["menu_entries"] == 152
          and .9790 < boxes["min_pu"] < boxes["max_pu"] < 1.0237
          and boxes["minimum_buffered_terminal_slack_pu"] > .0101, "Independent voltage test")
    rows = table(src, "designs.csv")
    gates = table(src, "gates.csv")
    history = table(src, "history_effect.csv")
    traces = table(src, "traces.csv")
    meta = {x["gate"]: x for x in gates}
    grid = [d for d in rows if d["gate"] in meta]
    check(len(rows) == info["direct"]["optimal"] == 276 and len(grid) == info["primary"] == 260, "Sample")
    check(info["old_box_fits"] == 48 and info["max_legacy_delta"] < 3.6e-11, "Original fits")
    check(info["voltage_status"] == {"Solved": 10887, "AlmostSolved": 3801}
          and info["reference_status"] == {"optimal": 227, "optimal_inaccurate": 33}, "Status counts")
    check(sum(d["analytic_exact"] for d in grid) == 186 and
          all(0 <= d["repaired_upper"]-d["analytic_lower"] < 8.97e-10 for d in grid), "Geometry")
    check(info["tally"]["histories"] == 24 and info["tally"]["scored_paths"] == 1040000, "Replay size")
    for family, margin in (("small", 22.05), ("n6", 69.05)):
        check({round(g["m"], 2) for g in gates if g["case"].startswith(family)
               and g["allowance"] == "broad"} == {margin}, "Broad score increase")
    check(all(g["allowance"] == "tight" and g["m"] == 4.6
              for g in gates if g["result"] == "score_excluded"), "Exclusions")
    for layout, n in (("B", 10), ("BC", 5)):
        key = f"small-21-6-4-broad-{layout}-3.6-60"
        t = [x for x in traces if x["id"] == key]
        opt, = [x for x in grid if x["id"] == key]
        check([x["k"] for x in t] == list(range(1, n+1)) and
              all(x["lower"] <= opt["analytic_lower"] <= x["upper"] for x in t) and
              all(x["lower"] <= y["lower"] and x["upper"] >= y["upper"] for x, y in zip(t, t[1:])) and
              t[-2]["gap"] > 1e-6 >= t[-1]["gap"] == opt["gap"], "Convergence figure")
    it = [x["iterations"] for x in grid]
    check([min(it), median(it), max(it), sum(it)] == [1, 5, 12, 1414], "Iteration range")
    check(max(x["gap"] for x in grid) == info["max_gap"] < 9.957e-7, "Gap")
    check(info["reference_outside"] < 2.92e-10 and info["direct"]["max_distance"] < 1.55e-8
          and info["reference_status"]["optimal_inaccurate"] == 33 and info["max_extremum_width"] < 5.49e-12
          and sum(x["retries"] > 0 for x in rows) == 16, "References")
    check(info["toys"][0]["iterations"] == 11 and info["toys"][0]["lo"] <= .25 <= info["toys"][0]["hi"]
          and info["toys"][1]["hi"] < 3e-11, "Toy")
    check(info["max_round_loss"]["robust"] < .001488 and info["max_round_loss"]["point"] < .002455, "Rounding")
    check(Counter(x["result"] for x in gates) == {"ready": 38, "score_excluded": 14, "missing_actuator": 2},
          "Eligibility counts")
    ready = [x for x in gates if x["result"] == "ready"]
    check(sum(x["extrema"] for x in gates) == 14688 and sum(x["actions"] for x in ready) == 152, "Screen")
    check(min(x["linear_min_pu"] for x in ready) > 1.0035 and max(x["linear_max_pu"] for x in ready) < 1.0236
          and min(x["ac_min_pu"] for x in ready) > 1.0077 and max(x["ac_max_pu"] for x in ready) < 1.0231
          and max(x["ac_max_load_pu"] for x in ready) < .387, "Voltage/capacity")
    tight = [g for g in ready if g["allowance"] == "tight" and g["label"] >= 0]
    check(len(tight) == 5 and all(not t["in_set"] for t in tight), "Tight allowance")
    check(all(g["in_set"] for g in ready if g["allowance"] == "broad" and g["label"] >= 0), "Broad allowance")
    check(all(d["reason"] == "absolute_gap" and d["gap"] <= 1e-6 for d in rows), "Premature exit")

    def select(layout, b=3.6, samples=60, family="small", floor=4, mismatch=False):
        return [d for d in grid if d["layout"] == layout and d["budget_per_pair"] == b
                and d["samples"] == samples and d["id"].startswith(family+"-")
                and meta[d["gate"]]["floor_mohm"] == floor and meta[d["gate"]]["allowance"] == "broad"
                and (d["label"] < 0) == mismatch]

    by_meter = {name: select(name) for name in ("B", "BC", "ABC")}
    b_only, bc = by_meter["B"], by_meter["BC"]
    check(plans(b_only) == {(0, 24, 24, 0): 8} and plans(bc) == {(0, 48, 0, 0): 8}, "Main schedules")
    G = (.015*.010)**2 / (4*2*(2*1.02**2*.0005)**2/60)
    check(abs(score(bc, "robust")-G) < 1e-9 and abs(4*score(b_only, "robust")-G) < 1e-9
          and round(48*score(select("BC", samples=1), "robust"), 3) == .125, "Separation gains")
    check(plans(bc, "point") == {(0, 0, 48, 0): 7, (0, 48, 0, 0): 1}, "Point schedules")
    check(tally(bc) == (7100, 3, 897) and tally(bc, "point") == (770, 0, 7230), "Abstract")
    check(tally([x for x in bc if x["label"] == 0]) == (3108, 3, 889), "No-line cases")
    check(tally([x for x in bc if x["label"] == 1]) == (3992, 0, 8), "Line cases")
    check(tally(bc, "robust", "fitted") == (6858, 123, 1019)
          and tally(bc, "point", "fitted") == (3995, 3944, 61), "Exploratory detector")
    for name, data in by_meter.items():
        check(len(data) == 8 and all(x["analytic_exact"] for x in data), "Upper witness")
        for policy in PLANS:
            check(tally(select(name, samples=1), policy) == (0, 0, 8000), "Single-read decisions")
            check(all(d[policy+"_cost"] == 172.8 for d in data), "Budget")
    costly = select("B", 15.6)
    check(plans(costly) == plans(costly, "point") == {(0, 0, 0, 48): 8}
          and tally(costly) == tally(costly, "point") == (7060, 7, 933), "Large budget")
    check(all(x["robust_cost"]-y["robust_cost"] == 576 for x, y in zip(costly, bc, strict=True))
          and abs(score(costly, "robust")-G) < 1e-9, "Cost of full separation")
    medium = select("B", 8)
    check(all(x["robust_cost"] == 376.8 and x["robust_counts_transfer"] == 17 for x in medium)
          and all(round(x["analytic_lower"], 5) == .08185 for x in medium)
          and round(score(medium, "robust"), 6) == .080359, "Rounded schedule")
    levels = []
    for floor in (0, 2, 4, 6):
        pair = [d for d in select("BC", floor=floor) if "-21-" in d["id"]]
        check(len(pair) == 2 and all(x["analytic_exact"] for x in pair), "Floor sensitivity")
        levels.append(mean(d["analytic_lower"] for d in pair))
    check([round(v, 4) for v in levels] == [0, .0390, .1559, .3508], "Expected floor scores")
    n6 = select("BC", family="n6")
    missed = select("BC", family="n6", mismatch=True)
    check(Counter(d["label"] for d in n6) == {0: 7, 1: 3} and len(missed) == 5, "N6 labels")
    check(tally(n6) == (7748, 8, 2244) and tally(n6, "point") == (0, 0, 10000)
          and tally(missed, mismatch=True) == (786, 3106, 1108), "N6 replay")
    extras = {d["id"]: d for d in rows if d["gate"] not in meta}
    check(len(history) == len(extras) == 16, "Follow-up")
    check(sorted(round(h["truth_minus_cap"], 2) for h in history if h["hours"] == 3072
                 and h["history"] == "AC" and h["id"].endswith("-B")) == [27.61, 30.54],
          "Physical scores outside the long-history sets")
    for effect in history:
        long = effect["hours"] == 3072
        check(effect["in_set"] == (not long or effect["history"] == "linear"), "History coverage")
        if not effect["id"].endswith("-B"):
            continue
        d = extras[effect["id"]]
        check(-1.29 < effect["trunk_lo_mohm"] < -1.27 if long else
              -5 < effect["trunk_lo_mohm"] < -4.98, "Trunk interval")
        check(plans([d]) == ({(0, 48, 0, 0): 1} if long else {(0, 24, 24, 0): 1}), "History plan")
        if long:
            check(.07218 < d["lower"] < d["upper"] < .07220 and effect["equal_hi"] < .04406, "History effect")
            if effect["history"] == "AC":
                check(all(round(d[k], 5) == .07219 for k in ("lower", "upper"))
                      and all(round(effect[k], 5) == .04405 for k in ("equal_lo", "equal_hi")), "AC scores")

    def row(*fields):
        return " & ".join(str(x) for x in fields) + r" \\"

    def decision(data, meters, policy):
        q = score(data, policy)
        return row(meters, policy.title(), f"{q:.5f}", *tally(data, policy))

    times = []
    for k, n in (("small", 6), ("n6", 36)):
        g = info["times"][k]
        its = "/".join(f"{i:g}" for i in g["iterations"])
        times.append(row(n, g["designs"], its, *(f"{g[j+'_ms']:.1f}"
                         for j in ("screen", "cutting", "reference", "point"))))
    primary = [decision(data, meter, p) for meter, data in by_meter.items() for p in PLANS]
    large = [decision(n6, "BC", p) for p in PLANS]
    macros = dict(TimeRows="\n".join(times), PrimaryRows="\n".join(primary), ArchiveRows="\n".join(large))
    for name, data in [("One", b_only), ("Two", bc)]:
        D = 48 * score(data, "robust")
        rate = .5 * math.erfc((4.6-D)/(2*math.sqrt(D)))
        macros[name+"Rate"] = f"{rate*100:.1f}"+r"\%"
        macros[name+"KL"] = f"{D:.2f}"
    report.mkdir(parents=True, exist_ok=True)
    tex = "% Generated by paper.py from the checked run.\n"
    tex += "".join("\\newcommand{\\"+k+"}{"+v+"}\n" for k, v in macros.items())
    (report / "generated.tex").write_text(tex, encoding="utf8", newline="\n")
    series = {}
    for meter in ("B", "BC"):
        series[meter] = []
        for b in (1.8, 3.6, 5, 8, 15.6):
            data = select(meter, b)
            check(len(data) == 8 and all(d["analytic_exact"] for d in data), "Curve")
            series[meter].append((b, mean(d["analytic_lower"] for d in data),
                                  score(data, "robust"), score(data, "point")))
    out = report / "figures"
    plots.schematic(out)
    plots.convergence(traces, out)
    plots.budget(series, out)
    print("Report checks passed. Rebuilt generated.tex and three vector figures.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=HERE / "results")
    ap.add_argument("--report", type=Path, default=HERE / "report")
    args = ap.parse_args()
    make(args.data, args.report)
