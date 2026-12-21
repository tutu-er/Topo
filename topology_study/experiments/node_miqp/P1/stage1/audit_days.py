"""P1.3 seed 81. Check the full design and the money trail alongside the row and OF gates.

Run from topology_study on fbe496d. Each baseline has one directory and one day.
--reused checks the 15 existing days before any new day. --of-json also audits
the full precision re-delivery diagnostics from of_check.py --json.
"""
import argparse
import json
import math
from pathlib import Path
import sys

sys.path.insert(0, "experiments/node_miqp/diagnostics")
import day_replay as dr
from ptid.runs import main_cases as mc, probe_cert as P
from ptid.runs.node_study import BASE_KW, Simulator


LAYOUTS = dict(A1=52, M1=52, A2s2=68, M2s=68, A2p=74, M2p=74, N0=55, M0=55)
NAMES = {f"{layout}_{i}_s81": f"main_edp_dev_{layout}_{i}_n{n}_s81"
         for layout, n in LAYOUTS.items() for i in (0, 1)}
REUSED = {"M2p_1_s81", "M1_0_s81", "M2p_0_s81", "M2s_0_s81", "A2p_0_s81"}
REPS = {"RAND-H": 5, "RAND-F": 2, "EXC": 1}
BUDGET = (12, 2000, 30000, 20000)


def check(ok, message):
    if not ok:
        raise ValueError(message)


def near(label, got, want, tol=1e-9):
    check(abs(got - want) <= tol, f"{label}: {got} vs {want} (tol {tol:g})")


def rows(path):
    with path.open(encoding="utf-8") as f:
        return [json.loads(line) for line in f if line.strip()]


def split(row):
    check(set(row["splits"]) == {"1"}, "expected only the 5+1 split")
    s = row["splits"]["1"]
    check(s["hours"] == 144 and len(s["days"]) == 1, "expected one day after 120 hours")
    check([h["hour"] for h in s["days"][0]["hourly"]] == list(range(24)), "wrong hourly sequence")
    check(tuple(row["budget"][k] for k in ("homes", "cap_hour", "cap_day", "value")) == BUDGET,
          f"wrong budget {row['budget']}")
    return s


def prop_cap(row):
    """PROP does not log cap_kw each hour. Recover its fixed cap from the passive history."""
    s = split(row)
    check(not dr.plan_row_problem(row, 1), "invalid PROP plan")
    if row["feeder"].split("_")[3].startswith("M"):
        check(s["switches"]["cap"]["version"] == 2 and
              s["switches"]["world"]["battery_world"]["version"] == 2, "M plan not v2")
    f = dr.case(row, 144, mc.pf_of(s))
    cap = P.order_cap(Simulator(f).hours(0, 120), f) * BASE_KW
    check(math.isfinite(cap) and cap > 0 and P.AGG_SHARE == .25, f"bad power cap {cap}")
    return cap


def audit_day(row, prop, cap, rule, rep):
    name = prop["feeder"]
    check(row["feeder"] == name, f"unexpected feeder {row['feeder']}")
    s, p = split(row), prop["splits"]["1"]
    check(row["budget"] == prop["budget"] and s["start"]["tree"] == p["start"]["tree"] and
          mc.pf_of(s) == mc.pf_of(p), "budget, start tree or power factors differ from PROP")
    sw = s["switches"]
    check(sw["cap"] == {"version": 2, "share": .25} and sw["world"]["battery_world"]["version"] == 2,
          "expected v2 cap and resource model")
    day = s["days"][0]
    b, t = s["baseline"], day["targets"]["baseline"]
    plan = dr.plan_of(prop, 1, "settled")
    if rule == "RAND-F":
        plan = dr.plan_f(plan, name, rep)
    check(b["plan"] == {str(h): x for h, x in plan.items()}, "plan differs from PROP / RAND-F permutation")
    check(b["seed"] == P.BASELINE_SEED and b["mode"] == P.BASELINE_MODES.get(rule), "wrong baseline stream")
    for entry in (b, t):
        check((entry["rule"], entry["rep"], entry["basis"], entry["plan_hours"]) ==
              (rule, rep, "settled", len(plan)), "wrong rule, rep, basis or plan length")
        check(("fill" not in entry) if rule == "EXC" else entry["fill"] == "repair", "wrong fill")
    near("plan_cny", b["plan_cny"], sum(plan.values()))
    near("plan_total", t["plan_total"], sum(plan.values()))
    spent = settled = delivered = carry = 0.
    count = homes = 0
    for e in day["hourly"]:
        hour = e["hour"]
        tag = f"hour {hour}"
        orders = e["order"] or {}
        dl = e["delivery"]
        cost, paid = e["cost"], dl["settled"]
        accepted, kwh = dl["kwh_accepted"], dl["kwh_delivered"]
        available = min(BUDGET[1], BUDGET[2] - spent)
        check(0 <= paid <= cost + 1e-6 and 0 <= cost <= available + 1e-6, f"{tag} budget or settlement")
        check(0 <= kwh <= accepted + 1e-4 and len(orders) <= BUDGET[0], f"{tag} delivery or homes")
        power = sum(abs(a) for a in orders.values())
        kw_tol = len(orders) * 5e-7 + 1e-9  # order kW stored to six decimals
        near(f"{tag} accepted kWh", accepted, power, 5e-5 + kw_tol)
        if "accepted" in dl:
            check(dl["accepted"].keys() == orders.keys(), f"{tag} M participants differ")
            for i, a in orders.items():
                near(f"{tag} meter {i}", a, dl["accepted"][i], 5.01e-7)
            check(not any(dl["violations"]), f"{tag} battery or import violation")
        if hour not in plan:
            check("baseline" not in e and not orders and cost == paid == 0, f"{tag} outside plan")
        else:
            x = e["baseline"]
            check(x["rule"] == rule and x["meters"] == len(orders), f"{tag} rule or participant count")
            near(f"{tag} cap vs PROP", x["cap_kw"], cap)
            near(f"{tag} power", x["kw"], power, kw_tol)
            check(0 <= x["kw"] <= cap + BASE_KW * 1e-12, f"{tag} power cap exceeded")
            goal = plan[hour] + carry
            target = min(goal, available)
            check(cost - target <= 1e-9, f"{tag} cost {cost} exceeds target {target}")
            for key, want in (("plan", plan[hour]), ("carry_in", carry), ("target", target),
                              ("committed", cost), ("settled", paid), ("over", cost-target),
                              ("kwh_delivered", kwh)):
                near(f"{tag} {key}", x[key], want)
            carry = max(0., goal-paid)
            near(f"{tag} carry_out", x["carry_out"], carry)
        count += bool(orders)
        homes += len(orders)
        spent += cost
        settled += paid
        delivered += kwh
    near("day commitments", day["cost"], spent)
    near("day settlement", day["settled"], settled)
    near("day delivery", day["kwh_delivered"], delivered)
    near("unspent", t["unspent"], carry)
    check(day["hours"] == count and day["homes"] == homes, "wrong order hours or participant count")
    check(settled <= sum(plan.values()) + 1e-6, "settled above plan")


def main(args):
    root = args.output_dir
    plans = rows(root / "plan.jsonl")
    by_name = {p["feeder"]: p for p in plans}
    check(len(plans) == 16 and set(by_name) == set(NAMES.values()), "expected 16 distinct seed-81 PROP plans")
    caps = {name: prop_cap(p) for name, p in by_name.items()}
    expected = {f"{rule}{rep}_{short}": (name, rule, rep)
                for short, name in NAMES.items() for rule, n in REPS.items() for rep in range(1, n+1)
                if not args.reused or (rep == 1 and short in REUSED)}
    if not args.reused:
        for filename in ("day.jsonl", "end.json"):
            found = {p.parent.name for p in (root / "jobs").glob("*/" + filename)}
            check(found == set(expected), f"{filename}: missing {set(expected)-found}, extra {found-set(expected)}")
    for job, (name, rule, rep) in expected.items():
        path = root / "jobs" / job
        try:
            row, = rows(path / "day.jsonl")
            audit_day(row, by_name[name], caps[name], rule, rep)
            if not args.reused:
                end = json.loads((path / "end.json").read_text(encoding="utf-8"))
                check(set(end) == {name} and "D" in end[name]["trees"], "missing or extra DUAL result")
        except Exception as exc:
            raise ValueError(f"{job}: {exc}") from exc
    if args.of_json:
        records = json.loads(args.of_json.read_text(encoding="utf-8"))
        seen = set()
        for x in records:
            key = (x["feeder"], x["rule"], x["rep"])
            check(key not in seen and x["hours"] == 24 and x["split"] == "1", f"bad OF coverage {key}")
            seen.add(key)
            near(f"{key} OF cap", x["cap_kw"], caps[key[0]])
            for k in ("settled", "target", "carry", "unspent"):
                near(f"{key} OF {k} drift", x["drift"][k], 0., 1e-6)
        check(seen == set(expected.values()), "OF records do not cover the expected design")
    print(f"AUDIT PASSED: {len(expected)} days, {len(expected)*24} hours, "
          f"DUAL={not args.reused}, OF drift checked={bool(args.of_json)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--reused", action="store_true")
    parser.add_argument("--of-json", type=Path)
    main(parser.parse_args())
