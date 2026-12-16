"""Make inspectable, compact paper data from a checked run, without refitting."""
import argparse
from collections import Counter
import csv
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
COLUMNS = ("id", "layout", "samples", "budget_per_pair", "total_budget", "lower", "upper",
           "gap", "reason", "iterations", "best_iteration", "analytic_lower", "analytic_exact",
           "solve_s", "point_s", "point_fitted_value")
POLICIES = ("robust", "point")


def require(ok, why):
    if not ok:
        raise ValueError(why)


def read(path):
    return json.loads(path.read_text(encoding="utf8"))


def stream(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf8") as f:
        yield from map(json.loads, f)


def write(path, rows):
    with path.open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def group(rows):
    return dict(Counter(rows))


def grid_gate(g):
    truth = g["truth"]
    checks = g.get("screen", [])
    ev = [e for a in checks for side in a["voltage"] for e in side]
    ac = g.get("ac", [])
    if g["status"] == "ready":
        require(len(checks) == len(ac) == 4 and all(a["ok"] for a in ac)
                and all(a["accepted"] for a in checks), f"Screen failed {g['id']}")
    return dict(gate=g["id"], case=g["case"], floor_mohm=g["floor"], allowance=g["mode"],
                fit0=g["scores"][0], fit1=g["scores"][1], cap=g["cap"], m=g["m"],
                result=g["status"], label=truth["label"], in_set=truth["truth_in_set"],
                physical_score=truth["truth_score"], box_violation=truth["box_violation"],
                matched_witness=(g.get("geometry") or {}).get("compatible"),
                actions=len(checks), screen_s=g.get("screen_s"), extrema=2*len(ev),
                linear_min_pu=math.sqrt(min(e["lo"] for e in ev)) if ev else None,
                linear_max_pu=math.sqrt(max(e["hi"] for e in ev)) if ev else None,
                ac_min_pu=min((z["min_pu"] for z in ac), default=None),
                ac_max_pu=max((z["max_pu"] for z in ac), default=None),
                ac_max_load_pu=max((z["ac_kva_pu"] for z in ac), default=None))


def design(d, gate, label, direct):
    require(d["reason"] == "absolute_gap" and 0 <= d["gap"] <= 1e-6, d["id"])
    require(direct["status"] == 2 and direct["distance"] <= 1e-6, "Independent check failed")
    row = {k: d[k] for k in COLUMNS}
    ref = d["reference"]
    row.update(gate=gate, label=label, reference=ref["value"], repaired_upper=ref["upper"],
               ref_status=ref["status"], reference_s=ref["seconds"],
               direct=direct["value"], direct_outside=direct["distance"],
               retries=len(direct["retries"]), direct_s=direct["seconds"])
    for policy in POLICIES:
        p = d[policy]
        for name in ("weights", "counts"):
            for k, v in zip(("idle", "A", "C", "transfer"), p[name], strict=True):
                row[f"{policy}_{name}_{k}"] = v
        for k in ("continuous_cost", "continuous_lo", "continuous_hi", "cost",
                  "integer_lo", "integer_hi", "loss_lo", "loss_hi"):
            row[f"{policy}_{k}"] = p[k]
        require(p["cost"] <= d["total_budget"] and sum(p["counts"]) == 48, d["id"])
        for decoder in ("closest", "fitted"):
            z = p[decoder]
            require(z["h0"]+z["h1"]+z["abstain"] == z["repeats"] == 1000, d["id"])
            if label == -1:
                require(z["right"] is z["wrong"] is None, "False binary labels")
            for field in ("right", "wrong", "abstain", "h0", "h1"):
                row[f"{policy}_{decoder}_{field}"] = z[field]
    return row


def statistics(folder, meta, verified, histories, gates, rows, extra, independent):
    extrema = [e for g in gates for a in g.get("screen", []) for side in a["voltage"] for e in side]
    f = [fit for hist in histories for fit in hist["fits"]]
    legacy = [abs(x["legacy_delta"]) for x in f if "legacy_delta" in x]
    total = dict(tally=verified["tally"], sources=meta["sha256_lf"], vendor=meta["vendor"],
                 environment={k: meta[k] for k in ("platform", "python", "packages", "scipy_highs",
                                                  "solvers", "timing", "blas")},
                 old_box_fits=len(legacy), max_legacy_delta=max(legacy, default=None),
                 gain_error=max(abs(h["archived_gain"]-h["old_gain"])
                                for h in histories if h["archived_gain"] is not None),
                 conditions=group(g["status"] for g in gates), histories=len(histories),
                 primary=len(rows), followup=len(extra),
                 voltage_status=group(e[k] for e in extrema for k in ("min_drop_status", "max_drop_status")),
                 max_extremum_width=max(e["max_gap_v2"] for e in extrema),
                 max_gap=max(d["gap"] for d in rows),
                 oracle_status=group(t["oracle_status"] for d in rows for t in d["trace"]),
                 reference_status=group(d["reference"]["status"] for d in rows),
                 reference_outside=max(max(d["lower"]-d["reference"]["value"],
                                           d["reference"]["value"]-d["upper"], 0) for d in rows),
                 reference_above_formula=max(d["reference"]["upper"]-d["analytic_lower"] for d in rows),
                 max_integer_width=max(d[p]["integer_hi"]-d[p]["integer_lo"] for d in rows for p in POLICIES),
                 max_round_loss={p: max(d[p]["loss_hi"] for d in rows) for p in POLICIES},
                 direct={k: independent[k] for k in ("code_sha", "optimal", "max_distance", "max_vs_cvxpy")},
                 direct_retry_counts=group(len(d["retries"]) for d in independent["rows"]),
                 direct_initial_status=group((d["retries"] or [d])[0]["status"] for d in independent["rows"]),
                 wall_s=meta["wall_s"], run_utc=meta["start"])
    total["toys"] = [dict(case=x["case"], lo=x["lo"], hi=x["hi"], pure=x["pure"],
                           iterations=len(x["trace"])) for x in read(folder / "toy.json")]
    total["times"] = {}
    for name in ("small", "n6"):
        sample = [d for d in rows if d["id"].startswith(name+"-")]
        its = [d["iterations"] for d in sample]
        ms = lambda x: 1000 * median(x)
        total["times"][name] = dict(designs=len(sample), iterations=[min(its), median(its), max(its)],
            screen_ms=ms(g["screen_s"] for g in gates if g["case"].startswith(name) and g["status"] == "ready"),
            cutting_ms=ms(d["solve_s"] for d in sample), reference_ms=ms(d["reference"]["seconds"] for d in sample),
            point_ms=ms(d["point_s"] for d in sample))
    return total


def export(root, out):
    folder = root / "grid"
    meta, verified = read(folder / "manifest.json"), read(folder / "verification.json")
    require(meta["config"] == read(HERE / "config.json") and meta["status"] == "completed"
            and not (folder / "failures.jsonl").stat().st_size, "Incomplete or different grid")
    histories = list(stream(folder / "history.jsonl"))
    gates = list(stream(folder / "gates.jsonl"))
    lookup = {g["id"]: g for g in gates}
    rows = list(stream(folder / "designs.jsonl.gz"))
    independent = read(root / "independent.json")
    direct = {g["id"]: g for g in independent["rows"]}
    require(len(histories) == 24 and len(lookup) == 54 and len(rows) == verified["tally"]["designs"] == 260
            and len(direct) == independent["optimal"] == 276 and independent["status"] == "checked",
            "Unexpected sample size")
    plans = [design(d, d["gate_id"], lookup[d["gate_id"]]["truth"]["label"], direct[d["id"]])
             for d in rows]
    extra, ranges = [], []
    for source in ("stress", "control"):
        diag = read(root / f"{source}.json")
        require(diag["linear"] == (source == "control") and diag["status"] == "completed", source)
        for item in diag["rows"]:
            truth = item["truth"]
            for d in item["designs"]:
                extra.append(d)
                plans.append(design(d, item["case"], truth["label"], direct[d["id"]]))
                r = item["difference"]
                ranges.append(dict(id=d["id"], history="linear" if diag["linear"] else "AC",
                    hours=item["hours"], simulated_mohm=item["r"], m=item["m"],
                    trunk_lo_mohm=r["lo_mohm"], trunk_hi_mohm=r["hi_mohm"], range_error_mohm=r["gap"],
                    cap=item["cap"], truth_minus_cap=truth["truth_score"]-item["cap"],
                    in_set=truth["truth_in_set"], equal_lo=d["equal"]["integer_lo"],
                    equal_hi=d["equal"]["integer_hi"], lower=d["lower"], upper=d["upper"]))
    require(len(plans) == len(set(d["id"] for d in plans)) == len(direct), "Missing or duplicate runs")
    summary = statistics(folder, meta, verified, histories, gates, rows, extra, independent)
    traces = [dict(id=d["id"], k=t["k"], lower=t["lower"], upper=t["upper"], gap=t["gap"])
              for d in rows if d["id"] in {f"small-21-6-4-broad-{l}-3.6-60" for l in ("B", "BC")}
              for t in d["trace"]]
    require(len(traces) == 15, "Illustrative trace changed")
    out.mkdir(parents=True, exist_ok=True)
    write(out/"designs.csv", plans)
    write(out/"gates.csv", [grid_gate(g) for g in gates])
    write(out/"history_effect.csv", ranges)
    write(out/"traces.csv", traces)
    summary["tables"] = {f: sha256((out/f).read_bytes()).hexdigest()
                         for f in ("designs.csv", "gates.csv", "traces.csv", "history_effect.csv")}
    (out/"summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n",
                                    encoding="utf8", newline="\n")
    print(f"{len(plans)} checked settings, {len(gates)} gates, {len(traces)} plotted iterations")
    print(summary["times"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="folder with grid, stress, control and independent results")
    parser.add_argument("--out", type=Path, required=True, help="destination for the five compact files")
    args = parser.parse_args()
    export(args.run, args.out)
