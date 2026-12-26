"""Re-score the two original RF2 trees per method on retained labels only. Does not refit."""
import argparse
import csv
import json
from itertools import product
from pathlib import Path

from prepare import HEADS, ROOT, check, reader, restrict, write_csv

METHODS = {"PROP": "WGT", "SB": "SB"}
DAYS = (8, 12, 16, 20)


def canonical(mast, tree, n):
    check(isinstance(tree, list) and all(isinstance(g, list) for g in tree), "Expected lists of meter sets")
    for group in tree:
        check(len(set(group)) == len(group) and all(type(i) is int and 0 <= i < n for i in group),
              "Invalid or repeated meter index")
    return sorted(tuple(sorted(group)) for group in mast.clusters(tree, n))


def score(mast, found, truth, n):
    tp = len(set(found) & set(truth))
    bad = {i for group in set(found) ^ set(truth) for i in group}
    count = len(found) + len(truth)
    kept = mast.metrics(found, truth, n)["mast_size"]
    return dict(n=n, kept=kept, mast_pct=100*kept/n, right_paths=n-len(bad),
                true_lines=len(truth), found=len(found), tp=tp, fp=len(found)-tp, fn=len(truth)-tp,
                line_f1=2*tp/count if count else 1., exact=int(set(found) == set(truth)))


def one(row, net, mast):
    feeder, draw, days, method, mohm = row["key"].split("|")
    check(feeder == net["feeder"] and float(mohm) == float(row["ohm"]) == 0.5, "RF2 case mismatch")
    check(row["feeder"]["start"] == 0, "Not a day-one RF2 window")
    check(draw in ("0", "1") and int(days) in DAYS and method in METHODS, "Unknown RF2 key")
    n = net["n_before"]
    indices = net["old_indices"]
    check(indices == sorted(set(indices)) and len(indices) == net["n_after"] and 0 <= min(indices) <= max(indices) < n,
          "Invalid mapping")
    to_new = {v: k for k, v in enumerate(indices)}
    actual = canonical(mast, row["truth"], n)
    check(actual == canonical(mast, net["original_truth"], n), "Wrong original truth or meter order")
    estimate = canonical(mast, row["arms"][METHODS[method]]["tree"], n)
    projected = restrict(actual, to_new)
    check(projected == canonical(mast, net["screened_truth"], len(indices)), "Wrong induced truth")
    base = score(mast, estimate, actual, n)
    sub = score(mast, restrict(estimate, to_new), projected, len(indices))
    info = dict(feeder=feeder, draw=int(draw), days=int(days), method=method, fit="legacy_RF2_no_refit")
    return {**info, **{"original_"+k: v for k, v in base.items()}, **{"projected_"+k: v for k, v in sub.items()}}


def project(path, inputs, runtime):
    mast = reader(runtime, "mast")
    nets = {name: json.loads((inputs/name/"network.json").read_text(encoding="utf8")) for name in HEADS}
    rows = {}
    with path.open(encoding="utf-8-sig") as stream:
        for line in stream:
            raw = json.loads(line)
            x, k, d, a, r = raw["key"].split("|")
            if x == "FIEEE" or (x == "F36" and float(r) == 1):
                continue
            check(x in HEADS, f"Unexpected feeder {x}")
            key = x, int(k), int(d), a
            check(key not in rows, f"Duplicate {key}")
            rows[key] = one(raw, nets[x], mast)
    check(rows.keys() == set(product(HEADS, range(2), DAYS, METHODS)), "Need all 112 merged PROP and SB rows")
    with (ROOT/"legacy_rf/rf2_passive.csv").open(encoding="utf-8-sig") as f:
        for ref in csv.DictReader(f):
            if ref["method"] in METHODS:
                keys = [(ref["feeder"], i, int(ref["days"]), ref["method"]) for i in range(2)]
                check(sum(rows[k]["original_kept"] for k in keys) == int(ref["mast_kept_inferred"]),
                      f"MAST mismatch for {keys}")
    return [rows[k] for k in sorted(rows)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("merged", type=Path, help="Merged RF2 row JSONL from rf2_read.merge, including reused trees")
    parser.add_argument("--inputs", type=Path, default=ROOT/"local/screened_inputs")
    parser.add_argument("--runtime", type=Path, default=ROOT/"local/code_snapshot")
    parser.add_argument("--out", type=Path, default=ROOT/"local/rf2_projected_without_refit.csv")
    args = parser.parse_args()
    data = project(args.merged, args.inputs, args.runtime)
    write_csv(args.out, data)
    print(f"Wrote {len(data)} historical projections (no refitting) to {args.out}")
