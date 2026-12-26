"""Check this study bundle. No Gurobi, simulation, credentials or network required."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

from prepare import ROOT, HEADS, eligible, reduce_network, check, digest, restrict
from project_rf2 import one, reader


def table(path):
    with (ROOT/path).open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    check(rows and all(None not in r and None not in r.values() for r in rows), f"Bad CSV {path}")
    return rows


def total(rows, field):
    return sum(float(r[field]) for r in rows)


def near(a, b, tol=1e-6):
    check(abs(a-b) <= tol, f"Expected {b} but got {a}")


def unit():
    p = np.zeros((4, 480))
    p[:3, 0] = [6., 5.999, 6.001]
    p[3, 120:] = 5
    check(eligible(p).tolist() == [True, False, True, False], "Eligibility or future leakage")
    p[0, 47] = np.nan
    try:
        eligible(p)
    except ValueError:
        pass
    else:
        raise ValueError("Invalid samples accepted")
    z = [.0003, .0001, .0002, .00005]
    net = reduce_network({"a": ("P", z), "b": ("a", z), "c": ("b", z), "d": ("a", z)},
                         "P", ["c", "c", "d"])
    check(net[1]["keep"] and not net[2]["keep"] and net[1]["path"] == ["a", "b", "c"],
          "Series spans must be summed before applying the cutoff")
    near(net[1]["z_ohm"][0], .0006, 1e-12)
    check(restrict([[0, 1], [0, 1, 2], [2, 3], [0, 1, 2, 3]], {0: 0, 1: 1, 3: 2}) == [(0, 1)],
          "Repeated, terminal and root groups must collapse")
    print("PASS  boundary, missing data, time order, series reduction and label projection")


def public():
    rows = table("screened/summary.csv")
    check([x["feeder"] for x in rows] == list(HEADS), "Unexpected scope")
    for key, ref in dict(n_before=422, n_after=348, n_removed=74, zero5=21, zero20=17,
                         kwh_before=52288.729, kwh_removed=824.006, lines_before=35, lines_after=33).items():
        near(total(rows, key), ref)
    lines = table("screened/shared_lines.csv")
    for row in rows:
        name = row["feeder"]
        near(int(row["n_before"]), int(row["n_after"])+int(row["n_removed"]))
        near(float(row["kwh_before"]), float(row["kwh_after"])+float(row["kwh_removed"]))
        for when in ("before", "after"):
            edges = [e for e in lines if e["feeder"] == name and e["population"] == when]
            check(len(edges) == int(row["lines_"+when]), f"Wrong line count {name}")
            check(all(float(e["r_mohm"]) >= .5 and int(e["parent"]) < int(e["edge_id"]) for e in edges), name)
    drift = table("screened/screen_audit.csv")[-1]
    check(drift["feeder"] == "ALL" and drift["zero5_then_active"] == "4", "Bad audit")
    reference = table("legacy_rf/rf2_passive.csv")
    check(len(reference) == 140, "Wrong RF2 coverage")
    for days, expected in zip((8, 12, 16, 20), (571, 604, 669, 694)):
        cases = [r for r in reference if r["method"] == "PROP" and int(r["days"]) == days]
        near(total(cases, "draws_meters"), 844)
        near(total(cases, "mast_kept_inferred"), expected)
    tables = {f.name: table(f) for f in (ROOT/"results").glob("*.csv")}
    check(len(tables) == 15 and sum(map(len, tables.values())) == 129, "Missing main results")
    for case in tables["active.csv"]:
        if case["arm"] == "PROP_5p1":
            continue
        near(total([case], "cases"), sum(int(case[k]) for k in ("prop_wins","prop_losses","ties")))
    for row in tables["certificates.csv"]:
        near(int(row["certified_total"]), int(row["certified_true"])+int(row["certified_false"]))
    print("PASS  public tables: 7 feeders, 140 RF2 method rows, 129 main study rows")
    return rows, tables


def local(rows, tables):
    base = ROOT/"local/screened_inputs"
    mapping = table(base/"customer_map.csv")
    retained = table(base/"retained_history.csv")
    check(len(mapping) == 422 and len({r["meter"] for r in mapping}) == 422, "Duplicate ID")
    settings = json.loads((ROOT/"screened/inputs.json").read_text())
    hashes = "".join(r["sha256"] for r in mapping)
    check(hashlib.sha256(hashes.encode()).hexdigest() == settings["profile_manifest_sha256"], "Profile manifest")
    for row in rows:
        key = row["feeder"]
        net = json.loads((base/key/"network.json").read_text())
        ids = [m for m in mapping if m["feeder"] == key]
        check(all((m["status"] == "keep") == (float(m["daily5_kwh"]) >= 1.2) for m in ids), key)
        near(total(ids, "total20_kwh"), float(row["kwh_before"]))
        active = [m for m in ids if m["status"] == "keep"]
        check([m["meter"] for m in active] == net["ids"] == [m["meter"] for m in retained if m["feeder"] == key], key)
        check(net["old_indices"] == [int(m["old_index"]) for m in active], key)
        check(list(range(len(active))) == [int(m["new_index"]) for m in active], key)
        file = base/key/"p_kw.csv"
        with file.open(encoding="utf8") as f:
            check(next(csv.reader(f)) == net["ids"], f"{key} meter order")
        P = np.loadtxt(file, delimiter=",", skiprows=1)
        check(P.shape == (480, int(row["n_after"])) and eligible(P.T).all(), key)
        near(P.sum(), float(row["kwh_after"]))
        np.testing.assert_allclose(P.sum(0), [float(r["total20_kwh"]) for r in active], rtol=0, atol=1e-6)
        scale = np.minimum(1, P[:120].sum(0)/5/settings["ref_kwh"])
        np.testing.assert_allclose(scale, [float(r["adaptive_scale"]) for r in active], rtol=0, atol=1e-9)
        remap = {v: j for j, v in enumerate(net["old_indices"])}
        check(restrict(net["original_truth"], remap) == list(map(tuple, net["screened_truth"])), key)
        if key in ("F95", "F100"):
            line, = [e for e in net["edge_audit"] if len(e["meters"]) == 29]
            near(line["z_ohm"][0]*1000, {"F95": 11.26283477, "F100": 8.41437607}[key])
    print("PASS  local customer IDs, 348 x 480 samples, 120-hour scaling, original and induced groups")
    for manifest, path in (("code/manifest.csv", ROOT/"local/code_snapshot"),
                           ("local/source_tables/manifest.csv", ROOT/"local/source_tables")):
        for r in table(manifest):
            check(digest(path/r["path"]) == r["sha256"], r["path"])
    for rows_ in tables.values():
        for row in rows_:
            src, loc = row["source"].split("#L")
            lines = (ROOT/"local/source_tables"/src).read_text(encoding="utf8").splitlines()
            check(0 < int(loc.split("-")[-1].lstrip("L")) <= len(lines), src)
    print("PASS  pinned code and reference tables, SHA-256 and source ranges")
    # Construct a small fixture in memory. It never enters any result table.
    mast = reader(ROOT/"local/code_snapshot", "mast")
    net = dict(feeder="test", n_before=5, n_after=4, old_indices=[0, 1, 3, 4],
               original_truth=[[0, 1, 2], [0, 1]], screened_truth=[[0, 1]])
    row = dict(key="test|0|8|PROP|0.5", feeder={"start": 0}, ohm=.5,
               truth=net["original_truth"], arms={"WGT": {"tree": [[0, 1]]}})
    scored = one(row, net, mast)
    check(not scored["original_exact"] and scored["projected_exact"] and scored["projected_kept"] == 4,
          "Bad induced-tree scoring")
    row["arms"]["WGT"]["tree"] = [[0, 2], [2, 3]]
    try:
        one(row, net, mast)
    except ValueError:
        pass
    else:
        raise ValueError("Accepted crossing lines")
    print("PASS  projection code on a test fixture only")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--local", action="store_true", help="Also check local inputs, code snapshot and source tables")
    args = p.parse_args()
    unit()
    main_rows, main_tables = public()
    if args.local:
        local(main_rows, main_tables)
