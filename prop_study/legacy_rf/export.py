"""Extract the historical EDP summaries only. No simulation or solver calls."""
import argparse
import csv
from hashlib import sha256
import io
import re
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
NOTES = HERE.parent / "local" / "notes"
DAYS = (8, 12, 16, 20)
METERS = {"F83": 51, "F101": 50, "F100": 49, "F397": 68, "F34": 78, "F95": 74, "F36": 52}
METHODS = ("PROP", "SB", "RG", "RNJ", "best_builder_oracle")


def cells(line):
    return [x.strip() for x in line.replace("**", "").strip().strip("|").split("|")]


def rf2(src):
    groups = {7: {}, 10: {}, 13: {}}
    for number, line in enumerate(src.splitlines(), 1):
        row = cells(line)
        if row[0] not in METERS:
            continue
        key = row[0], int(row[1])
        table = groups[len(row)]
        if key in table:
            raise ValueError(f"Duplicate in RF2 at line {number}")
        table[key] = (number, row[2:])
    expected = {(x, d) for x in METERS for d in DAYS}
    if not all(table.keys() == expected for table in groups.values()):
        raise ValueError("Incomplete RF2 tables")
    comparison = [("feeder meters days method mast_pct right_path_pct exact_lines_mean f1_pct "
                   "mast_kept_inferred draws_meters source_line").split()]
    detail = [("feeder meters days mast_pct right_path_pct behind_junction_pct exact_trees trees "
               "precision_pct recall_pct f1_pct true_lines exact_mean overlap_mean "
               "junction_exact_mean junction_overlap_mean junction_true end_exact_mean end_overlap_mean end_true "
               "false_mean r_upper_median_abs_error_pct r_samples certified wrong_certificates mean_hours "
               "stopped solves last_stopped last_solves last_max_gap_H H_found_minus_true_0 H_found_minus_true_1 "
               "tree_source_line solve_source_line").split()]
    for (f, d), (method_line, cols) in groups[7].items():
        tree_line, tree = groups[13][f, d]
        solve_line, solve = groups[10][f, d]
        mast, path, behind, exact, prf, truth, found, overlap, junction, end, false = tree
        r_err, cert, wrong, hours, stops, last, gap, diff = solve
        p, r, f1 = prf.split(" / ")
        for method, col in zip(METHODS, cols):
            m, right, lines, score = col.split(" / ")
            if method == "PROP" and (m != mast or lines != found or score != f1
                                      or abs(float(right) - float(path)) > 0.51):
                raise ValueError(f"Inconsistent PROP cross-table values on {f}, {d}")
            # Each row averages two equal-size draws. Recover only the pooled count
            # when unique at the reported one-decimal precision.
            n = 2 * METERS[f]
            kept, = [k for k in range(n + 1) if abs(100 * k / n - float(m)) <= .050001]
            comparison.append([f, METERS[f], d, method, m, right, lines, score, kept, n, method_line])
        detail.append([f, METERS[f], d, mast, path, behind, *exact.split(" of "), p, r, f1, truth,
                       found, overlap, *junction.split(" / "), *end.split(" / "), false,
                       *r_err.rstrip(")").split(" ("), cert, wrong, hours, *stops.split(" of "),
                       *last.split(" of "), gap, *diff.split(" / "), tree_line, solve_line])
    return {"rf2_passive.csv": comparison, "rf2_prop_details.csv": detail}


def probing(src):
    rows = [("method passive_days followup_days cases mast_pct lo95_pct hi95_pct right_path_pct "
             "behind_cabinets_pct f1 cabinet_found cabinet_total false_lines exact_trees certified_true "
             "certified_false stopped solves source_line").split()]
    pairs = [("comparison delta_pp lo95_pp hi95_pp cases_better cases_worse cases_equal "
              "feeders_better feeders_worse feeders_equal source_line").split()]
    active = False
    for number, line in enumerate(src.splitlines(), 1):
        if line.startswith("## "):
            active = line.startswith("## P1.1b ")
        if not active or not line.startswith("|"):
            continue
        label, *values = cells(line)
        if label.startswith(("PROP ", "No orders ", "SB ")) and " less " in label:
            interval, cases, feeders = values
            pairs.append([label, *re.findall(r"-?\d+(?:\.\d+)?", interval),
                          *cases.split(" / "), *feeders.split(" / "), number])
        elif label.startswith("SB 6 + 0 /"):
            # Six columns vary. The SB solver denominator and certificates
            # are not reported. All methods use the same 30 true cabinets.
            for d, v in enumerate(zip(*(col.split(" / ") for col in values[:6])), 6):
                rows.append(["SB", d, 0, 14, v[0], "", "", *v[1:5], 30, v[5],
                             values[6], "", "", values[8], "", number])
        elif label.startswith(("PROP ", "No orders ")):
            name, days, follow = re.fullmatch(
                r"(PROP|No orders) (\d+) \+ (\d+)(?: \(the start\))?", label).groups()
            interval, path, behind, f1, cabinet, false, exact, cert, stopped = values
            n, count = exact.split(" of ")
            rows.append([name.replace("No orders", "NOORD"), days, follow, count,
                         *re.findall(r"-?\d+(?:\.\d+)?", interval), path, behind, f1,
                         *cabinet.split("/"), false, n, *cert.split(" / "), *stopped.split(" of "), number])
    if len(rows) != 14 or len(pairs) != 9:
        raise ValueError("Incomplete P1.1b tables")
    return {"edp_probing.csv": rows, "edp_pairs.csv": pairs}


def validate(tables):
    expected = {(f, str(d), m) for f in METERS for d in DAYS for m in METHODS}
    seen = [(row[0], str(row[2]), row[3]) for row in tables["rf2_passive.csv"][1:]]
    if set(seen) != expected or len(seen) != len(expected):
        raise ValueError("Unexpected RF2 case coverage")
    for name, table in tables.items():
        if any(len(row) != len(table[0]) for row in table):
            raise ValueError(f"Column mismatch in {name}")
    # Compare rounded cells to the independent aggregate table in REPORT_RF.md.
    for d, mast, exact, cert, stops, solves in zip(
            DAYS, (70.3, 73.6, 80.9, 83.2), (3, 4, 4, 4), (10, 9, 16, 18),
            (164, 145, 127, 103), (533, 508, 524, 511)):
        detail = tables["rf2_prop_details.csv"]
        rows = [dict(zip(detail[0], row)) for row in detail[1:] if int(row[2]) == d]
        totals = [sum(int(row[k]) for row in rows) for k in
                  ("exact_trees", "certified", "wrong_certificates", "stopped", "solves")]
        if totals != [exact, cert, 0, stops, solves] or abs(mean(float(r["mast_pct"]) for r in rows) - mast) > .101:
            raise ValueError(f"RF2 report mismatch at {d} days")
    for row in tables["edp_pairs.csv"][1:]:
        if sum(map(int, row[4:7])) != 14 or sum(map(int, row[7:10])) != 7:
            raise ValueError(f"Unexpected P1.1b sample counts for {row[0]}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rf2", nargs="?", type=Path, default=NOTES / "real_feeders/RESULTS_RF2.md")
    parser.add_argument("probing", nargs="?", type=Path, default=NOTES / "remaining/READ_REMAINING.md")
    parser.add_argument("--check", action="store_true", help="verify existing CSVs without writing")
    args = parser.parse_args()
    passive = args.rf2.read_text(encoding="utf-8-sig")
    active = args.probing.read_text(encoding="utf-8-sig")
    if (sha256(passive.encode()).hexdigest() != "1658493f125e6890aef6fbc38e1ef96012c93340c98f7e15d46145359b64de53"
            or sha256(active.encode()).hexdigest() != "2960de2ce5996add50575ba96520c39eed99934cf166fcb7c074c7bfb0f1ef11"):
        raise ValueError("Use the source tables from 56b395f0. See README.md.")
    tables = rf2(passive)
    tables.update(probing(active))
    validate(tables)
    for name, rows in tables.items():
        text = io.StringIO()
        csv.writer(text, lineterminator="\n").writerows(rows)
        path = HERE / name
        if args.check:
            if path.read_text(encoding="utf-8") != text.getvalue():
                raise ValueError(f"CSV mismatch in {name}")
        else:
            path.write_bytes(text.getvalue().encode("utf-8"))
        print(name, len(rows) - 1)


if __name__ == "__main__":
    main()
