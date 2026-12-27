"""Start rows for probing days with the settings of the 2026-12-27 cleanup: copies of stored start rows with the budget
main_cases.PROBE_BUDGET (no limit on the customers ordered, on an hour's CNY or on the day's CNY). A start is a passive
run and reads no budget, so its tree stays valid; every other key is unchanged. NOORD's starts come from these copies with
noord_starts.py, as before. Days already run with the old limits are refused: they replay at eb22a6ac or earlier.
    python experiments/node_miqp/diagnostics/clean_starts.py STARTS.jsonl OUT.jsonl"""
import json
import sys

from ptid.runs.main_cases import PROBE_BUDGET


def clean(row):
    if any(s.get("days") for s in row["splits"].values()):
        raise SystemExit(f"refused: {row['feeder']} holds a probing day, not a start")
    if row.get("noord") or row["budget"].get("cap_day") == 0:
        raise SystemExit(f"refused: {row['feeder']} is a NOORD copy; clean the proposed day's start")
    return dict(row, budget=dict(zip(("homes", "cap_hour", "cap_day", "value"), PROBE_BUDGET)))


if __name__ == "__main__":
    rows = [clean(json.loads(x)) for x in open(sys.argv[1], encoding="utf-8") if x.strip()]
    with open(sys.argv[2], "w", encoding="utf-8", newline="\n") as out:
        out.writelines(json.dumps(r)+"\n" for r in rows)
    print(f"{len(rows)} starts -> {sys.argv[2]}")
