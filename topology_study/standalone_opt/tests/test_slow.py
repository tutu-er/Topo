"""Real jobs (DESIGN.md 10 test_slow, `-m slow`): OPT's run_point on F12 at 2 + 0 and on SMOKE at 2 + 1, the row's
schema validated and written. No study comparison here (checks 5-7). Minutes each, with Gurobi."""
from __future__ import annotations

import pytest

from opt import cases, options, records, run
from opt.options import PRESETS

pytestmark = pytest.mark.slow
KEYS = {"schema", "key", "case", "point", "x", "k", "eta_hours", "options", "registered", "settings", "climbs",
        "end_rule", "world", "constants", "days", "host", "python", "gurobi", "kernel", "commit", "start", "final",
        "solver", "seconds"}
DAY_KEYS = {"day", "tree", "found", "certified", "targets", "moves", "kept", "undecided", "cost", "settled", "hours",
            "homes", "kwh", "kwh_delivered", "fuse_cut", "rivals", "hourly", "end", "price", "switches", "solver"}


def check_row(row, k):
    assert set(row) == KEYS and row["schema"] == records.SCHEMA and len(row["days"]) == k
    assert row["final"]["accuracy"]["convention"] == cases.CONVENTION and 0. <= row["final"]["accuracy"]["mast"] <= 1.
    for d in row["days"]:
        assert DAY_KEYS <= set(d)
        assert d["price"]["eta_hours"] == d["end"]["price"]["eta_hours"] == row["start"]["price"]["eta_hours"]
    assert set(row["solver"]["by_stage"]) == {"start"} | {f"day{d}.{s}" for d in range(1, k+1) for s in ("hours", "end")}


@pytest.mark.parametrize("case, point, k", [("F12", "2+0", 0), ("SMOKE", "2+1", 1)])
def test_opt_job(case, point, k, tmp_path):
    o = PRESETS["OPT"]
    row = run.run_point(cases.parse(case), point, o)
    check_row(row, k)
    path = tmp_path/records.file_name(cases.parse(case), run.Point.of(point), o)
    records.write_row(path, row)
    assert records.read_rows(tmp_path)[0]["key"] == records.key_of(cases.parse(case), run.Point.of(point), o)
    assert options.from_key(row["options"]["key"]) == o
