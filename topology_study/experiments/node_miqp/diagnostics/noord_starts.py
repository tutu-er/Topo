"""NOORD's starts (P0, 2026-12-18; E3 / C3b, the no-order control, registered in EXPERIMENTS.md before any NOORD
row): copies of the proposed day's start rows (e.g. starts_WG_s8186.jsonl) with the daily budget 0, so that day_replay
replays the same probing day with no order in any hour (probe_cert.probe_day: min(cap_hour, cap_day - spent) = 0, so
neither eq. 15's order nor any baseline runs; scoring, the leader, the question rebuilds, the world's hours and the day's
end run as in the proposed day). Each copy changes budget.cap_day to 0 and adds noord = true; nothing else (asserted).
A row whose case seed is above 92 is refused (the confirmation seeds are not touched). --feeders A,B keeps the rows
whose feeder name holds one of them (as day_replay's FEEDER list). An OUT that exists already is refused before
anything is read (never overwritten: give each copy its own new file). Every copy is made before OUT is created, so a
refused row (a seed above 92, a row without a budget, a failed assertion) or a selection with no row writes nothing;
OUT is then created exclusively (a file made since the check is not overwritten either) and removed again if the write
fails, so no partial OUT is left to block a retry or to be read as the full copy.

Run from topology_study:
    python -B experiments/node_miqp/diagnostics/noord_starts.py STARTS.jsonl OUT.jsonl [--feeders NAME,...]
then
    PTID_ETA_HOURS=120 python -B experiments/node_miqp/diagnostics/day_replay.py OUT.jsonl X5_NOORD.jsonl W 1 all \
        START_CLIMB=0,SWITCH_CLIMB=0 --arm VAL0
    python -B experiments/node_miqp/diagnostics/noord_check.py X5_NOORD.jsonl [--live]
    python -B experiments/node_miqp/diagnostics/participants_check.py X5_NOORD.jsonl --no-orders
"""
import json
import re
import sys
from pathlib import Path

MAX_SEED = 92                                   # development seeds only (93, 94 and above are never touched here)


def seed_of(name):
    """The case seed of a feeder name (..._s81), or None."""
    m = re.search(r"_s(\d+)$", name)
    return None if m is None else int(m.group(1))


def noord(row):
    """The NOORD copy of a start row: cap_day 0 and noord true, every other key as it was."""
    seed = seed_of(row["feeder"])
    if seed is not None and seed > MAX_SEED:
        raise SystemExit(f"{row['feeder']}: seed {seed} is above {MAX_SEED} (not a development case)")
    out = dict(row, budget=dict(row["budget"], cap_day=0.), noord=True)
    assert {k: v for k, v in out.items() if k not in ("budget", "noord")} == {k: v for k, v in row.items()
                                                                              if k not in ("budget", "noord")}
    assert {k: v for k, v in out["budget"].items() if k != "cap_day"} == {k: v for k, v in row["budget"].items()
                                                                         if k != "cap_day"}
    return out


def main(argv):
    only = None
    if "--feeders" in argv:
        i = argv.index("--feeders")
        only, argv = argv[i+1].split(","), argv[:i]+argv[i+2:]
    src, out = Path(argv[0]), Path(argv[1])
    assert src.resolve() != out.resolve(), "OUT must differ from STARTS"
    if out.exists():                            # never overwrite (the merge critic's P0-8): one new file per copy
        raise SystemExit(f"NOORD STARTS REFUSED: {out} exists (never overwritten; give a new OUT)")
    rows = [json.loads(line) for line in src.read_text(encoding="utf-8").splitlines() if line.strip()]
    rows = [r for r in rows if only is None or any(x in r["feeder"] for x in only)]
    if not rows:
        raise SystemExit(f"NOORD STARTS REFUSED: no row of {src}" + (f" matches --feeders {','.join(only)}" if only
                                                                     else "") + " (nothing written)")
    names = [r["feeder"] for r in rows]
    assert len(names) == len(set(names)), "a case appears twice in STARTS"
    text = "".join(json.dumps(noord(r))+"\n" for r in rows)     # every refusal comes before OUT exists
    try:
        g = open(out, "x", encoding="utf-8")       # exclusive: never overwrites a file made since the check
    except FileExistsError:
        raise SystemExit(f"NOORD STARTS REFUSED: {out} exists (never overwritten; give a new OUT)") from None
    try:
        with g:
            g.write(text)
    except BaseException:
        out.unlink()                                # no partial OUT
        raise
    print(f"{len(rows)} NOORD starts (cap_day 0) -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
