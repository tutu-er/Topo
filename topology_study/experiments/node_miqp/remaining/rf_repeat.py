"""The passive real-feeder runs that the R-hat solver fault touched, again with the repaired solver (P3/NOTE_RHAT.md; the user,
2026-12-24: "Repair and repeat"), and the final check of both repaired groups (RFR, EDP3) of the queue.

  run DIR KEY BASE.jsonl      one run of diagnostics/real_feeders.py (KEY as there, F34|0|8|PROP), rhat_repair installed: the same
                              function, limits, run budget and data check as the stored run; only the builders' input can differ
  final GROUPDIR PLAN.json    jobs.py's check of a finished group; then every run that starts from a data set found wrong must
                              have repaired it (its log says so), and the probing days that needed a repair are counted
  merge RF GROUPDIR OUT       the stored passive rows with the 18 repeated ones in place of theirs (OUT/rows.jsonl, OUT/tuned.jsonl),
                              for real_feeders.py read; the stored folder RF stays as it is

Needs PIPE_REPAIR=1 (edp_span16.py). Exits 3 when the data or the settings are wrong, as jobs.py."""

import json
import os
import sys
import time
import traceback
from pathlib import Path

import jobs

# the data sets whose R-hat was wrong: 42 of 42 passive ones checked at 8, 12 and 16 days, 28 of 28 at 5 and 6 days
PASSIVE = tuple(("F34", k, d) for k in (0, 1) for d in (8, 12, 16))+(("F95", 0, 8), ("F95", 1, 8), ("F83", 1, 12))
SAYS = "R-HAT REPAIRED"


def run(D, key, base):
    import real_feeders as RF
    import rhat_repair
    from ptid.method import builders
    x, k, d, arm = key.split("|")
    j = (x, int(k), int(d), arm)
    jobs.need(j[:3] in PASSIVE and arm in RF.ARMS, f"refused: {key}")
    jobs.need(not os.environ.get("PTID_ETA_HOURS") and os.environ.get("PTID_PENALTY") == "p2", "the penalty's settings")
    rhat_repair.install()
    jobs.need(builders._repair, "no repair")
    if (D/"row.json").exists():
        return ["row.json"]
    B, _ = RF.load_base(base)
    t = time.time()
    row = RF.solve(j, B[RF.case_id(*j[:3])]["fingerprint"])
    jobs.need(row["feeder"]["start"] == B[RF.case_id(*j[:3])]["start"], "another start day")
    jobs.save(D/"row.json", dict(row, wall=time.time()-t, repaired=True))
    return ["row.json"]


def final(D, plan):
    jobs.final(D, plan)
    n = dict(start=0, day=0, days=0)
    for j in json.loads(Path(plan).read_text())["jobs"]:
        J, day = D/"jobs"/j["id"], j["cmd"][3] == "day"
        said = any(SAYS in p.read_text(encoding="utf-8", errors="replace") for p in J.glob("*.log"))
        jobs.need(day or said, f"{j['id']}: its first data set is a wrong one, but no repair is in its log")
        n["start"] += not day
        n["days"] += day
        n["day"] += day and said
    print(f"REPAIR CHECK PASSED: {n['start']} runs repaired their R-hat; {n['day']} of {n['days']} probing days needed it")


def merge(rf, group, out):
    import real_feeders as RF
    jobs.need((group/"PASSED").exists(), f"{group} has not passed")
    old = {r["key"]: r for r in jobs.rows(rf/"rows.jsonl")}
    new = [json.loads(p.read_text()) for p in sorted(group.glob("jobs/*/row.json"))]
    want = {f"{x}|{k}|{d}|{arm}" for x, k, d in PASSIVE for arm in ("PROP", "SB")}
    jobs.need({r["key"] for r in new} == want and len(new) == len(want), "not the 18 runs")
    for r in new:
        o = old[r["key"]]
        jobs.need(r["repaired"] and not o.get("repaired") and r["feeder"] == o["feeder"] and RF.same_data(r["fingerprint"], o["fingerprint"])
                  and r["penalty"] == o["penalty"] and r["code"]["commit"] == o["code"]["commit"], f"{r['key']}: other data or settings")
        arm = RF.ARMS[r["arm"]]
        lines = lambda T: sorted(tuple(sorted(C)) for C in T)
        moved = [b for b, T in r["builder_trees"].items() if lines(T) != lines(o["builder_trees"][b])]
        print(f"{r['key']:14s} tree {'the same' if lines(r['arms'][arm]['tree']) == lines(o['arms'][arm]['tree']) else 'CHANGED'}, H {o['H']['found']:.2f} -> "
              f"{r['H']['found']:.2f} (truth {r['H']['true']:.2f}); builders changed: {', '.join(moved) or 'none'}")
        old[r["key"]] = r
    tuned = {t["key"]: t for t in jobs.rows(rf/"tuned.jsonl")}
    tuned.update({r["key"]: dict(key=r["key"], tol=RF.TOL, tuned_builders=r["tuned_builders"]) for r in new if r["arm"] == "SB"})
    out.mkdir(parents=True, exist_ok=True)
    for f, X in (("rows.jsonl", old), ("tuned.jsonl", tuned)):
        (out/f).write_text("".join(json.dumps(r)+"\n" for r in X.values()), encoding="utf-8")
    print(f"{len(old)} rows, {len(new)} of them repeated; {len(tuned)} tuned")


def main(a):
    try:
        if a[0] == "merge":
            return merge(*map(Path, a[1:]))
        if a[0] == "final":
            return final(Path(a[1]), a[2])
        D, t = Path(a[1]), time.time()
        jobs.need(a[0] == "run" and os.environ.get("PIPE_REPAIR") == "1", "not a repaired run")
        D.mkdir(parents=True, exist_ok=True)
        out = run(D, a[2], a[3])
        jobs.save(D/"done.json", dict(job=D.name, commit=jobs.PIN, outputs={x: jobs.sha(D/x) for x in out}, seconds=time.time()-t))
    except jobs.Wrong as e:
        print(f"WRONG: {e}", flush=True)
        return 3
    except AssertionError:
        traceback.print_exc()
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
