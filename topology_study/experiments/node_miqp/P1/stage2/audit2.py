"""Verify all new days against the paired inputs and their own delivery histories."""
import json
from pathlib import Path
import sys

from stage2 import JOBS, NAMES
from audit_days import audit_day, check, near, prop_cap, rows
from noise_gate import digest, replay


def main(root):
    plans = rows(root/"plan.jsonl")
    prop = {r["feeder"]:r for r in plans}
    check(len(plans)==80 and set(prop)==set(NAMES.values()), "scope")
    caps = {name:prop_cap(r) for name,r in prop.items()}
    streams = {name:digest(replay(r)[0]) for name,r in prop.items()}
    expected = {(NAMES[s],rule,rep) for rule,rep,s in JOBS.values()}
    check(len(expected)==640, "baseline scope")
    for filename in ("day.jsonl","end.json","done.json"):
        got = {p.parent.name for p in (root/"jobs").glob("*/"+filename)}
        check(got == set(JOBS), f"missing or extra {filename}: {got ^ set(JOBS)}")
    for job,(rule,rep,short) in JOBS.items():
        path = root/"jobs"/job
        name = NAMES[short]
        try:
            r, = rows(path/"day.jsonl")
            audit_day(r,prop[name],caps[name],rule,rep)
            end = json.loads((path/"end.json").read_bytes())
            check(set(end)=={name} and "D" in end[name]["trees"],"missing DUAL")
            check(digest(replay(r)[0])==streams[name],"different exogenous series, initial state or noise")
        except Exception as exc:
            raise ValueError(f"{job}: {exc}") from exc
    seen = set()
    for entry in json.loads((root/"of.json").read_bytes()):
        key = (entry["feeder"],entry["rule"],entry["rep"])
        check(key in expected and key not in seen and entry["hours"]==24 and entry["split"]=="1",str(key))
        seen.add(key)
        near(f"{key} OF cap",entry["cap_kw"],caps[key[0]])
        for k in ("settled","target","carry","unspent"):
            near(f"{key} OF {k} drift",entry["drift"][k],0.,1e-6)
    check(seen==expected,"incomplete OF records")
    print(f"AUDIT PASSED: {len(seen)} days, {24*len(seen)} hours, DUAL, cap, settlement, delivery and noise")


if __name__=="__main__":
    main(Path(sys.argv[1]))
