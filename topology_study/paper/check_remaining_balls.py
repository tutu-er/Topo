"""Check two-meter alternatives on the 72 other passive development inputs.

Use the same check as check_two_meter_ball.py, with disjoint selection.
From topology_study, after check_price_limits.py:
  python -B paper/check_remaining_balls.py --data-root ROOT --limits FILE --output new.json

Single-threaded BLAS is recommended. The optional worker count is for
independent evaluations, not for concurrent optimisations of an estimate.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
import time

import numba
import numpy as np

from check_cabinet_derivations import feeder, initialise_inputs, rows
import check_fixed_scores as scores
import check_passive_replication as passive
import check_price_limits as limits
import check_reference_pruning as pruning
import check_two_meter_ball as ball


def evaluate(item):
    entry, record, digest = item
    f = feeder(entry)
    obs,*detail = passive.history(f)
    assert scores.obs_hash(obs)==digest
    inp,_ = passive.prep(f,obs,*detail)
    result = ball.review(inp,record)
    result["digest"] = digest
    return result


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("data-root","limits","output"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--progress",type=Path)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    for path in (args.output,args.progress):
        if path and path.exists():
            raise FileExistsError(path)
    initialise_inputs(args.data_root)
    stage = json.loads(args.limits.read_bytes())
    assert stage["script_sha256"]==pruning.sha(limits.__file__)
    focus = {r["case"]:r for r in stage["limits"]["extended"]["exclusions"] if r["loss"]<2}
    digests = {q["case"]:q["digest"] for q in stage["cases"]}
    work = []
    for days in (6,8):
        for _,entry in sorted(rows(f"phaseM/xd_{days}d").items()):
            f = feeder(entry)
            key = ("eight " if days==8 else "")+f.label.removeprefix("edp_dev_")+f" s{f.seed}"
            if key in focus:
                work.append((entry,focus.pop(key),digests[key]))
    assert not focus and len(work)==72
    work.sort(key=lambda t:-t[1]["n"])
    start = time.perf_counter()
    results = {}
    with ProcessPoolExecutor(max_workers=args.workers,initializer=initialise_inputs,
                             initargs=(args.data_root,)) as pool:
        futures = [pool.submit(evaluate,item) for item in work]
        for task in as_completed(futures):
            z = task.result()
            results[z["case"]] = z
            if args.progress:
                with args.progress.open("a",encoding="utf8") as s:
                    print(json.dumps(z,default=lambda a:a.item(),allow_nan=False),file=s)
            print("finished",len(results),z["case"],z["radius_one"],z["radius_two"],
                  round(time.perf_counter()-start,2),flush=True)
    assert len(results)==len(work)
    out = [results[rec["case"]] for _,rec,_ in work]
    data = dict(cases=out,seconds=time.perf_counter()-start,workers=args.workers,
                limits_sha256=pruning.sha(args.limits),script_sha256=pruning.sha(__file__),
                ball_sha256=pruning.sha(ball.__file__),numpy=np.__version__,numba=numba.__version__)
    with args.output.open("x",encoding="utf8") as s:
        json.dump(data,s,default=lambda a:a.item(),allow_nan=False)


if __name__ == "__main__":
    main()
