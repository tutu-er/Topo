"""One more ladder rung for the main cases (the user, 2026-12-01: "the results are too strong ... test the 6+1 case"):
probe_cert.split_rung(f, K, days=DAYS) for every evaluation, Algorithm 1 on the first 8 - K days and then DAYS probing
days; K = 2, DAYS = 1 is 6 + 1, compared with 7 passive days (the ladder's "1 start"). Writes one row per evaluation,
{"feeder", "extra_split": true, "splits": {K: ...}, budget}, which ladder_accuracy.py merges with the evaluation's
ladder row. Longest first. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/extra_split.py LAYOUTS SEEDS POOL PER_SEED K DAYS OUT WORKERS
e.g. ... extra_split.py M1,M2s,M2p,M0 81 dev 2 2 1 ~/runs/mg_bal81_6p1.jsonl 8
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import sys
import time

from ptid.runs import main_cases as mc, probe_cert as P
from ptid.runs.node_study import read_rows, write_row

BUDGET = (12, 2000, 30000, 20000)


def job(f, k, days):
    mc.probe_settings(BUDGET)
    t0 = time.perf_counter()
    split = P.split_rung(f, k, days=days)
    homes, hour, day, value = BUDGET
    return dict(feeder=f.name, extra_split=True, splits={str(k): split}, seconds=time.perf_counter()-t0,
                budget=dict(homes=homes, cap_hour=hour, cap_day=day, value=value), refit_settings=mc.PROBE_LIMITS,
                switches=[])


if __name__ == "__main__":
    layouts, seeds, pool, per_seed, k, days, out, workers = sys.argv[1:9]
    out = Path(out)
    done = {r["feeder"] for r in read_rows(out)}
    todo = [f for f in mc.instances(tuple(int(s) for s in seeds.split(",")), layouts=tuple(layouts.split(",")),
                                    pool=pool, per_seed=int(per_seed)) if f.name not in done]
    todo.sort(key=lambda f: -f.n)
    print(f"{len(todo)} evaluations, split {k} with {days} probing day(s) -> {out}", flush=True)
    with ProcessPoolExecutor(int(workers)) as ex:
        for j in as_completed([ex.submit(job, f, int(k), int(days)) for f in todo]):
            r = j.result()
            write_row(out, r)
            S = r["splits"][k]
            d = S["days"][-1]
            print(f"{r['feeder']}: start found {S['start']['found']}; day {len(S['days'])} found {d['found']} "
                  f"certified {d['certified']} wrong {d['wrong']} {d['cost']:.0f} CNY; {r['seconds']/60:.0f} min",
                  flush=True)
