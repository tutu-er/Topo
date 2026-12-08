"""E15 day-end sensitivity (2026-12-07; the user: "Yes, run it", after the analysis in EXPERIMENTS.md that the day's end
returns worse trees than its own data support). A labelled sensitivity, not the frozen method.

With one probing day, the end rules do not change the day's orders, so each logged 5 + 1 day is not re-probed: its data
are rebuilt from the logged orders (probe_cert.rebuild_day, the row's world), and the end of the day is redone from
its logged climbed leader (targets["climbed"]) as node_probe2.refit does it, in four ways:
    frozen     the registered end: the pruned, decided leader is kept unless Algorithm 1's rerun beats it by m
               (KEEP_MARGIN = m). Must reproduce the logged day tree (the check).
    margin0    the same with margin 0: whichever of the two scores better by H.
    noprune    margin 0, and the leader is not pruned with the wide-node price (still finished and decided); Algorithm
               1's rerun is as Algorithm 1 makes it (pruned, decided).
    fresh      Algorithm 1's rerun alone (no leader).
Each tree's MAST (meters kept), extra lines and H on the 5 + 1 data. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/e15_day_end.py OUT.jsonl WORKERS PROBE_ROWS... --base BASE_ROWS...
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import sys
import time

sys.path.insert(0, "experiments/node_miqp/diagnostics")


def job(p, base):
    from day_replay import settings_of
    from ptid.method import mast
    from ptid.method.identify import identify
    from ptid.method.sets import laminar
    from ptid.runs import households, main_cases as mc, node_probe2 as N, probe_cert as P
    from ptid.runs.node_study import Simulator, model_of, score
    t0 = time.perf_counter()
    settings_of(p)
    f = mc.case_of(base["feeder"])
    S = p["splits"]["1"]
    d = S["days"][-1]
    sim = Simulator(f)
    start = f.hours-24
    data = P.rebuild_day(f, sim, sim.hours(0, start), start, d["hourly"], households.kind_of(S.get("switches")))
    out = identify(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"], N.ST)
    model, _ = model_of(data, load=out["gate"]["load"])
    first = out["lines"] if out["gate"]["load"] else out["tree"]
    fresh, _ = N.finish(model, [tuple(g) for g in first], N.ST.node_seconds)
    if N.PRUNE_DAYS:
        fresh = mc.prune(model, fresh)[0]
    fresh = N.decided(model, fresh)[0] if N.DECIDED else fresh
    old, _ = N.finish(model, N.on_leaves([tuple(C) for C in d["targets"]["climbed"]], model), N.ST.node_seconds,
                      N.PREV_POLISH)
    unpruned = N.decided(model, old)[0] if N.DECIDED else old
    pruned = mc.prune(model, old)[0] if N.PRUNE_DAYS else old
    pruned = N.decided(model, pruned)[0] if N.DECIDED else pruned
    h = lambda t: float(score(model, [tuple(C) for C in t]))
    trees = dict(frozen=pruned if h(pruned) <= h(fresh)+N.KEEP_MARGIN else fresh,
                 margin0=pruned if h(pruned) <= h(fresh) else fresh,
                 noprune=unpruned if h(unpruned) <= h(fresh) else fresh,
                 fresh=fresh, leader_pruned=pruned, leader_unpruned=unpruned, logged=d["tree"])
    truth = [list(C) for C in f.truth()[0]]
    T = {tuple(sorted(C)) for C in truth}
    res = {}
    for k, t in trees.items():
        t = [list(C) for C in t]
        res[k] = dict(tree=t, kept=f.n-mast.metrics(t, truth, f.n)["mast_distance"] if laminar([tuple(C) for C in t])
                      else None, extra=len({tuple(sorted(C)) for C in t if 1 < len(C) < f.n}-T), H=h(t))
    same = {tuple(sorted(C)) for C in trees["frozen"]} == {tuple(sorted(C)) for C in d["tree"]}
    return dict(feeder=p["feeder"], n=f.n, keep_margin=N.KEEP_MARGIN, prune=N.PRUNE_DAYS, decided=N.DECIDED,
                frozen_reproduces_logged=same, x6=base["arms"]["X240"]["tree"], trees=res,
                seconds=time.perf_counter()-t0)


def main():
    from ptid.runs.node_study import read_rows
    args = sys.argv[1:]
    out, workers = args[0], int(args[1])
    cut = args.index("--base")
    probes = [json.loads(line) for path in args[2:cut] for line in open(path)]
    base = {r["feeder"]["name"]: r for path in args[cut+1:] for r in read_rows(path)}
    done = set()
    try:
        done = {json.loads(line)["feeder"] for line in open(out)}
    except FileNotFoundError:
        pass
    todo = [p for p in probes if p["feeder"] not in done and p["feeder"] in base]
    print(f"{len(todo)} days to redo ({len(done)} done) -> {out}", flush=True)
    with ProcessPoolExecutor(workers) as ex:
        jobs = {ex.submit(job, p, base[p["feeder"]]): p["feeder"] for p in todo}
        for j in as_completed(jobs):
            try:
                r = j.result()
            except Exception as e:                  # noqa: BLE001 (a failed case is reported, the rest go on)
                print(f"FAILED {jobs[j]}: {e!r}", flush=True)
                continue
            with open(out, "a") as fh:
                fh.write(json.dumps(r)+"\n")
            t = r["trees"]
            print(f"{r['feeder']}: reproduces {r['frozen_reproduces_logged']}; kept frozen {t['frozen']['kept']}, "
                  f"margin0 {t['margin0']['kept']}, noprune {t['noprune']['kept']}, fresh {t['fresh']['kept']}; "
                  f"{r['seconds']/60:.0f} min", flush=True)


if __name__ == "__main__":
    main()
