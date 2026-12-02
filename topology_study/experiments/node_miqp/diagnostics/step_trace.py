"""What in Algorithm 1 makes it succeed? (the user, 2026-12-02: "check what really matters in the success
procedure"; and the test of Algorithm 1 without labels and anchors, arm N.) For each (case, arm), Algorithm 1 as
main_cases runs it (mid limits), with the tree after every step: the first solve; in each round the anchored solve,
pricing (node MIQP at wide nodes) and the swaps; the final tree; prune; the decided tree. Per step: right path, behind
cabinet lines, cabinet lines present / blocked by a crossing line, crossing and extra lines, F1, H - H(true). Per round:
anchors, the solve's status and gap, lines priced in, swaps, the stop reason. Every solver call is logged with its
Gurobi status (vote_check.audit). Run from topology_study:
    python -B experiments/node_miqp/diagnostics/step_trace.py OUT WORKERS ARMS CASE [CASE ...]   (CASE: e.g. A1_0, seed 81)
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))


def measures(f, model, T, h_true):
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import grouping_f1, score
    T = [tuple(C) for C in canonical([tuple(C) for C in T])]
    true = set(map(tuple, f.truth()[0]))
    cross = lambda C, R: set(C) & set(R) and not set(C) <= set(R) and not set(R) <= set(C)
    behind = sorted({i for rl in f.root_lines() for i in rl})
    cabs = [tuple(rl) for rl in f.root_lines()]
    return dict(lines=len(T), right=mc.right_paths(T, f)[0]/f.n,
                behind=mc.right_paths(T, f, behind)[0]/max(len(behind), 1),
                cabinets=sum(L in set(T) for L in cabs),
                blocked=sum(L not in set(T) and any(cross(C, L) for C in T) for L in cabs), of=len(cabs),
                crossing=sum(any(cross(C, R) for R in true) for C in T), extra=len(set(T)-true),
                f1=grouping_f1(T, list(true)), dH=score(model, T)-h_true)


def job(case, arm):
    from vote_check import audit
    from ptid.method.identify import identify
    from ptid.runs import main_cases as mc
    from ptid.runs.node_probe2 import decided
    from ptid.runs.node_study import Simulator, model_of, score
    calls = audit()
    layout, draw = case.split("_")
    f = mc.make_main(layout, 81, int(draw), "dev")
    data = Simulator(f).history()
    model, _ = model_of(data)
    h_true = score(model, f.truth()[0])
    st = mc.arm_settings(mc.limits("mid"))[arm]
    t0 = time.perf_counter()
    out = identify(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"], st)
    seconds = time.perf_counter()-t0
    steps = [("first solve", out["first"]["tree"])]
    rounds = []
    for x in out["rounds"]:
        for k in ("solve", "price", "swap"):
            if k in x.get("trees", {}):
                steps.append((f"round {x['round']} {k}", x["trees"][k]))
        s, p = x.get("solve", {}), x.get("price", {})
        rounds.append(dict(round=x["round"], anchors=x.get("anchors"), labels=x.get("labels"),
                           solve_status=s.get("status"), gap_closed=s.get("gap_closed"), priced=len(p.get("added", [])),
                           price_certified=p.get("certified"), swaps=len(x.get("swap", {}).get("swaps", []))))
    final = [tuple(g) for g in out["tree"]]
    steps.append(("final", final))
    pruned = mc.prune(model, final)[0] if mc.PRUNE else final
    steps.append(("prune", pruned))
    steps.append(("decided", decided(model, pruned)[0]))
    return dict(feeder=f.name, arm=arm, seconds=round(seconds), stop=out["stop"],
                steps=[dict(step=k, **measures(f, model, T, h_true)) for k, T in steps], rounds=rounds,
                calls=Counter(f"{c['kind']}: {c['status']}" for c in calls),
                time_limited_seconds=round(sum(c["seconds"] for c in calls if c["status"] == "time limit")))


if __name__ == "__main__":
    from ptid.runs.node_study import read_rows, write_row
    out, workers, arms, cases = Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3].split(","), sys.argv[4:]
    done = {(r["feeder"], r["arm"]) for r in read_rows(out)}
    todo = [(c, a) for c in cases for a in arms if not any(r[1] == a and f"_{c}_" in r[0] for r in done)]
    print(f"{len(todo)} runs -> {out}", flush=True)
    with ProcessPoolExecutor(workers) as pool:
        for j in as_completed([pool.submit(job, c, a) for c, a in todo]):
            r = j.result()
            write_row(out, r)
            print(f"{r['feeder'].replace('main_edp_dev_', '')} {r['arm']} ({r['seconds']/60:.0f} min, {r['stop']}): "
                  + " | ".join(f"{s['step']}: {100*s['right']:.0f}% cab {s['cabinets']}/{s['of']} blk {s['blocked']} "
                               f"x{s['crossing']} dH {s['dH']:+.0f}" for s in r["steps"])
                  + f" || calls {dict(r['calls'])}", flush=True)
