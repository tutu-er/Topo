"""E5 (EXPERIMENTS.md): how often does a wrong place of the unmetered load beat its true place by chance? E8's one wrong
decided place (A2p_1, 10% homes at the cabinet's bus) was a copy, the load between M + s and M, which won by 7.1 with
one noise draw and lost with three others (load_copy_check.py). Here, on the 36 seed-81 E8 twins (A1, M1, A2p; two
draws; the load at the cabinet's bus, a lateral's end or the board; 5% and 10%), each with the meters' noise drawn
DRAWS times (draw 0 as simulated), on the TRUE tree with the load:
  - the rivals: the plain places (load_options) and the copies of every true line (the load between M + s and M);
  - a rival with the same path as the truth (the same lines carry u: the copy of the true place's own line, the load
    partway along that line's cable; for a load at the board, the PCC) is reported apart, since its path is right;
  - true_path_gap: H(best rival with a wrong path) - H(true place); the best wrong copy's and the best wrong plain
    place's gains over the true place (positive: it wins).
A path is decided at margin m when it beats every wrong path by m. The rows give the rate of wrong paths that win by m
and by stricter margins, so the margin for the load's place can be chosen.
Run from topology_study (writes one row per twin and draw):
    python -B experiments/node_miqp/diagnostics/load_copy_calibration.py WORKERS DRAWS OUT.jsonl
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import sys

from ptid.method.identify import load_options
from ptid.method.model import Fitter
from ptid.method.sets import canonical
from ptid.runs import main_cases as mc
from ptid.runs.node_study import Simulator, model_of

SHIFT = 10**6        # hours: each draw reads the meters' noise streams this far apart (load_copy_check.py)


def job(args):
    f, draw = args
    n = f.n
    sim = Simulator(f)
    if draw:
        read = sim.meters.read
        sim.meters.read = lambda hour0, *a, _r=read, _s=draw*SHIFT: _r(hour0+_s, *a)
    model, load = model_of(sim.hours(0, f.hours), load=True)
    true = canonical(f.truth_leaves())
    meter_tree = canonical(tuple(i for i in C if i < n) for C in true if len([i for i in C if i < n]) >= 2)
    plain = {str(D): o for D, o in load_options(meter_tree, n)}
    copies = {}
    for M in meter_tree:                    # the load between M + s and M: M keeps its line, s joins every line above M
        copies[f"copy {M}"] = canonical([(*C, n) if set(M) < set(C) else C for C in meter_tree]+[(*M, n), M])
    options = {**plain, **copies}
    fit = Fitter(model, [C for o in options.values() for C in o]+list(true))
    H = {k: fit.crit(o)*model.N/2 for k, o in options.items()}
    h_true = fit.crit(true)*model.N/2
    src = f.source_lines()
    true_place = str(src[0]) if src else "None"
    others = {k: v for k, v in H.items() if k != true_place and canonical(options[k]) != true}
    # the same path: the copy of the true place's own line (the load partway along that line's cable: the same lines
    # carry u) and, for a load at the board, the PCC (no line carries u in either)
    same = {f"copy {true_place}"} | ({"pcc"} if true_place == "None" else set())
    wrong = {k: v for k, v in others.items() if k not in same}
    best = lambda d: min(d, key=d.get) if d else None
    gain = lambda k: None if k is None else round(h_true-H[k], 3)
    return dict(case=f.name, hidden=list(f.hidden), draw=draw, gate=bool(load), true_place=true_place,
                true_path_gap=None if not wrong else round(min(wrong.values())-h_true, 3),
                wrong_best=best(wrong), wrong_gain=gain(best(wrong)),
                wrong_copy=best({k: v for k, v in wrong.items() if k.startswith("copy")}),
                wrong_copy_gain=gain(best({k: v for k, v in wrong.items() if k.startswith("copy")})),
                wrong_plain=best({k: v for k, v in wrong.items() if not k.startswith("copy")}),
                wrong_plain_gain=gain(best({k: v for k, v in wrong.items() if not k.startswith("copy")})),
                same_path=best({k: v for k, v in others.items() if k in same}),
                same_path_gain=gain(best({k: v for k, v in others.items() if k in same})))


if __name__ == "__main__":
    workers, draws, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    twins = [f for f in mc.hidden_instances((81,), ("A1", "M1", "A2p"), 2, "dev", controls=False)]
    with ProcessPoolExecutor(workers) as pool, open(out, "a", encoding="utf-8") as fh:
        jobs = [pool.submit(job, (f, d)) for d in range(draws) for f in twins]
        for j in as_completed(jobs):
            try:
                row = j.result()
            except Exception as e:                  # every row is reported: a failed job is written as failed
                row = dict(failed=repr(e))
            fh.write(json.dumps(row)+"\n")
            fh.flush()
            print(row, flush=True)
