"""Design check for locally balanced microgrids (main_cases.DERS["mg_balanced"], 2026-11-30, night): does a setting leave
room for probing, as A does? Per (layout, draw, DER setting), `days` passive days, the TRUE tree T:
  - each true line's passive evidence, H(T without it) - H(T); the decided tree of T (node_probe2.decided) and its meters
    with the right path: what passive data alone can support even with a perfect search;
  - for each true line below m: one probing day's expected evidence from the participants' best orders for that line
    (probe_cert.day_estimate, the cap of probe_cert.order_cap) against one passive day's (24 x the passive rate), and
    whether the day reaches m with 95% confidence (probe_cert.day_enough);
  - the PCC exchange: mean |P| per meter, and the hour's order cap.
DER setting "" is the A twin (plain homes, the same customers and days). Run from topology_study:
    python -B experiments/node_miqp/diagnostics/balance_design_check.py M1,M2s,M2p,M0 81 3 ,mg_today,mg_balanced 8 >> OUT
Runs at commit 71769df or earlier: it reads probe_cert.day_estimate, day_enough and passive_rate, removed from the
probing day at OF (2026-12-19).
"""
from concurrent.futures import ProcessPoolExecutor
import dataclasses
import json
import sys

import numpy as np

from ptid.method.sets import canonical
from ptid.runs import main_cases as mc, node_probe2, probe_cert as P
from ptid.runs.node_probe import participants
from ptid.runs.node_study import BASE_KW, M, Simulator, model_of, score


def path(tree, i):
    return frozenset(tuple(sorted(C)) for C in tree if i in C)


def job(args):
    layout, draw, seed, der, days = args
    mc.probe_settings((12, 2000, 30000, 20000))
    f = dataclasses.replace(mc.make_main(layout, seed, draw, "dev"), der=der)
    data = Simulator(f).hours(0, 24*days)
    model, _ = model_of(data)
    T = canonical(f.truth()[0])
    h0 = score(model, T)
    ev = {C: score(model, canonical(D for D in T if D != C))-h0 for C in T}
    dec, dropped = node_probe2.decided(model, T)
    right = sum(path(dec, i) == path(T, i) for i in range(f.n))
    up, down = participants(f)
    cap = P.order_cap(data, f)
    weak = []
    for C in sorted((C for C in T if ev[C] < M), key=lambda C: ev[C]):
        trees = {"T": T, "k": canonical(D for D in T if D != C)}
        e_probe = P.day_estimate(model, trees, "T", "k", ev[C], data, 24*days, up, down, cap, 2000.)
        e_pass = 24*P.passive_rate(model, trees, "T", ["k"], data, 24*days)["k"]
        weak.append(dict(size=len(C), evidence=round(ev[C], 2), flexible=int(sum(up[i] > 0 for i in C)),
                         probe_day=round(e_probe, 2), passive_day=round(e_pass, 2),
                         answered=P.day_enough(e_probe, M-ev[C])))
    return dict(feeder=f.name, der=der or "A twin", days=days, lines=len(T), weak=weak, right=right, n=f.n,
                dropped=len(dropped), mean_abs_kw=round(float(np.abs(data["P"]).mean())*BASE_KW, 2),
                cap_kw=round(cap*BASE_KW, 1), room_kw=round(float(up.sum())*BASE_KW, 1))


if __name__ == "__main__":
    layouts, seed, workers, ders, days = sys.argv[1].split(","), int(sys.argv[2]), int(sys.argv[3]), \
        sys.argv[4].split(","), int(sys.argv[5])
    jobs = [(L, d, seed, der, days) for L in layouts for d in (0, 1) for der in ders]
    with ProcessPoolExecutor(workers) as pool:
        for out in pool.map(job, jobs):
            print(json.dumps(out), flush=True)
