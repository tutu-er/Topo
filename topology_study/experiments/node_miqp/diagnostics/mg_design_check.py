"""Design check of the M layouts (microgrid PCC nodes, main_cases.DERS["mg"]): per (layout, draw), 8 passive days, the
TRUE tree. Per cabinet line: its evidence (H without it - H), the nine builders that hold it, and the weakest one-meter
moves across it (meter, gap, single connection, microgrid, its order room in kW). Per open one-meter question (gap
below m): the day's expected evidence from the microgrids' orders (probe_cert.day_estimate) against its shortfall.
Arguments: layouts, seeds, workers, DERS variants, passive days (8, or 7 where the 7 + 1 rung starts).
Also the feeder's net power and voltage range. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/mg_design_check.py M1,M2s,M2p 81 3 mg,mg_tou 7 > ...
Runs at commit 71769df or earlier: it reads probe_cert.day_estimate and day_enough, removed from the probing day at OF
(2026-12-19).
"""
from concurrent.futures import ProcessPoolExecutor
import dataclasses
import json
import sys
import time

import numpy as np

from ptid.method.builders import NAMES, builder_trees
from ptid.method.sets import canonical
from ptid.runs import main_cases as mc, probe_cert as P
from ptid.runs.node_probe import participants
from ptid.runs.node_probe2 import meter_moves
from ptid.runs.node_study import BASE_KW, M, Simulator, model_of, score


def job(args):
    layout, draw, seed, der, days = args
    t0 = time.time()
    mc.probe_settings((12, 2000, 30000, 20000))
    f = mc.make_main(layout, seed, draw, "dev")
    if der:
        f = dataclasses.replace(f, der=der)
    sim = Simulator(f)
    data = sim.hours(0, 24*days)
    model, _ = model_of(data)
    n, true = f.n, canonical(f.truth()[0])
    h0, singles = score(model, true), set(f.singles())
    is_mg = f.mg()[0] if f.der else np.zeros(n, bool)
    room = f.mg_room() if f.der else np.zeros(n)
    up, down = participants(f)
    trees = builder_trees(data["P"], data["Q"], data["Y"], data["V0sq"], None)
    v = np.sqrt(np.maximum(data["V0sq"][:, None]-data["Y"], 0.))
    total = data["P"].sum(1)*BASE_KW
    out = dict(layout=layout, draw=draw, seed=seed, der=f.der, days=days, n=n, mg=int(is_mg.sum()), singles=sorted(singles),
               net_kw=[round(float(total.mean()), 1), round(float(total.min()), 1), round(float(total.max()), 1)],
               v_pu=[round(float(v.min()), 4), round(float(v.max()), 4)], lines=[])
    cap = P.order_cap(data)
    for L in f.root_lines():
        moves = meter_moves(model, true, n, cross=L)
        weak = sorted((g, i, T) for i, (g, _, T) in moves.items())[:5]
        line = dict(size=len(L), evidence=round(score(model, [C for C in true if C != L])-h0, 1),
                    builders=[b for b, t in zip(NAMES, trees) if L in set(map(tuple, t))], weak=[])
        for g, i, T in weak:
            w = dict(meter=int(i), gap=round(float(g), 2), single=i in singles, mg=bool(is_mg[i]),
                     room_kw=round(float(room[i]), 2))
            if g < M:
                k = f"meter {i}"
                E = P.day_estimate(model, {"T": true, k: T}, "T", k, float(g), data, 24*days, up, down, cap, 2000.)
                w.update(day_evidence=round(E, 2), shortfall=round(M-float(g), 2), closes=P.day_enough(E, M-g))
            line["weak"].append(w)
        out["lines"].append(line)
    out["seconds"] = round(time.time()-t0)
    return out


if __name__ == "__main__":
    layouts = sys.argv[1].split(",") if len(sys.argv) > 1 else ("M1", "M2s", "M2p")
    seeds = tuple(int(s) for s in sys.argv[2].split(",")) if len(sys.argv) > 2 else (81,)
    ders = sys.argv[4].split(",") if len(sys.argv) > 4 else ("",)         # DERS variants ("" = the layout's)
    days = int(sys.argv[5]) if len(sys.argv) > 5 else 8                   # passive days (7: where 7 + 1 starts)
    jobs = [(lay, d, s, der, days) for der in ders for s in seeds for lay in layouts for d in (0, 1)]
    with ProcessPoolExecutor(int(sys.argv[3]) if len(sys.argv) > 3 else 3) as pool:
        for r in pool.map(job, jobs):
            print(json.dumps(r), flush=True)
