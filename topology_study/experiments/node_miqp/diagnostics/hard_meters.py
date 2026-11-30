"""Which meters block the one-meter check of the cabinet lines, in the three main cases, and what larger single
connections change. Per (layout, draw, single_scale): 8 passive days, the TRUE tree; per cabinet line its true
evidence, the builders holding it, and the weakest one-meter moves across it."""
from concurrent.futures import ProcessPoolExecutor
import dataclasses
import json
import sys
import time

import numpy as np

from ptid.method.builders import NAMES, builder_trees
from ptid.method.sets import canonical
from ptid.runs import main_cases as mc
from ptid.runs.node_probe import participants
from ptid.runs.node_probe2 import meter_moves
from ptid.runs.node_study import BASE_KW, Simulator, model_of, score


def job(args):
    layout, draw, scale = args
    t0 = time.time()
    f = dataclasses.replace(mc.make_main(layout, 81, draw, "dev"), single_scale=scale)
    data = Simulator(f).history()
    model, _ = model_of(data)
    n, true = f.n, canonical(f.truth()[0])
    h0 = score(model, true)
    kw = data["P"].mean(0)*BASE_KW
    up, _ = participants(f)
    singles = set(f.singles())
    trees = builder_trees(data["P"], data["Q"], data["Y"], data["V0sq"], None)
    out = dict(layout=layout, draw=draw, scale=scale, n=n, singles=sorted(singles), lines=[])
    for L in f.root_lines():
        inside = set(L)
        moves = meter_moves(model, true, n, cross=L)
        weak = sorted((g, i) for i, (g, _, _) in moves.items())[:6]
        out["lines"].append(dict(size=len(L), evidence=score(model, [C for C in true if C != L])-h0,
                                 builders=[b for b, t in zip(NAMES, trees) if L in set(map(tuple, t))],
                                 weak=[dict(meter=i, gap=round(g, 2), single=i in singles, inside=i in inside,
                                            kw=round(float(kw[i]), 2), participant=bool(up[i] > 0)) for g, i in weak]))
    out["seconds"] = time.time()-t0
    return out


if __name__ == "__main__":
    scales = tuple(float(s) for s in sys.argv[1].split(",")) if len(sys.argv) > 1 else (1., 3., 5.)
    jobs = [(lay, d, s) for s in scales for lay in ("A1", "A2s2", "A2p") for d in (0, 1)]
    with ProcessPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 4) as pool:
        for r in pool.map(job, jobs):
            print(json.dumps(r), flush=True)
