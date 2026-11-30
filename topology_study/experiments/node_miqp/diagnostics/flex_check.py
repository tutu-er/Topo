"""Can one probing day settle the single connections' one-meter questions? Per (layout, draw, single_scale,
single_flex_kw): 8 passive days, the TRUE tree as the leader, every one-meter move across a cabinet line that scores
within m as a rival; at 5 hours of the day the order is chosen for all of them together (shortlist-exact, 25% cap,
the main budget) and each rival's expected evidence per hour is reported (q/2: passive and with the order)."""
from concurrent.futures import ProcessPoolExecutor
import dataclasses
import json
import sys
import time
from types import SimpleNamespace

import numpy as np

from ptid.method import probe
from ptid.method.sets import canonical
from ptid.runs import main_cases as mc
from ptid.runs.node_probe import participants
from ptid.runs.node_probe2 import meter_moves
from ptid.runs.node_study import M, Simulator, model_of
from ptid.runs.probe_order_exact import shortlist_exact

HOURS = (3, 9, 13, 19, 21)


def job(args):
    layout, draw, scale, flex, tan = args
    t0 = time.time()
    mc.probe_settings((40, 2000, 30000, 20000))
    f = dataclasses.replace(mc.make_main(layout, 81, draw, "dev"), single_scale=scale, single_flex_kw=flex)
    data = Simulator(f).history()
    model, _ = model_of(data)
    n, true = f.n, canonical(f.truth()[0])
    up, down = participants(f)
    cap = mc.AGG_SHARE*float(data["P"].sum(axis=1).mean())
    singles = set(f.singles())
    rivals = {}
    for L in f.root_lines():
        for i, (g, _, T) in meter_moves(model, true, n, cross=L).items():
            if g < M:
                rivals[f"cabinet {len(L)} meter {i}{'S' if i in singles else ''}"] = (g, T)
    ev = {k: [0., 0.] for k in rivals}
    ordered = {}
    for h in HOURS if rivals else ():
        fc = dict(probe.forecast(data, data["P"], data["Q"], h), tan=tan)
        lead = probe.prediction(model, true, fc)
        pred = {k: probe.prediction(model, T, fc) for k, (_, T) in rivals.items()}
        case = SimpleNamespace(model=model, lead=lead, rivals=pred, now={k: dict(high=g, kind="inside")
                                                                         for k, (g, _) in rivals.items()},
                               forecast=fc, up=up, down=down, max_total=cap)
        _, u, _ = shortlist_exact(case, 2000.)
        for j in np.flatnonzero(u):
            ordered[int(j)] = ordered.get(int(j), 0)+1
        for k in rivals:
            d0, G, S = probe.separation(lead, pred[k], model.sigma2)
            q = lambda v: float((d0+G@v)@S@(d0+G@v))
            ev[k][0] += q(np.zeros(n))/2/len(HOURS)
            ev[k][1] += q(u)/2/len(HOURS)
    return dict(layout=layout, draw=draw, scale=scale, flex=flex, tan=tan, singles=sorted(singles),
                rivals={k: dict(gap=round(g, 2), passive=round(ev[k][0], 3), order=round(ev[k][1], 3),
                                day=round(24*ev[k][1], 1)) for k, (g, _) in rivals.items()},
                ordered=ordered, seconds=round(time.time()-t0))


if __name__ == "__main__":
    variants = [tuple(float(x) for x in v.split(":")) for v in sys.argv[1].split(",")]   # scale:flex:tan,...
    jobs = [(lay, d, s, fl, t) for s, fl, t in variants for lay in ("A1", "A2s2", "A2p") for d in (0, 1)]
    with ProcessPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 4) as pool:
        for r in pool.map(job, jobs):
            print(json.dumps(r), flush=True)
