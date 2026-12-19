"""Is the outer-approximation order (probe_cert.order_oa, the reformulation of experiments/probe_order/
probe_convex_reformulation.md) fast enough? Real hours of the certificate-driven day: per (layout, draw), 7 passive days,
the TRUE tree, its open certificate questions and devices (probe_cert.questions, place_devices), the main budget; at 5
hours of the next day each solver gets the same hour:
  oa1      the production setting: Gershgorin diagonal, stop within 1% of the bound (OA_GAP)
  oa0      the same to a zero gap (proof), at most 500 rounds / 120 s
  lmax1    the note's D = lambda_max I, stop within 1%, at most 500 rounds / 120 s
  short6   the earlier rule: exact enumeration over the 6 customers with the best single offer (a lower bound)
Rows: J (CNY), the bound, rounds, seconds, offers. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/order_oa_bench.py > experiments/node_miqp/diagnostics/order_oa_bench_s81.jsonl
Runs at commit 71769df or earlier: it reads the devices switch and probe_cert.place_devices, removed from the probing
day at OF (2026-12-19).
"""
from concurrent.futures import ProcessPoolExecutor
import json
import sys
import time
from types import SimpleNamespace

import numpy as np

from ptid.method import probe
from ptid.method.sets import canonical
from ptid.runs import main_cases as mc, node_probe, node_probe2, probe_cert as P
from ptid.runs.node_study import BASE_KW, M, Simulator, model_of, score
from ptid.runs.probe_order_exact import shortlist_exact

HOURS = (3, 9, 13, 19, 21)
CASES = (("A1", 0), ("A1", 1), ("A2s2", 0), ("A2s2", 1), ("A2p", 0), ("A2p", 1))


def job(args):
    layout, draw = args
    mc.probe_settings((12, 2000, 30000, 20000), ("devices",))
    f = mc.make_main(layout, 81, draw, "dev")
    sim = Simulator(f)
    data = sim.hours(0, f.hours-24)
    model, _ = model_of(data)
    t0 = time.time()
    trees, meters = P.questions(model, canonical(f.truth()[0]), seconds=10.)
    H = {k: score(model, T) for k, T in trees.items()}
    up, down = node_probe.participants(f)
    devices = P.place_devices({k: H[k]-H["T"] for k in meters}, meters, up, set(meters))
    up, down = up.copy(), down.copy()
    up[devices] = down[devices] = 3.7/BASE_KW   # the devices these rows were run with (3.7 kW both ways)
    cap = P.AGG_SHARE*float(data["P"].sum(axis=1).mean())
    lead = min(H, key=H.get)
    delta = {k: M-(H[k]-H[lead]) for k in H if k != lead and H[k]-H[lead] < M}
    rows = []
    for h in HOURS if delta else ():
        fc = dict(probe.forecast(data, data["P"], data["Q"], f.hours-24+h), tan=P.ORDER_TAN)
        pred = {k: probe.prediction(model, trees[k], fc) for k in [lead, *delta]}
        row = dict(case=f"{layout}_{draw}", hour=h, questions=len(delta), devices=devices)
        for name, kw in (("oa1", dict()), ("oa0", dict(gap=0., rounds=500, seconds=120.)),
                         ("lmax1", dict(curvature="lambda_max", rounds=500, seconds=120.))):
            u, info = P.order_oa(model, pred, lead, delta, fc, up, down, cap, 2000., node_probe2.HOMES, **kw)
            row[name] = {k: round(v, 3) for k, v in info.items()}
            row[name]["homes"] = 0 if u is None else int(np.count_nonzero(u))
        s0 = time.time()
        case = SimpleNamespace(model=model, lead=pred[lead], rivals={k: pred[k] for k in delta}, forecast=fc,
                               up=up, down=down, max_total=cap,
                               now={k: dict(high=M-d, kind="inside") for k, d in delta.items()})
        j, u, _ = shortlist_exact(case, 2000.)
        row["short6"] = dict(J=round(float(j), 3), seconds=round(time.time()-s0, 3))
        rows.append(row)
    return dict(case=f"{layout}_{draw}", questions=len(delta), setup=round(time.time()-t0), rows=rows)


if __name__ == "__main__":
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 3) as pool:
        for out in pool.map(job, CASES):
            for r in out["rows"]:
                print(json.dumps(r), flush=True)
            if not out["rows"]:
                print(json.dumps(dict(case=out["case"], questions=0)), flush=True)
