"""The repository's per-rival certified order MIQP (probe_order_exact.order_miqp: each rival's kappa bounded as a function
of its own q, bend-aware) on the hours of order_oa_bench.py, warm-started from the 6-customer shortlist's order, for
the bound the DC outer approximation could not close. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/order_miqp_bench.py > experiments/node_miqp/diagnostics/order_miqp_bench_s81.jsonl
Runs at commit 71769df or earlier: it reads the devices switch and probe_cert.place_devices, removed from the probing
day at OF (2026-12-19).
"""
from concurrent.futures import ProcessPoolExecutor
import json
import sys
import time
from types import SimpleNamespace

from ptid.method import probe
from ptid.method.sets import canonical
from ptid.runs import main_cases as mc, node_probe, probe_cert as P
from ptid.runs.node_study import BASE_KW, M, Simulator, model_of, score
from ptid.runs.probe_order_exact import order_miqp, shortlist_exact

HOURS = (3, 13, 21)
CASES = (("A1", 1), ("A2s2", 0), ("A2p", 1))


def job(args):
    layout, draw = args
    mc.probe_settings((12, 2000, 30000, 20000), ("devices",))
    f = mc.make_main(layout, 81, draw, "dev")
    data = Simulator(f).hours(0, f.hours-24)
    model, _ = model_of(data)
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
        case = SimpleNamespace(model=model, lead=pred[lead], rivals={k: pred[k] for k in delta}, forecast=fc,
                               up=up, down=down, max_total=cap,
                               now={k: dict(high=M-d, kind="inside") for k, d in delta.items()})
        s0 = time.time()
        j6, u6, _ = shortlist_exact(case, 2000.)
        t6 = time.time()-s0
        s0 = time.time()
        J, u, c, UB, status = order_miqp(case, 2000., seconds=20., start=u6)
        rows.append(dict(case=f"{layout}_{draw}", hour=h, questions=len(delta), short6=round(float(j6), 2),
                         short6_s=round(t6, 2), miqp=round(float(J), 2), miqp_bound=round(float(UB), 2),
                         miqp_status=status, miqp_s=round(time.time()-s0, 1)))
    return rows


if __name__ == "__main__":
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 3) as pool:
        for rows in pool.map(job, CASES):
            for r in rows:
                print(json.dumps(r), flush=True)
