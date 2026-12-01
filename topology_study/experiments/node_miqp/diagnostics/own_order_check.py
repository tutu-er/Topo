"""Does an order at the open meter's own flexibility deliver the evidence eq. 13 predicts?
For one feeder: 7 passive days, then one day in which only METER is ordered, KW alternating up and down hour by
hour (as the M1_0 days ordered home 27's battery). The true tree T against R = T with the meter moved out of its root
line to the cabinet node; each hour the realised gap H(R) - H(T) and eq. 13's prediction for the hour (the model
fitted before the hour, at the hour's own flows, the order included). The order is simulated behind the meter, so
an A case's home gets it too (as a device would). Run from topology_study (one feeder per process):
    python -B experiments/node_miqp/diagnostics/own_order_check.py LAYOUT DRAW METER KW [SEED] >> OUT.jsonl
"""
import json
import sys

import numpy as np

from ptid.method import probe
from ptid.runs import main_cases as mc, probe_cert as P
from ptid.runs.node_probe2 import move
from ptid.runs.node_study import Simulator, join, model_of, score, truth


def check(layout, draw, meter, kw, seed=81):
    f = mc.make_main(layout, seed, draw, "dev")
    sim = Simulator(f)
    start = f.hours-24
    data = sim.hours(0, start)
    T = truth(f)[0]
    R = move(T, meter, None, f.n)
    model, _ = model_of(data)
    out, total = [dict(hour=0, gap=round(score(model, R)-score(model, T), 3), pred=0.)], 0.
    for h in range(24):
        u = np.zeros(f.n)
        u[meter] = (1 if h % 2 == 0 else -1)*kw/mc.BASE_KW
        row = sim.hours(start+h, 1, u, P.ORDER_TAN*u)
        fc = dict(p=row["P"][0]-data["P"].mean(0), q=row["Q"][0]-data["Q"].mean(0), v0sq=row["V0sq"][0],
                  pcc=row["Ppcc"][0], ybar=data["Y"].mean(0))
        d, _, W = probe.separation(probe.prediction(model, T, fc), probe.prediction(model, R, fc), model.sigma2)
        total += float(d@W@d)/2
        data = join(data, row)
        model, _ = model_of(data)
        out.append(dict(hour=h+1, gap=round(score(model, R)-score(model, T), 3), pred=round(total, 3)))
    print(json.dumps(dict(feeder=f.name, meter=meter, kw=kw, hours=out)), flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    check(a[0], int(a[1]), int(a[2]), float(a[3]), *(int(x) for x in a[4:5]))
