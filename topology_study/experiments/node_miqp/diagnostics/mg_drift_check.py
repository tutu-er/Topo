"""Does passive evidence for a one-meter question build up as eq. 13 predicts, with the TRUE tree as the leader?
For one feeder: the true tree T, the rival R = T with the meter moved across its root line (its best such move on all
the data), and for each prefix of the passive hours the realised gap H(R) - H(T) against the sum of eq. 13's
per-hour evidence e_h = d_h' W d_h / 2 at that hour's own flows (parameters fitted on the prefix). Under a correct
model the realised gap grows like the predicted sum (sd about sqrt(2 x sum)); a steady shortfall means the model is
misspecified for that question. Run from topology_study (one feeder per process):
    python -B experiments/node_miqp/diagnostics/mg_drift_check.py LAYOUT DRAW METER [SEED] >> OUT.jsonl
"""
import json
import sys

import numpy as np

from ptid.method import probe
from ptid.runs import main_cases as mc
from ptid.runs.node_probe2 import meter_moves
from ptid.runs.node_study import Simulator, model_of, root_lines, score, truth


def rows(data, a, b):
    return {k: v[a:b] for k, v in data.items()}


def hour_evidence(model, T, R, data, h):
    """Eq. 13 at hour h's own flows (centred as in the model)."""
    fc = dict(p=data["P"][h]-data["P"].mean(0), q=data["Q"][h]-data["Q"].mean(0), v0sq=data["V0sq"][h],
              pcc=data["Ppcc"][h], ybar=data["Y"].mean(0))
    d, _, W = probe.separation(probe.prediction(model, T, fc), probe.prediction(model, R, fc), model.sigma2)
    return float(d@W@d)/2


def check(layout, draw, meter, seed=81):
    f = mc.make_main(layout, seed, draw, "dev")
    data = Simulator(f).hours(0, f.hours+24)
    T = truth(f)[0]
    line = next(L for L in root_lines(f) if meter in L)
    model, load = model_of(data)
    gap, dest, R = meter_moves(model, T, f.n, cross=tuple(line))[meter]
    N = len(data["P"])
    out = []
    for end in range(120, N+1, 12):          # the saturated sigma^2 needs more hours than 2n regressors
        part = rows(data, 0, end)
        m, _ = model_of(part)
        e = [hour_evidence(m, T, R, part, h) for h in range(end-12, end)]
        out.append(dict(hours=end, gap=round(score(m, R)-score(m, T), 3), pred_last12=round(sum(e), 3)))
    print(json.dumps(dict(feeder=f.name, meter=meter, dest=None if dest is None else list(dest), load_modelled=load,
                          full_gap=round(gap, 3), prefixes=out)), flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    check(a[0], int(a[1]), int(a[2]), *(int(x) for x in a[3:4]))
