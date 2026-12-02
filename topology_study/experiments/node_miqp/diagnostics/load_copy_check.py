"""E8's one wrong decided place (2026-12-02): on A2p_1 with 10% homes at the first cabinet's bus, arm S hung the load
between two lines with lateral (3,4,5,6)'s meters, a copy A = lateral + s above B = lateral, and decided it (gap 7.1);
the truth is the load at the cabinet bus. A copy adds u to the rows of M's meters only, so it pays when those rows
happen to follow u's profile. This scores the copy against the true tree:
  - as simulated, with the balance's u (the method's data);
  - with the load's true hourly power for u (no balance error);
  - with every meter gain error set to 0;
  - with the meters' noise redrawn three times (each hour's stream shifted), and then the best copy over every line
    inside the cabinet.
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/load_copy_check.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.getcwd(), "standalone"))
import cases  # noqa: E402
from topo.cases import physics  # noqa: E402
from topo.method.model import Model  # noqa: E402
from topo.method.sets import canonical  # noqa: E402
from topo.runs.node_probe2 import load_place  # noqa: E402
from topo.runs.node_study import Simulator, model_of, score  # noqa: E402

DAYS = 8
f = cases.case("A2p", 81, 1, hidden=("cabinet", .10, "homes"))
n = f.n
true = canonical(f.truth_leaves())
cab = max((C for C in true if n in C), key=len)
inside = [M for M in canonical(f.truth()[0]) if set(M) < set(cab)]
LAT = (3, 4, 5, 6)


def copy(M):
    """The true tree with the load moved between M + s and M (M keeps its line; s joins every line above M)."""
    return canonical([(*C, n) if set(M) <= set(C) and C != M else C for C in true]+[(*M, n)])


def report(label, model):
    h0 = score(model, true)
    gains = sorted(((h0-score(model, copy(M)), M) for M in inside), reverse=True)
    lat = dict((M, g) for g, M in gains)[LAT]
    print(f"{label:30s}: H(true) - H(copy of {LAT}) = {lat:6.2f}; the best copy {gains[0][0]:6.2f} at "
          f"{gains[0][1]}; the true place's gap {load_place(model, true)['gap']:.2f}", flush=True)


data = cases.readings(f, DAYS)
report("as simulated (balance u)", model_of(data)[0])
T = data["P"].shape[0]
u = tuple(physics.hourly(a[:4*T]) for a in Simulator(f).extra[1:])
report("the load's true power as u", Model(data["P"], data["Q"], data["Y"], data["V0sq"], u, 1.96))
sim = Simulator(f)
for k in ("v_gain", "v0_gain", "p_gain", "q_gain", "pcc_gain"):
    setattr(sim.meters.base, k, np.zeros_like(np.asarray(getattr(sim.meters.base, k), float)))
report("no meter gain errors", model_of(sim.hours(0, 24*DAYS))[0])
for shift in (10**6, 2*10**6, 3*10**6):
    sim = Simulator(f)
    read = sim.meters.read
    sim.meters.read = lambda hour0, *a, _r=read, _s=shift: _r(hour0+_s, *a)
    report(f"noise redrawn ({shift})", model_of(sim.hours(0, 24*DAYS))[0])
