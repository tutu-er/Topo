"""The check feeders (DESIGN.md 9.2), shared by the checks, the oracle's subprocess and the slow tests. Plain data and
two helpers; this module imports neither kernel nor ptid, so the study side builds the same feeders with its own
classes:

    build(name, ns)           the feeder `name` made with ns.Feeder / ns.LoadFeeder (ns: opt.core, or the study's
                              ptid.runs.node_study in the oracle's subprocess)
    data_digest(data)         sha256 of a readings dict (P, Q, Y, V0sq, Ppcc, Qpcc), to show both sides ran on the same data

F12    Feeder(**FEEDER): 12 meters, 72 h (standalone/check_equivalence.py:214-248, alg2_smoke.FEEDER)
F28    Feeder(blocks=14, per=2, shared=(0, 3, 5, 9), r_shared=.012, excitation=.32, hours=192, seed=5): an 11-child root
FL     LoadFeeder(**FEEDER, hidden=LOAD): the unmetered load gate
SMOKE  alg2_smoke.FEEDER without the load (alg2_smoke's default; its --load run is FL); budget BUDGET (checks 6, 7)
"""
from __future__ import annotations

import hashlib

import numpy as np

FEEDER = dict(blocks=6, per=2, shared=(0, 2, 3), r_shared=.012, excitation=.32, hours=72, seed=3)   # alg2_smoke.py:11
LOAD = (1, .10)                                         # alg2_smoke.py:12: at lateral 1's bus, 10% of the metered power
BUDGET = (12, 2000., 30000., 20000.)                    # homes, CNY per hour, CNY per day, CNY per decided question

FEEDERS = {
    "F12": ("Feeder", FEEDER),
    "F28": ("Feeder", dict(blocks=14, per=2, shared=(0, 3, 5, 9), r_shared=.012, excitation=.32, hours=192, seed=5)),
    "FL": ("LoadFeeder", dict(FEEDER, hidden=LOAD)),
    "SMOKE": ("Feeder", FEEDER),
}


def build(name, ns):
    kind, params = FEEDERS[name]
    return getattr(ns, kind)(**params)


def data_digest(data) -> str:
    h = hashlib.sha256()
    for k in sorted(data):
        a = np.ascontiguousarray(np.asarray(data[k], dtype=float))
        h.update(f"{k}:{a.shape}".encode())
        h.update(a.tobytes())
    return h.hexdigest()[:16]
