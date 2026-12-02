"""Baselines for load_place_check.py on the same 12-meter feeder (8 days): Algorithm 1 (S) with no unmetered load, and
with a 10% load at lateral 1 that the model ignores (the PCC power withheld, so the gate cannot see it). Right paths
of the meters and the lines found, to see what the meter tree owes to the load. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/load_baseline_check.py
"""
import os
import sys

sys.path.insert(0, os.path.join(os.getcwd(), "standalone"))
import alg1  # noqa: E402
from ptid.runs.node_study import Feeder, LoadFeeder, Simulator, truth  # noqa: E402

kw = dict(blocks=6, per=2, shared=(0, 2, 3), r_shared=.012, excitation=.32, hours=192, seed=3)
true = truth(Feeder(**kw))[0]
path = lambda T, i: frozenset(map(tuple, (C for C in T if i in C)))
for name, f, hide in (("no load", Feeder(**kw), False), ("10% load at lateral 1, modelled", LoadFeeder(**kw, hidden=(1, .10)), False),
                      ("10% load at lateral 1, ignored", LoadFeeder(**kw, hidden=(1, .10)), True)):
    data = Simulator(f).history()
    if hide:                                    # the PCC meter's reading withheld: the balance then sees no load
        data = dict(data, Ppcc=data["P"].sum(1)*0+data["P"].sum(1), Qpcc=data["Q"].sum(1))
    a = alg1.algorithm1(data, "S")
    tree = [tuple(C) for C in a["tree"]]
    right = sum(path(tree, i) == path(true, i) for i in range(f.n))
    print(f"{name:34s}: right {right}/{f.n}; lines {sorted(tree)}; true {sorted(map(tuple, true))}; "
          f"load {None if a['load'] is None else a['load']['path']}", flush=True)
