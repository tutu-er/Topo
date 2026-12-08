"""Cheap fixes I4 (a) and (b) of phaseH/search_analysis.md, tested on the frozen Algorithm 1 (development seeds only).
Runs ptid/runs/main_cases.py with patches made here at run time; the method code is not edited.

(a) The census. Every Gurobi solve with binaries (the tree MIQP, the node MIQPs, the flip tests) is written to the
    file CENSUS_OUT, one JSON line each: the case, N, the solve's kind (tree_miqp, node_miqp, node_miqp_multi) and the
    method step that called it, binaries, status (2 proved, 9 time limit, 15 work limit, 6 cutoff), objective and
    bound (crit units), the gap in H units ((objective - bound) N / 2), runtime, Gurobi work units.
(b) CENSUS_DET=1: a deterministic run. Every TimeLimit becomes a WorkLimit of TimeLimit * CENSUS_WPS work units
    (Gurobi's work count does not depend on timing or machine load); the clock of ptid/method/miqp.py (the tree MIQP's
    time left after its per-meter bounds, and those bounds' own deadline) counts work instead of seconds; and the local
    search's first pass per start runs to convergence (its 20 s wall-clock cut is the only other clock in X240's
    search). CENSUS_WPS: work units per second on the machine, measured from a census run's time-limited solves.

usage: CENSUS_OUT=file [CENSUS_DET=1 CENSUS_WPS=w] python -B solver_census.py <main_cases.py arguments>
(Linux: the case workers are forked, so they inherit the patches.)"""
import functools
import json
import math
import os
import sys
import types

import gurobipy as gp

OUT = os.environ["CENSUS_OUT"]
DET = os.environ.get("CENSUS_DET") == "1"
WPS = float(os.environ.get("CENSUS_WPS", "1"))
KINDS = ("node_miqp_multi", "node_miqp", "tree_miqp")
CASE = dict(name=None, N=None)
WORK = [0.]
_Model = gp.Model


def _record(m, work):
    names, fr = [], sys._getframe(2)
    while fr is not None and len(names) < 10:
        names.append(fr.f_code.co_name)
        fr = fr.f_back
    kind = next((k for k in names if k in KINDS), "other")
    at = names.index(kind) if kind in names else -1
    caller = names[at+1] if 0 <= at < len(names)-1 else None
    obj = float(m.ObjVal) if m.SolCount else None
    try:
        bound = float(m.ObjBound)
        bound = bound if math.isfinite(bound) and abs(bound) < 1e90 else None
    except (gp.GurobiError, AttributeError):
        bound = None
    N = CASE["N"]
    gap = None if obj is None or bound is None or not N else (obj-bound)*N/2
    row = dict(case=CASE["name"], N=N, kind=kind, caller=caller, binaries=int(m.NumBinVars), status=int(m.Status),
               obj=obj, bound=bound, gapH=None if gap is None else round(gap, 4), runtime=round(float(m.Runtime), 3),
               work=round(work, 4), det=DET, wps=WPS, pid=os.getpid())
    with open(OUT, "a") as fh:
        fh.write(json.dumps(row)+"\n")


class Model(_Model):
    def setParam(self, key, value):
        if DET and key == "TimeLimit":
            _Model.setParam(self, "WorkLimit", max(1e-3, float(value)*WPS))
            return _Model.setParam(self, "TimeLimit", gp.GRB.INFINITY)
        return _Model.setParam(self, key, value)

    def optimize(self, *args):
        out = _Model.optimize(self, *args)
        try:
            work = float(self.Work)
        except (gp.GurobiError, AttributeError):
            work = 0.
        WORK[0] += work
        if self.NumBinVars > 0:
            _record(self, work)
        return out


gp.Model = Model

from ptid.method import identify, miqp, search          # noqa: E402  (after the patch of gurobipy.Model)
from ptid.runs import main_cases as mc                 # noqa: E402

if DET:
    miqp.time = types.SimpleNamespace(perf_counter=lambda: WORK[0]/WPS)
    _local_search = search.local_search

    def local_search(fitter, crosses, start, deadline, require=()):
        return _local_search(fitter, crosses, start, math.inf, require)
    identify.local_search = local_search

_one = mc.one


@functools.wraps(_one)
def one(f, *args, **kwargs):
    CASE.update(name=f.name, N=f.hours*f.n)
    return _one(f, *args, **kwargs)


mc.one = one

if __name__ == "__main__":
    print(f"solver census -> {OUT}; deterministic {DET} (work units per second {WPS})", flush=True)
    sys.argv = ["main_cases.py", *sys.argv[1:]]
    mc.main()
