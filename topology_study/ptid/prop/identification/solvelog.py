"""The log of the solver calls of a run: what was solved, in which step and pass, and how each solve ended.

An entry has the step, the pass, the kind (tree, node, local, bounds, check), the size, the seconds, Gurobi's status (2
proved within its gap, 9 stopped by time) and, in units of H, the incumbent, the bound and the gap between them."""
from __future__ import annotations

from contextlib import contextmanager

import gurobipy as gp

SEARCH_STEPS = ("first_tree", "generation", "reselect", "swap")         # these change the tree; a certificate reads it
LOG = []
STAGE = ["other", None]


@contextmanager
def stage(step):
    """Solves inside the block are logged under this step."""
    old = STAGE[0]
    STAGE[0] = step
    try:
        yield
    finally:
        STAGE[0] = old


def set_pass(k):
    STAGE[1] = k


def clear():
    """A new run."""
    LOG.clear()
    STAGE[:] = ["other", None]


def _value(m, attr):
    try:
        x = float(getattr(m, attr))
    except (gp.GurobiError, AttributeError, TypeError, ValueError):
        return None
    return x if abs(x) < gp.GRB.INFINITY else None


def record(kind, m, size, scale):
    """One solved model; scale: crit to H."""
    inc, bound = _value(m, "ObjVal") if m.SolCount else None, _value(m, "ObjBound")
    h = lambda x: None if x is None else round(x*scale, 4)
    LOG.append({"step": STAGE[0], "pass": STAGE[1], "kind": kind, "size": int(size), "seconds": round(float(m.Runtime), 2),
                "status": int(m.Status), "incumbent": h(inc), "bound": h(bound),
                "gap": None if inc is None or bound is None else round((inc-bound)*scale, 4)})


def note(kind, status, size, seconds=0., **extra):
    """An event that is no single solve: a stopped local search, a repaired fit."""
    LOG.append({"step": STAGE[0], "pass": STAGE[1], "kind": kind, "size": int(size), "seconds": round(seconds, 2),
                "status": int(status), "incumbent": None, "bound": None, "gap": None, **extra})


def summary(margin):
    """The solver check of a run. {search_tree, search_node, test_node: dict(solves, proved, stopped, status: how many of the
    stopped ones ended with which Gurobi status (9 time, anything else named by its number), gaps_h: their gaps in H (None: no
    incumbent or no bound, so nothing is known), unknown: how many of these are None, open_by_margin: how many known gaps are at
    least `margin`), starts: dict(solves, stopped) of the local searches, which prove nothing, repaired: fits solved again}.
    A solve with an unknown gap is never counted as closed: it is in `stopped` and in `unknown`."""
    out = {}
    for name, steps, kind in (("search_tree", SEARCH_STEPS, "tree"), ("search_node", SEARCH_STEPS, "node"),
                              ("test_node", None, "node")):
        xs = [x for x in LOG if x["kind"] == kind and (x["step"] in SEARCH_STEPS) == (steps is not None)]
        ends = [x for x in xs if x["status"] != gp.GRB.OPTIMAL]
        gaps = [x["gap"] for x in ends]
        out[name] = dict(solves=len(xs), proved=len(xs)-len(ends), stopped=len(ends), gaps_h=gaps,
                         status={str(s): sum(x["status"] == s for x in ends) for s in sorted({x["status"] for x in ends})},
                         unknown=sum(g is None for g in gaps), open_by_margin=sum(g is not None and g >= margin for g in gaps))
    local = [x["status"] != gp.GRB.OPTIMAL for x in LOG if x["kind"] == "local"]
    return dict(out, starts=dict(solves=len(local), stopped=sum(local)),
                repaired=sum(x["kind"] == "check" and x["what"] != "noise" for x in LOG))
