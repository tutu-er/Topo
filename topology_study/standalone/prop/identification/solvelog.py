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
    """{search_tree, search_node, test_node: dict(solves, proved, stopped, gaps of the stopped ones in H, how many of those
    are open by at least `margin`), repaired: fits solved again}: the solver check of a run."""
    out = {}
    for name, steps, kind in (("search_tree", SEARCH_STEPS, "tree"), ("search_node", SEARCH_STEPS, "node"),
                              ("test_node", None, "node")):
        xs = [x for x in LOG if x["kind"] == kind and (x["step"] in SEARCH_STEPS) == (steps is not None)]
        stopped = [x["gap"] for x in xs if x["status"] != gp.GRB.OPTIMAL]
        out[name] = dict(solves=len(xs), proved=len(xs)-len(stopped), stopped=len(stopped), gaps_h=stopped,
                         open_by_margin=sum(g is None or g >= margin for g in stopped))
    return dict(out, repaired=sum(x["kind"] == "check" and x["what"] != "noise" for x in LOG))
