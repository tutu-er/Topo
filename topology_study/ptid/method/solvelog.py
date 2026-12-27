"""Every MIQP of one arm and the step of Algorithm 1 that asked for it (phase N, 2026-12-13). The user: "record the
status, incumbent, bound and absolute gap of the initial tree MIQP, subsequent tree re-selection MIQPs and node MIQPs
separately. Separate certificate-only solves from topology-search solves."

Logging only: nothing here changes a solve or a result. main_cases.one empties LOG before each arm and stores it in the
arm's row as `solve_log`. Each entry: step (first_tree, generation, reselect, swap, pair_swap, root_swap, certificate,
evidence, other), pass (the pass of lines 7-14, None outside them), kind (tree: the tree MIQP of eq. (9); node: a node
MIQP of eq. (10); local: the time-limited local searches from the starts before a tree MIQP; bounds: the per-meter
QCQPs that tighten a tree MIQP within a quarter of its limit), size (the tree MIQP's candidate lines, the node's
children, the number of starts, the meters x 2 of the bounds), seconds, status (Gurobi's: 2 proved within the gap, 9
stopped by the time limit; for local and bounds: 9 when their time ran out), and incumbent, bound and absolute gap in H
units (half-BIC, the units of m = 4.6; crit times N / 2), the relative gap as Gurobi reports it.
TOPOLOGY steps change the tree; the certificate and the evidence only read it."""
from __future__ import annotations

from contextlib import contextmanager

import gurobipy as gp

LOG = []
STAGE = ["other", None]        # (step, pass)
MAX = 100000                   # entries kept (callers other than main_cases.one, such as probing days, never empty LOG)
TOPOLOGY = ("first_tree", "generation", "reselect", "swap", "pair_swap", "root_swap")


@contextmanager
def stage(step=None, pass_=None):
    """Inside the block, solves are logged under `step` (None: keep the current one) and pass `pass_` (None: keep)."""
    old = STAGE[:]
    STAGE[:] = [old[0] if step is None else step, old[1] if pass_ is None else pass_]
    try:
        yield
    finally:
        STAGE[:] = old


def set_pass(k):
    """The pass of lines 7-14 now running (None after them)."""
    STAGE[1] = k


def _value(m, attr):
    try:
        x = float(getattr(m, attr))
    except (gp.GurobiError, AttributeError, TypeError, ValueError):
        return None
    return x if abs(x) < gp.GRB.INFINITY else None


def record(kind, m, size, scale):
    """Log a finished Gurobi model m (a minimisation in crit units; scale = N / 2 turns crit into H)."""
    if len(LOG) >= MAX:
        return
    inc = _value(m, "ObjVal") if m.SolCount else None
    bound = _value(m, "ObjBound")
    rel = _value(m, "MIPGap") if m.SolCount else None
    h = lambda x: None if x is None else round(x*scale, 4)
    LOG.append({"step": STAGE[0], "pass": STAGE[1], "kind": kind, "size": int(size),
                "seconds": round(float(m.Runtime), 2), "status": int(m.Status), "incumbent": h(inc), "bound": h(bound),
                "gap": None if inc is None or bound is None else round((inc-bound)*scale, 4),
                "rel_gap": None if rel is None else round(rel, 8)})


def note(kind, status, size, seconds, **extra):
    """Log a step that is not a Gurobi MIQP (the starts' local searches, the bounds' QCQPs)."""
    if len(LOG) >= MAX:
        return
    LOG.append({"step": STAGE[0], "pass": STAGE[1], "kind": kind, "size": int(size), "seconds": round(seconds, 2),
                "status": int(status), "incumbent": None, "bound": None, "gap": None, "rel_gap": None, **extra})


def check(what, detail, status=0, size=0):
    """Log a numerical check that failed (kind "check"), apart from the solves: what = "noise" (few degrees of freedom),
    "r_hat" (solved again by dual simplex) or "box_ls" (a bounded fit solved again). Written only on a failure, so the
    log of a sound run is the same as without the checks."""
    note("check", status, size, 0., what=what, detail=detail)
