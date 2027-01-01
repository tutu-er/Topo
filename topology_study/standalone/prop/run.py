"""One case from its first reading to its evaluated row: the start tree on the ordinary days (Algorithm 1), the probing day
(Algorithm 2), its end (DUAL), and the evaluation; or Algorithm 1 alone on ordinary days."""
from __future__ import annotations

from functools import cache
import hashlib
from pathlib import Path
import time

from . import config
from .baselines.spending import Spending
from .evaluation.accuracy import accuracy
from .evaluation.certificates import certificates, count
from .evaluation.economics import economics
from .identification import solvelog
from .identification.algorithm1 import identify
from .identification.load import place
from .identification.model import BOUND_PU
from .identification.sets import canonical
from .probing.algorithm2 import NOORD, PROP, probe_day
from .probing.day_end import dual
from .resources.simulator import Simulator

METHODS = (PROP, NOORD, "RAND-H", "RAND-F", "EXC")


@cache
def source():
    """Which code makes a row: the package's name and a digest of its source files (line endings apart)."""
    h, here = hashlib.sha256(), Path(__file__).parent
    for name in sorted(p.relative_to(here).as_posix() for p in here.rglob("*.py")):
        h.update(name.encode()+(here/name).read_bytes().replace(b"\r\n", b"\n"))
    return dict(package=__package__, sha256=h.hexdigest()[:16])


def start_tree(case, sim=None):
    """The start of the probing day: Algorithm 1 on every day of the case but the last. (tree, dict(H, first, passes, ...))."""
    hours, t0 = case.hours-24, time.perf_counter()
    solvelog.clear()
    _, tree, info = identify((sim or Simulator(case)).hours(0, hours), hours)
    return tree, dict(info, tree=[list(C) for C in tree], solver=solvelog.summary(config.M), seconds=time.perf_counter()-t0)


def run_ordinary(case, sim=None):
    """No probing: Algorithm 1 on every day of the case (the points 6 + 0 and 8 + 0)."""
    t0 = time.perf_counter()
    solvelog.clear()
    model, tree, info = identify((sim or Simulator(case)).hours(0, case.hours), case.hours)
    search = dict(info, solver=solvelog.summary(config.M), seconds=time.perf_counter()-t0)
    return evaluated(case, model, tree, method="ordinary days", search=search)


def evaluated(case, model, tree, **about):
    """The row of a final tree: what it came from, the code and its settings, and its evaluation."""
    solvelog.clear()
    tests = certificates(model, tree)
    return dict(case=case.name, days=case.hours//24, **about, code=source(), settings=config.record(),
                units=dict(bound_pu=BOUND_PU), tree=[list(C) for C in tree], unmetered_load=place(model, tree),
                accuracy=accuracy(tree, case),
                certificates=tests, certificate_count=count(tests, case),
                certificate_solver=solvelog.summary(config.M))


def run_day(case, tree, method=PROP, plan=None, repetition=1, sim=None, eta_hours=None):
    """The case's last day probed from the start tree `tree`. plan: for a spending rule, spending.spent_by of PROP's day."""
    if method not in METHODS:
        raise ValueError(f"no such method: {method}")
    if (plan is None) != (method in (PROP, NOORD)):
        raise ValueError("a spending rule needs the plan of PROP's day, and only such a rule")
    sim, first = sim or Simulator(case), case.hours-24
    eta_hours = first if eta_hours is None else eta_hours
    rule = method if plan is None else Spending(method, plan, case.name, repetition)
    t0 = time.perf_counter()
    solvelog.clear()
    data, day = probe_day(case, sim, sim.hours(0, first), canonical(tree), first, rule, eta_hours)
    day.update(solver=solvelog.summary(config.M), seconds=time.perf_counter()-t0)
    t0 = time.perf_counter()
    solvelog.clear()
    model, tree, end = dual(data, day["leader"], eta_hours)
    end.update(solver=solvelog.summary(config.M), seconds=time.perf_counter()-t0)
    return evaluated(case, model, tree, method=method, repetition=repetition, eta_hours=eta_hours, economics=economics(day),
                     day=day, end=end)
