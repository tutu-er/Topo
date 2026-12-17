"""One job: a case at a point of the ladder (DESIGN.md 5.1, 5.2, 6.4).

    Point(x, k)               x passive days, then k probing days (1 <= x, 0 <= k, x + k <= 8); Point.of("5+1")
    run_point(cid, point, o)  the job's row: the (x + k)-day case built once, Algorithm 1 on its first 24 x hours with
                              the price (kind, 24 x under p2 when k > 0, else None) and its certificate, then k probing
                              days (opt.day.run_day; each from the last day's kept tree, every Model of the rung under
                              the same price), the final tree's accuracy and the solver summary

The day module is imported as `dayend`, so no loop variable can shadow it. eta_hours is set here and only here: 24 x
for every stage of a rung under p2 (the start, each hour of each day, each day end; Q4: a fixed passive history for
k >= 2 too), None at x + 0 (all the Model's hours) and None under orig and bic (options.price).
"""
from __future__ import annotations

import time
from dataclasses import dataclass

from . import alg1, cases, certify, core, options, records
from . import day as dayend


@dataclass(frozen=True)
class Point:
    x: int
    k: int = 0

    def __post_init__(self):
        options.xk((self.x, self.k))                       # 1 <= x, 0 <= k, x + k <= 8

    @classmethod
    def of(cls, point) -> "Point":
        """A Point from "x+k", (x, k) or a Point."""
        return point if isinstance(point, cls) else cls(*options.xk(point))

    def __str__(self):
        return f"{self.x}+{self.k}"

    @property
    def days(self) -> int:
        """The case's days: always x + k (synthetic feeders are not prefix-stable, node_study.py:186-199)."""
        return self.x+self.k

    @property
    def eta_hours(self):
        """24 x when the rung probes (k > 0), None at x + 0; options.price passes it under p2 only."""
        return 24*self.x if self.k else None


def run_point(cid, point, o: options.Options) -> dict:
    """The row of one job (5.2): core.reset(); the case with x + k days; Algorithm 1 on its first 24 x hours and the
    start's certificate (in solvelog stage "certificate", as day_replay.start_job); then the k days; the final tree's
    record; the solver summary."""
    t0 = time.perf_counter()
    point = Point.of(point)
    cid = cases.parse(cid) if isinstance(cid, str) else cid
    core.reset()
    f = cases.case(cid, days=point.days)
    sim = core.Simulator(f)
    data = sim.hours(0, 24*point.x)
    eta_hours = point.eta_hours
    with core.Capture("start") as cap:
        fit = alg1.algorithm1(data, o, price=options.price(o, eta_hours))
        with core.stage("certificate"):
            cert = certify.certificate(fit.model, fit.tree, f)
    row = records.head(cid, point, o, f, eta_hours)          # row["days"] = []
    row["start"] = records.fit_record(fit, cert, f, cap)
    tree = fit.tree
    for d in range(1, point.k+1):
        data, tree, drow = dayend.run_day(f, sim, data, tree, 24*(point.x+d-1), d, o, eta_hours=eta_hours)
        row["days"].append(drow)
    row["final"] = records.final(f, tree, row)
    row["solver"] = records.solver_summary(row)
    row["seconds"] = time.perf_counter()-t0
    return row
