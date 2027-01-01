"""The EDP-M cases: screened real feeders whose customers are microgrids sized to their own consumption (layouts as F34S3M:
feeder F34, screened, load x 3, microgrids). An adapter: the network, the customers and their records are read by the study's
reader of the data set (ptid/runs/screened_case.py and the modules it uses), which stays as it is; the devices, the offers
and the delivery are this package's. Supporting case studies, not part of the 96 evaluated cases."""
from __future__ import annotations

from dataclasses import replace
from functools import cached_property

from ..identification.sets import canonical
from .cases import Microgrids
from .units import BASE_KW


class RealFeeder:
    """A real feeder with the interface of cases.Case. The voltages come from the feeder's three-phase balanced LinDistFlow."""

    def __init__(self, layout, seed=81, draw=0, hours=192):
        from ptid.runs import feeder_case, screened_case
        if layout not in screened_case.LAYOUTS:             # the seven screened feeders only: others are reserved
            raise ValueError(f"no screened real feeder: {layout}")
        self.study = replace(feeder_case.make_feeder(layout, seed, draw), hours=hours)
        self.layout, self.seed, self.draw, self.hours = layout, seed, draw, hours
        self.n, self.name, self.label = self.study.n, self.study.name, self.study.label
        self.has_microgrids = bool(self.study.der)
        self.cabinet_lines = [tuple(C) for C in self.study.root_lines()]
        self.true_lines = canonical(self.study.truth()[0])

    @cached_property
    def microgrids(self):
        if not self.has_microgrids:
            return None
        return Microgrids(self.study.key, self.study.demand()[0]*BASE_KW, self.study.resource_scale())

    def loads(self):
        return self.study.loads()

    def voltages(self, p, q, v0):
        return self.study.flow(p, q, v0)

    def meters(self):
        return self.study.meters()
