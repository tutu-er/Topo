"""The real-feeder cases of RF0 to RF4 (PLAN_RF.md): lines from 0.5 milliohm on, and up to 20 passive days.

`threshold(ohm)` sets the resistance below which a cable is dropped from the network AND from the truth (both are derived by
edp_feeder.spec, so they cannot differ); 1 milliohm is E15's rule. `make` builds one case; only the seven development feeders and
FIEEE are accepted (edp_wg refuses the reserved ones). No file of the method or of E15 is changed.

The study's cases always hold one spare day after the passive days (for a probing day). The record has 481 hours, so a case of 20 days has
no spare day: `PassiveCase` then asks for the hours that exist and for nothing else. A case with room for the spare day is E15's
own FeederCase, unchanged. The random streams are drawn day by day, so a longer case starts with the shorter one's readings."""

from __future__ import annotations

import hashlib
from contextlib import contextmanager
from dataclasses import dataclass, fields

import numpy as np

import real_feeders as RF

FEEDERS, APART, DRAWS, DAYS = RF.FEEDERS, RF.APART, RF.DRAWS, (8, 12, 16, 20)
OLD, NEW = 1e-3, .5e-3                      # ohm per phase conductor
RECORD = 481                                # hourly values per customer: 20 days and one hour
KEYS = RF.KEYS


def _clear():
    from ptid.cases import edp_feeder as E
    from ptid.runs import feeder_case as FC
    for f in (E.spec, E.customers, E.profiles, FC.structure):       # what depends on the dropped lines
        f.cache_clear()


def set_threshold(ohm):
    from ptid.cases import edp_feeder as E
    if ohm not in (OLD, NEW):
        raise SystemExit(f"refused: threshold {ohm}")
    if E.DROP_BELOW != ohm:
        E.DROP_BELOW = ohm
        _clear()


@contextmanager
def threshold(ohm):
    from ptid.cases import edp_feeder as E
    before = E.DROP_BELOW
    set_threshold(ohm)
    try:
        yield
    finally:
        set_threshold(before)


def _passive_class():
    from ptid.runs.feeder_case import FeederCase

    @dataclass(frozen=True)
    class PassiveCase(FeederCase):
        """A FeederCase whose last passive day is the last of the record: no spare day is asked for."""

        def loads(self, extra_hours=24):
            return super().loads(0)

        def demand(self, extra_hours=24):
            return super().demand(0)
    return PassiveCase


_CLASS = []


def make(layout, draw, days, start=0, ohm=NEW):
    """One passive case; start None: E15's own start day (the test of 2026-12-23)."""
    import edp_wg
    from ptid.runs import feeder_case as FC
    if layout not in FEEDERS+APART or draw not in DRAWS:
        raise SystemExit(f"refused: {layout}, draw {draw}")
    edp_wg.check_case(layout, RF.SEED81)                # never a reserved feeder
    edp_wg.register()
    set_threshold(ohm)
    f = FC.make_feeder(layout, RF.SEED81, draw)
    start = RF.start_of(layout, draw) if start is None else start
    values = {x.name: getattr(f, x.name) for x in fields(f)}
    values.update(start=start, hours=24*days)
    end = start+24*days
    if end > RECORD-1:                                   # the 481st value begins a 21st day and is never used
        raise SystemExit(f"{f.name}: {days} days from hour {start} do not fit in the record")
    if end+24 < RECORD:
        return FC.FeederCase(**values)
    if not _CLASS:
        _CLASS.append(_passive_class())
    return _CLASS[0](**values)


def history(f):
    from ptid.runs.node_study import Simulator
    return Simulator(f).history()


def digest(data, hours=None):
    h = hashlib.md5()
    for k in KEYS:
        h.update(np.ascontiguousarray(np.asarray(data[k], float)[:hours]).tobytes())
    return h.hexdigest()


def meter_noise(S, *, random=1., fixed=True, stream=None):
    """The simulator's meters with their random errors times `random`, without the fixed gain errors, or with another noise stream
    (repeated simulations on the same load record). Loads and voltages before the meters stay the same."""
    from dataclasses import replace
    b = S.meters.base
    b.v_noise, b.pq_noise = b.v_noise*random, b.pq_noise*random
    if not fixed:
        for a in ("v_gain", "v0_gain", "p_gain", "q_gain", "pcc_gain"):
            setattr(b, a, 0.*np.asarray(getattr(b, a)))
    if stream is not None:
        S.meters.f = replace(S.f, seed=stream)
    return S
