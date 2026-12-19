"""CAP (the 2026-12-19 audit, probe_cert.CAP_VERSION 2): an M case's power cap (probe_cert.order_cap) is AGG_SHARE of
the customers' summed demand, averaged over the passive days only, the hours of the day's data; until then (version 1)
it ran over the case's hours (f.hours), so at x + 1 the probing day's own realised demand entered its cap. An A case's
cap was always the passive data's. Run from topology_study:
    python -m pytest -q ptid/tests/test_order_cap.py"""
from dataclasses import replace

import numpy as np
import pytest

from ptid.runs import main_cases as mc, probe_cert as P
from ptid.runs.node_study import Simulator

X = 5                                                   # 5 + 1: PROP's probing day


def case(layout):
    return replace(mc.make_main(layout, 81, 0, "dev"), hours=24*(X+1))


class ProbingDayChanged:
    """The case with another realised demand on its probing day (its last 24 h), as order_cap reads it."""

    def __init__(self, f, scale):
        self.f, self.scale = f, scale

    def __getattr__(self, k):
        return getattr(self.f, k)

    def demand(self, extra_hours=24):
        out = list(self.f.demand(extra_hours))
        out[0] = np.array(out[0], copy=True)
        out[0][4*24*X:] *= self.scale
        return tuple(out)


@pytest.fixture(scope="module", params=["M2p", "M1"])
def m_case(request):
    f = case(request.param)
    return f, Simulator(f).hours(0, 24*X)


def test_the_cap_is_the_passive_days_mean(m_case):
    f, data = m_case
    demand = f.demand(0)[0]
    assert getattr(f, "der", "") and len(data["P"]) == 24*X and len(demand) == 4*f.hours == 4*24*(X+1)
    want = P.AGG_SHARE*float(demand[:4*24*X].sum(axis=1).mean())
    assert P.order_cap(data, f) == want
    assert P.order_cap(data, replace(f, hours=24*X)) == want           # x + 1 sizes its orders as x + 0 would
    leaked = P.AGG_SHARE*float(demand.sum(axis=1).mean())               # version 1: the probing day's demand in
    assert abs(leaked-want) > 1e-9


@pytest.mark.parametrize("scale", [0., .5, 3.])
def test_the_probing_days_demand_leaves_the_cap_unchanged(m_case, scale):
    f, data = m_case
    g = ProbingDayChanged(f, scale)
    assert not np.array_equal(g.demand(0)[0], f.demand(0)[0])
    assert np.array_equal(g.demand(0)[0][:4*24*X], f.demand(0)[0][:4*24*X])
    assert P.order_cap(data, g) == P.order_cap(data, f)


def test_the_a_cap_is_the_passive_datas():
    f = case("A1")
    data = Simulator(f).hours(0, 24*X)
    assert not getattr(f, "der", "")
    assert P.order_cap(data, f) == P.AGG_SHARE*float(np.abs(data["P"]).mean(axis=0).sum())


def test_the_version_is_recorded():
    assert P.CAP_VERSION == 2
    assert P.run_switches()["cap"] == dict(version=2, share=P.AGG_SHARE)
