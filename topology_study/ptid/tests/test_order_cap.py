"""The hour's power cap (probe_cert.order_cap, CAP_VERSION 3, the cleanup of 2026-12-27): KW_PER_CUSTOMER kW for each
metered customer, rounded to 1 kW, from nothing but their number; and the limits the cleanup made optional.
    python -m pytest -q ptid/tests/test_order_cap.py"""
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest

from ptid.runs import main_cases as mc, node_probe, node_probe2, probe_cert as P, probe_order_exact as poe
from ptid.runs.node_study import BASE_KW, Simulator

X = 5


@pytest.mark.parametrize("layout, kw", [("A1", 10), ("M1", 10), ("A2s2", 14), ("M2s", 14), ("A2p", 15), ("M2p", 15),
                                        ("N0", 11), ("M0", 11)])
def test_the_cap_follows_the_number_of_customers(layout, kw):
    f = replace(mc.make_main(layout, 81, 0, "dev"), hours=24*(X+1))
    data = Simulator(f).hours(0, 24)
    assert np.isclose(P.order_cap(data, f)*BASE_KW, kw)


def test_the_cap_reads_no_demand_and_no_simulator():
    data = dict(P=np.full((120, 40), np.nan))           # readings it must not use
    assert np.isclose(P.order_cap(data)*BASE_KW, 8)
    assert np.isclose(P.order_cap(data, object())*BASE_KW, 8)
    assert np.isclose(P.order_cap(dict(P=np.zeros((1, 1))))*BASE_KW, 1)


def test_the_version_is_recorded():
    assert P.CAP_VERSION == 3
    assert P.run_switches()["cap"] == dict(version=3, kw_per_customer=.2)


def test_none_means_no_limit_and_a_number_still_limits():
    mc.probe_settings(mc.PROBE_BUDGET)
    assert poe.HOMES == node_probe2.HOMES == poe.NO_LIMIT
    assert node_probe2.CAPS[node_probe2.ARM] == (float("inf"), float("inf"))
    psi = node_probe.PS.psi
    mc.probe_settings((12, 2000, 30000, 20000))
    assert poe.HOMES == 12 and node_probe2.CAPS[node_probe2.ARM] == (2000., 30000.) and node_probe.PS.psi == psi
    mc.probe_settings(mc.PROBE_BUDGET)


def test_the_effectiveness_needs_no_floor():
    assert 0 < P.kappa_of(-50., 100., .5) <= 1. and P.kappa_of(0., 0., .5) == pytest.approx(1.)
    assert 0 < P.kappa_of(0., 400., .5) < .25           # evidence that never arrives: below the old floor, still positive


def toy(prices, homes=10):
    """Ten customers, one question, each with offers of 0.5 and 1 kW at its own price: the operator sees offers only."""
    n = homes
    eye = np.eye(n)*3e-2
    lead = dict(s=np.zeros(n), ds=eye, y=np.zeros(n), dy=eye, cov=np.zeros((n, n)))
    rival = dict(s=np.full(n, 1e-5), ds=0*eye, y=np.zeros(n), dy=eye, cov=np.zeros((n, n)))
    offers = {i: [(s*k/BASE_KW, prices[i]*k) for s in (1, -1) for k in (.5, 1.)] for i in range(n)}
    return (SimpleNamespace(n=n, sigma2=1e-8), {"T": lead, "r": rival}, "T", {"r": 3.}, dict(v0sq=1., pcc=.1), np.ones(n),
            np.ones(n), 100/BASE_KW), offers


def test_the_order_depends_on_the_offers_not_on_the_flat_prices():
    """Arbitrary offers: changing the simulated market's flat prices moves nothing once the offers are given."""
    args, offers = toy(np.linspace(.1, 5., 10))
    mc.probe_settings(mc.PROBE_BUDGET)
    u, _ = P.order(*args, float("inf"), offers=offers)
    assert u is not None
    node_probe.PS = replace(node_probe.PS, price_up=99., price_down=.01)
    v, _ = P.order(*args, float("inf"), offers=offers)
    mc.probe_settings(mc.PROBE_BUDGET)
    assert np.array_equal(u, v)
