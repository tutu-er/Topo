"""Parameter integrity (2026-12-19 audit, P0.3): the budget is never silently reset, model.ETA_HOURS never leaks out of
a run, zero budgets and a custom psi are applied as given, and the M set's order cap reads only the hours it is given.

    python -m pytest -q test_parameters.py          # from the standalone directory (needs data/, setup_data.py)
"""
import numpy as np
import pytest

import alg2
import cases
from topo.method import model as model_module
from topo.runs import node_probe, node_probe2, probe_cert, probe_order_exact
from topo.runs.node_study import Simulator


def applied():
    return (probe_order_exact.HOMES, *node_probe2.CAPS[node_probe2.ARM], node_probe.PS.psi*node_probe.M)


@pytest.fixture(autouse=True)
def restore():
    before = alg2._CURRENT[0], model_module.ETA_HOURS
    yield
    alg2.configure(before[0])
    model_module.ETA_HOURS = before[1]


def test_custom_budget_is_not_reset_by_a_later_configure_none():
    alg2.configure((5, 300., 4000., 1000.))
    alg2.configure()                                # what start() and day() call without a budget
    assert applied() == pytest.approx((5, 300., 4000., 1000.))


def test_zero_budgets_are_applied_not_replaced():
    alg2.configure((0, 0., 0., 0.))
    assert applied() == (0, 0., 0., 0.)
    alg2.configure()
    assert applied() == (0, 0., 0., 0.)


def test_custom_psi():
    alg2.configure((12, 2000., 30000., 5000.))
    assert node_probe.PS.psi == pytest.approx(5000./node_probe.M)


@pytest.mark.parametrize("bad", [(12, 2000., 30000.), (12, -1., 30000., 20000.), (1.5, 1., 1., 1.),
                                 (12, float("nan"), 1., 1.), (True, 1., 1., 1.)])
def test_bad_budgets_are_refused(bad):
    with pytest.raises(ValueError):
        alg2.configure(bad)


def test_consecutive_independent_runs_set_their_own_budget():
    """ladder(budget=...) applies its own budget each time: a custom run never carries into the next default run."""
    alg2.configure((3, 10., 10., 10.))
    alg2.configure(alg2.BUDGET)                     # what ladder() does with its default
    assert applied() == pytest.approx(alg2.BUDGET)


def test_eta_is_restored_after_the_block_and_after_an_error():
    model_module.ETA_HOURS = None
    with alg2.eta(120):
        assert model_module.ETA_HOURS == 120
    assert model_module.ETA_HOURS is None
    with pytest.raises(RuntimeError):
        with alg2.eta(96):
            raise RuntimeError
    assert model_module.ETA_HOURS is None


@pytest.mark.parametrize("passive", [96, 120, 168])
def test_m_cap_reads_only_the_hours_of_the_data(passive):
    """Different observation lengths: the M cap is AGG_SHARE x the mean summed demand over exactly the data's hours,
    never the probing day's (the case holds passive + 24 hours)."""
    f = cases.case("M2s", 81, 1, days=passive//24+1)
    data = Simulator(f).hours(0, passive)
    dem = f.demand(0)[0]
    want = probe_cert.AGG_SHARE*float(dem[:4*passive].sum(1).mean())
    assert len(data["P"]) == passive
    assert probe_cert.order_cap(data, f) == pytest.approx(want, rel=1e-12)
    leaked = probe_cert.AGG_SHARE*float(dem[:4*f.hours].sum(1).mean())
    assert f.hours == passive+24 and not np.isclose(leaked, want, rtol=1e-9)
