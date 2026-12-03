"""A case's data do not depend on its length (main_cases.DATA_HOURS, later_days; the user, 2026-12-03: "whenever we need
a specific length of data, on the same seed, we should have the same data"): hour h is the same in a case of 2, 4, 8 or
10 days, for the loads, the PCC voltage, the microgrids' PV and batteries and every hidden source; and x + 1 reads the
same data as (x + 1) + 0 on every length. The 8-day data themselves did not change (checked bit for bit against the
data before the change, 2026-12-03). Run from topology_study:
    python -m pytest -q ptid/tests/test_case_length.py"""
from dataclasses import replace

import numpy as np
import pytest

from ptid.runs import main_cases as mc
from ptid.runs.node_study import Simulator, join

DAYS = (2, 4, 8, 10)


def of_length(f, days):
    return replace(f, hours=24*days)


@pytest.mark.parametrize("layout,seed", [("A1", 81), ("A2p", 83), ("M1", 81), ("M2p", 83), ("M0", 82)])
def test_loads_are_the_same_at_every_length(layout, seed):
    """M1_0 s81 and M0_0 s82 started their PV window a day earlier at 9 days before the change."""
    f = mc.make_main(layout, seed, 0, "dev")
    longest = [np.asarray(a) for a in of_length(f, max(DAYS)).loads()]
    for d in DAYS:
        for a, b in zip(of_length(f, d).loads(), longest):
            assert np.array_equal(a, b[:len(a)]), (layout, d)
        p = of_length(f, d).demand(0)[0]                         # probe_cert.order_cap's demand
        assert np.array_equal(p, of_length(f, max(DAYS)).demand(0)[0][:len(p)])


@pytest.mark.parametrize("kind", ["homes", "lights", "charger", "pv"])
def test_hidden_sources_are_the_same_at_every_length(kind):
    fits = lambda f: f.start+24*(max(DAYS)+1) <= mc.pool_profiles(f.pool).shape[1]     # 10 days inside the profiles
    f = next(f for i in range(4) for f in [mc.make_main("A2p", 81, i, "dev")] if fits(f))
    f = replace(f, hidden=("cabinet", .10, kind))
    _, p10, q10 = of_length(f, max(DAYS)).hidden_load()
    for d in DAYS:
        bus, p, q = of_length(f, d).hidden_load()
        assert bus == 900 and len(p) == 4*24*(d+1)
        assert np.array_equal(p, p10[:len(p)]) and np.array_equal(q, q10[:len(q)]), (kind, d)


def test_x_plus_one_reads_the_same_data_as_x_plus_one_passive_days():
    """4 + 0 against 3 + 1 (no order), and the 4-day case against the first 4 days of the 8-day case: equal up to the
    power flow's round-off."""
    f = mc.make_main("M2p", 81, 0, "dev")
    sim4, sim8 = Simulator(of_length(f, 4)), Simulator(f)
    passive = sim4.history()
    probing = sim4.hours(0, 72)
    for h in range(24):
        probing = join(probing, sim4.hours(72+h, 1))
    first4 = sim8.hours(0, 96)
    for k in passive:
        assert np.allclose(passive[k], probing[k], rtol=0, atol=1e-9), k
        assert np.allclose(passive[k], first4[k], rtol=0, atol=1e-9), k
