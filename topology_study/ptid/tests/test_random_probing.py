"""Phase Q (2026-12-16, the user: "add [a budget-matched random probing baseline] on development seeds 81-86 at 5 + 1,
matching procurement expenditure, resource availability, physical constraints, initial trees and exogenous data"):
probe_cert.RANDOM is off by default, and a random order stays within the hour's CNY, the homes limit, the power cap and
every tree's voltage band, uses only the participants' own offers, and is reproducible per (repetition, case, hour).
day_replay's plan is the proposed day's order hours with their CNY."""
import importlib.util
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from ptid.runs import node_probe, probe_cert as P, probe_order_exact as poe

N = 20


def case(cap=1., seed=0, band_tight=False):
    """A synthetic hour: N meters, every one with four offers each way; the leader and one rival with small linear
    voltage effects (a tight band makes some single offers infeasible)."""
    rng = np.random.default_rng(seed)
    offers = {i: [(s*k*.01, round(k*(1.+i/10), 2)) for s in (1., -1.) for k in (1, 2, 3, 4)] for i in range(N)}
    dy = lambda: np.diag(rng.uniform(.5, 1.5, N))*(8. if band_tight else .1)
    trees = [dict(y=np.zeros(N), dy=dy()), dict(y=np.zeros(N), dy=dy())]
    return SimpleNamespace(model=SimpleNamespace(n=N, sigma2=1e-6), lead=trees[0], rivals={"R": trees[1]},
                           forecast=dict(v0sq=1., pcc=0.), up=np.full(N, .04), down=np.full(N, .04), max_total=cap,
                           offers=offers)


def test_random_is_off_by_default():
    assert P.RANDOM is None


def test_random_order_respects_every_limit():
    for seed in range(20):
        for budget, cap, tight in ((5., 1., False), (40., .05, False), (400., 1., True), (1e4, 1., False)):
            c = case(cap, seed, tight)
            u = P.random_order(c, budget, np.random.default_rng(seed))
            if u is None:
                continue
            chosen = np.flatnonzero(u)
            assert len(chosen) <= poe.HOMES
            assert np.abs(u).sum() <= cap+1e-12
            cost = 0.
            for i in chosen:                    # each amount is one of the participant's own offers
                hit = [cst for a, cst in c.offers[int(i)] if abs(a-u[i]) < 1e-15]
                assert hit, (i, u[i])
                cost += hit[0]
            assert cost <= budget+1e-9
            assert node_probe.band_ok([c.lead, c.rivals["R"]], u, c.forecast, c.model.sigma2)


def test_random_order_fills_the_budget_when_it_can():
    """With room for more homes the order adds participants while an offer still fits, so little budget is left."""
    c = case(cap=10., seed=3)
    u = P.random_order(c, 5., np.random.default_rng(1))
    cost = sum(next(cst for a, cst in c.offers[int(i)] if abs(a-u[i]) < 1e-15) for i in np.flatnonzero(u))
    cheapest = min(cst for opts in c.offers.values() for _, cst in opts)
    assert 5.-cost < cheapest or np.count_nonzero(u) == poe.HOMES


def test_random_order_skips_offers_beyond_the_budget():
    c = case()
    c.offers = {0: [(.01, 50.)], 1: [(-.01, 1.)]}
    for s in range(10):
        u = P.random_order(c, 5., np.random.default_rng(s))
        assert u is not None and u[0] == 0. and u[1] == -.01


def test_random_streams_are_reproducible_and_distinct():
    c = case(cap=10.)
    draw = lambda name, rep, h: P.random_order(c, 30., P.random_seed(name, rep, h))
    a = draw("main_edp_dev_M1_0_n52_s81", 1, 5)
    assert np.array_equal(a, draw("main_edp_dev_M1_0_n52_s81", 1, 5))
    others = [draw("main_edp_dev_M1_0_n52_s81", 2, 5), draw("main_edp_dev_A1_0_n52_s81", 1, 5),
              draw("main_edp_dev_M1_0_n52_s81", 1, 6)]
    assert all(not np.array_equal(a, b) for b in others)


def test_plan_is_the_proposed_days_order_hours():
    spec = importlib.util.spec_from_file_location(
        "day_replay", Path(__file__).resolve().parents[2]/"experiments/node_miqp/diagnostics/day_replay.py")
    dr = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(dr)
    hourly = [dict(hour=0, order={"3": 1.2}, cost=12.5), dict(hour=1, order={}, cost=0.),
              dict(hour=2, order=None, cost=0.), dict(hour=7, order={"1": -.5, "4": .3}, cost=40.1)]
    row = dict(splits={"1": dict(days=[dict(hourly=hourly)])})
    assert dr.plan_of(row, 1) == {0: 12.5, 7: 40.1}
