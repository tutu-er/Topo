"""diagnostics/of_check.py (OF's procurement check, EXPERIMENTS.md "OF paired seed-81 check") on toy logs: the hour's
order matching (pure), then days logged from the real worlds of two seed-81 cases at 5 + 1 (A1_0's homes, M2p_1's
microgrids; 3 hours, orders picked from the hour's own menus): such a day passes; an order resized by 10%, an hour over
its budget or a settled CNY changed in the log fails it; on a day of the battery world version 1 (before OF) an M block
cut below its own range is counted as resized, not failed. Run from topology_study:
    python -m pytest -q ptid/tests/test_of_check.py"""
import copy
import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from ptid.runs import households as hh, main_cases as mc
from ptid.runs.node_study import BASE_KW, Simulator

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"experiments"/"node_miqp"/"diagnostics"))
import of_check as oc                                       # noqa: E402

START = 120                                                 # the 5 + 1 probing day
BUDGET = dict(homes=12., cap_hour=2000., cap_day=30000., value=20000.)


def test_hour_orders_matches_the_menus():
    offers = {3: [(-.02, 8.), (-.01, 4.), (.01, 1.2), (.02, 2.4)], 7: [(.005, .6)]}
    x = oc.hour_orders({"3": -2.0, "7": .5}, None, offers, False, 2, None, 100., 4)      # kW, base 100 kW
    assert x["u"] == {3: -.02, 7: .005} and x["not_offer"] == [] and abs(x["cny"]-8.6) < 1e-12
    x = oc.hour_orders({"3": -2.0000004}, None, offers, False, 2, None, 100., 4)        # within the log's 1e-6 kW
    assert x["not_offer"] == []
    x = oc.hour_orders({"3": -1.8, "5": .5}, None, offers, False, 2, None, 100., 4)     # resized; no menu at 5
    assert x["not_offer"] == [3, 5] and x["cny"] is None
    acc = {"3": -2.0000000000001}                                                       # M: the unrounded accepted kW
    x = oc.hour_orders({"3": -2.0}, acc, offers, True, 2, None, 100., 4)
    assert x["not_offer"] == [] and x["u"][3] == -2.0000000000001/100.
    x = oc.hour_orders({"3": -1.9}, {"3": -1.9}, offers, True, 2, None, 100., 4)
    assert x["not_offer"] == [3]
    up, down = np.array([0., 0., 0., .04]), np.array([0., 0., 0., .02])                 # version 1: no M menu
    x = oc.hour_orders({"3": 3.0, "0": .1}, {"3": 3.0, "0": .1}, {}, True, 1, (up, down), 100., 4)
    assert x["own"] == [3] and x["resized"] == [0] and x["not_offer"] == [] and x["cny"] is None
    assert oc.own_block(.04, .02, -.015, 4) and not oc.own_block(.04, .02, -.016, 4)
    assert not oc.own_block(0., 0., .01, 4)


def test_the_cap_by_the_rows_version():
    """OF + CAP: the power cap as the row's code computed it, by its cap version (no record: 1, before CAP): an M case's
    version-1 cap read the probing day's own demand, version 2 the passive days' only, version 3 (probe_cert.order_cap)
    the number of customers; an A
    case's is the passive data's in both."""
    from ptid.runs import probe_cert as P
    for layout, draw, m_set in (("M2p", 1, True), ("A1", 0, False)):
        f = replace(mc.make_main(layout, 81, draw, "dev"), hours=START+24)
        passive = Simulator(f).hours(0, START)
        v3, v2, v1 = (oc.cap_of(f, passive, v) for v in (3, 2, 1))
        assert v3 == P.order_cap(passive, f)
        if m_set:
            demand = f.demand(0)[0]
            assert v1 == .25*float(demand[:4*f.hours].sum(axis=1).mean()) and v1 != v2
            assert v2 == .25*float(demand[:4*START].sum(axis=1).mean())
        else:
            assert v1 == v2 == .25*float(np.abs(passive["P"]).mean(axis=0).sum())
    assert oc.cap_version_of({}) == 1 and oc.cap_version_of({"switches": {"cap": {"version": 2}}}) == 2


def logged_day(layout, draw, version=2, cut=None):
    """A toy row: the seed-81 case at 5 + 1 in the battery world, its first 3 hours ordered from the hour's own menus
    (each hour the 2 meters of the largest offers, their largest offer; `cut`: the first order cut to this share of its
    own range, as the version-1 band did), every hour delivered and logged as probe_day logs it."""
    mc.probe_settings((12, 2000, 30000, 20000))
    f = replace(mc.make_main(layout, 81, draw, "dev"), hours=START+24)
    sim = Simulator(f)
    w = hh.world(f, sim, START, "battery")
    hourly, total = [], 0.
    for h in range(3):
        offers = w.menu(h)
        top = sorted(offers, key=lambda i: -max(abs(a) for a, _ in offers[i]))[:2]
        u = np.zeros(f.n)
        for i in top:
            u[i] = max(offers[i], key=lambda o: abs(o[0]))[0]
        if cut is not None and h == 0:
            u[top[0]] *= cut
        cost = hh.flat_cost(u) if version == 1 and getattr(f, "der", "") else w.committed(u, offers)
        _, _, dl = w.deliver(h, u)
        total += cost
        hourly.append(dict(hour=h, order={int(i): round(float(u[i])*BASE_KW, 6) for i in np.flatnonzero(u)},
                           cost=round(cost, 1), delivery=dl))
    day = dict(hourly=hourly, cost=total, settled=sum(e["delivery"]["settled"] for e in hourly))
    S = dict(hours=f.hours, pf=list(f.pf), days=[day],
             switches=dict(world=dict(kind="battery", battery_world=dict(version=version))))
    return dict(feeder=f.name, budget=dict(BUDGET), switches=[], refit_arm="VAL0", splits={"1": S})


def run(tmp_path, rows, name="x.jsonl"):
    p = tmp_path/name
    p.write_text("".join(json.dumps(r, default=float)+"\n" for r in rows), encoding="utf-8")
    try:
        return oc.main([str(p), "--expect", str(len(rows)), "--json", str(tmp_path/"of.json")])
    finally:
        mc.probe_settings((12, 2000, 30000, 20000))


@pytest.fixture(scope="module")
def days():
    try:
        return {x: logged_day(*x) for x in (("A1", 0), ("M2p", 1))}
    finally:
        mc.probe_settings((12, 2000, 30000, 20000))


def test_days_from_the_menus_pass(tmp_path, days, capsys):
    assert run(tmp_path, list(days.values())) == 0
    out = capsys.readouterr().out
    assert "OF CHECK PASSED" in out
    recs = json.loads((tmp_path/"of.json").read_text(encoding="utf-8"))
    assert [r["set"] for r in recs] == ["A", "M"] and all(r["orders"] == 6 and r["resized"] == 0 for r in recs)
    assert all(abs(r["committed"]-r["committed_logged"]) < 1e-6 and r["settled"] > 0 for r in recs)
    assert all(r["drift"] == dict(settled=0.) for r in recs)       # point 7: settled logged at full precision


@pytest.mark.parametrize("which", ["A1", "M2p"])
def test_a_resized_order_fails(tmp_path, days, capsys, which):
    r = copy.deepcopy(days[next(k for k in days if k[0] == which)])
    e = r["splits"]["1"]["days"][0]["hourly"][1]
    i = next(iter(e["order"]))
    e["order"][i] = round(e["order"][i]*.9, 6)
    if which == "M2p":
        e["delivery"]["accepted"][i] *= .9
    assert run(tmp_path, [r]) == 1
    assert "order not one of its participant's offers" in capsys.readouterr().out


def test_budget_and_settlement_are_checked(tmp_path, days, capsys):
    r = copy.deepcopy(days[("A1", 0)])
    r["budget"]["cap_hour"] = 1.                            # every hour above its budget
    assert run(tmp_path, [r]) == 1 and "hour over its budget" in capsys.readouterr().out
    r = copy.deepcopy(days[("M2p", 1)])
    r["splits"]["1"]["days"][0]["hourly"][0]["delivery"]["settled"] += 1.
    assert run(tmp_path, [r]) == 1 and "settled not reproduced" in capsys.readouterr().out
    r = copy.deepcopy(days[("A1", 0)])
    r["budget"]["homes"] = 1.
    assert run(tmp_path, [r]) == 1 and "over HOMES" in capsys.readouterr().out


def test_version_1_counts_resized_blocks(tmp_path, capsys):
    try:
        r = logged_day("M2p", 1, version=1, cut=.6)
    finally:
        mc.probe_settings((12, 2000, 30000, 20000))
    assert run(tmp_path, [r]) == 0
    out = capsys.readouterr().out
    assert "OF CHECK PASSED" in out and "5 own-range blocks, 1 resized" in out
