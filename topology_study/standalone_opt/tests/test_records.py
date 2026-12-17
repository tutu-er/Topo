"""opt.records (DESIGN.md 5.4; 10 test_records): a stub job on the real SMOKE feeder (Algorithm 1, the certificate and
the day stubbed; no solver) writes a row with every schema field and reads it back; final() checks the tree it is
given; options and Settings read back; the hourly rounding; the accuracy conventions (load at the PCC, a kept {i, n}
line); solver_summary on synthetic logs; log_full at MAX; core.reset() and Capture."""
from __future__ import annotations

from dataclasses import asdict, replace
from types import SimpleNamespace

import numpy as np
import pytest

from opt import alg1, cases, certify, core, day, options, records, run
from opt.options import PRESETS

OPT = PRESETS["OPT"]
SCHEMA_KEYS = {"schema", "key", "case", "point", "x", "k", "eta_hours", "options", "registered", "settings", "climbs",
               "end_rule", "world", "constants", "days", "host", "python", "gurobi", "kernel", "commit", "start",
               "final", "solver", "seconds"}


@pytest.fixture(autouse=True)
def clean_globals():
    core.reset()
    yield
    core.reset()


def entry(status, gap=None, kind="node"):
    return dict(step="loop", **{"pass": 1}, kind=kind, size=3, seconds=.1, status=status, incumbent=None, bound=None,
                gap=gap, rel_gap=None)


@pytest.fixture
def smoke():
    f = cases.case(cases.Synthetic("SMOKE"), days=3)
    true = [tuple(int(i) for i in C) for C in core.truth(f)[0]]
    roots = [tuple(L) for L in core.root_lines(f)]
    return SimpleNamespace(f=f, true=true, roots=roots)


@pytest.fixture
def stub_job(monkeypatch, smoke):
    model = SimpleNamespace(penalty="p2", eta_hours=48, eta=.3, beta=1., alpha=.1, N=12, T=48, leaves=smoke.f.n)
    outcome = dict(tree=[list(C) for C in smoke.true], found=[True]*len(smoke.roots),
                   certified=[True]*len(smoke.roots), extra_big=[], wrong=0)
    summary = dict(certified=len(smoke.roots), found=len(smoke.roots), wrong=0, false_cabinets=0, full_wrong=0,
                   full=[])

    def algorithm1(data, o, *, price):
        core.LOG.append(entry(2))
        core.LOG.append(entry(9, gap=2.3))
        core.SOLVES.append((3, .5, 2, 0.))
        return alg1.Fit(tree=smoke.true, model=model, H=5., moves=[], gate=dict(load=False, share=0.), stop="stable",
                        passes=[dict(added=[], polish=0)], trace=dict(kept="new"), seconds=1.,
                        settings=asdict(options.settings(o)))

    def run_day(f, sim, data, tree, first_hour, d, o, *, eta_hours):
        with core.Capture(f"day{d}.hours") as h:
            core.LOG.append(entry(2))
        with core.Capture(f"day{d}.end") as e:
            core.SOLVES.append((4, 1., 9, .01))
        price = options.price(o, eta_hours)
        hourly = [dict(hour=0, order={"3": .1}, cost=1., solver=dict(status="optimal")),
                  dict(hour=1, order={}, cost=0., solver=dict(status="time limit"))]
        row = dict(day=d, **outcome, targets=dict(lead_tree=[]), hourly=hourly,
                   switches=dict(start_climb=False, switch_climb=False,
                                 penalty=dict(kind=price[0], eta_hours=price[1], eta=.3)),
                   price=records.price_record(model),
                   end=dict(rule="dual", certificate=summary, price=records.price_record(model)),
                   solver=dict(hours=h.record(), end=e.record()))
        data = sim.hours(0, first_hour+24)
        return data, list(tree), records.plain(row)

    monkeypatch.setattr(alg1, "algorithm1", algorithm1)
    monkeypatch.setattr(certify, "certificate", lambda m, tree, f: (outcome, summary))
    monkeypatch.setattr(day, "run_day", run_day)
    return SimpleNamespace(model=model)


def test_row_schema_and_read_back(stub_job, smoke, tmp_path):
    o = replace(OPT, climb="D1")
    row = run.run_point(cases.Synthetic("SMOKE"), "2+1", o)
    assert set(row) == SCHEMA_KEYS and row["schema"] == records.SCHEMA
    assert row["key"] == dict(case="SMOKE", point="2+1", options_digest=options.digest(o))
    assert set(row["world"]) == {"kind", "share", "battery_share", "battery", "export_auth", "load", "defer",
                                 "rebound", "sizes", "prices"} and row["world"]["kind"] == "menus"
    assert {"load", "gate", "stop", "passes", "trace", "accuracy", "certificate", "outcome", "price", "solver",
            "seconds", "settings", "tree", "H", "moves"} <= set(row["start"])
    assert row["start"]["load"] is False and row["start"]["stop"] == "stable"
    assert row["start"]["price"]["eta_hours"] == 48 and row["eta_hours"] == 48
    d = row["days"][0]
    assert d["switches"]["start_climb"] is False and d["price"]["kind"] == "p2"
    assert row["final"]["source"] == "day 1" and row["final"]["accuracy"]["mast"] == 1.0
    assert row["case"]["days"] == 3 and row["case"]["hours"] == 72 and row["case"]["synthetic"] is True
    assert row["climbs"] == dict(start_climb=True, switch_climb=False) and row["end_rule"]["day_end"] == "dual"
    assert row["end_rule"]["dual_tie"] == day.DUAL_TIE and row["settings"]["end_val0"] is None
    assert row["constants"]["K"] == 9 and row["constants"]["threads"] == 1
    assert row["kernel"]["study_rev"] == core.kernel_info()["study_rev"]
    # options and Settings read back
    assert options.from_key(row["options"]["key"]) == o
    assert row["settings"]["loop"] == records.plain(asdict(options.settings(o)))
    assert row["settings"]["first"] == records.plain(asdict(options.first_settings(o)))
    assert row["registered"] == records.plain(options.registration(o, (2, 1)))
    # written atomically and read back
    path = tmp_path/records.file_name(cases.Synthetic("SMOKE"), run.Point(2, 1), o)
    records.write_row(path, row)
    assert records.read_rows(tmp_path) == [records.plain(row)] and not list(tmp_path.glob("*.tmp"))
    # the solver summary: the start's capture and the day's two
    s = row["solver"]
    assert set(s["by_stage"]) == {"start", "day1.hours", "day1.end"}
    assert s["by_stage"]["start"]["proved"] == 1 and s["by_stage"]["start"]["stopped"] == 1
    assert s["by_stage"]["start"]["max_gap_H"] == 2.3 and s["by_stage"]["day1.end"]["node_stopped"] == 1
    assert s["orders"]["optimal"] == 1 and s["orders"]["time_limit"] == 1 and s["log_full"] is False


def test_val0_head_has_end_settings(stub_job):
    row = run.run_point(cases.Synthetic("SMOKE"), "2+1", replace(OPT, day_end="val0"))
    assert row["settings"]["end_val0"] == records.plain(asdict(options.settings(PRESETS["VAL0"])))
    assert row["end_rule"]["val0"]["settings"] == "VAL0" and row["end_rule"]["val0"]["margin"] == 0.


def test_x0_row_final_is_the_start(stub_job):
    row = run.run_point(cases.Synthetic("SMOKE"), "3+0", OPT)
    assert row["days"] == [] and row["final"]["source"] == "start" and row["eta_hours"] is None


def test_final_checks_the_tree(smoke):
    row = dict(days=[], start=dict(tree=[list(C) for C in smoke.true], outcome={}, certificate=None))
    assert records.final(smoke.f, smoke.true, row)["accuracy"]["mast"] == 1.0
    with pytest.raises(ValueError):
        records.final(smoke.f, smoke.true[1:], row)


def test_hourly_rounding():
    log = [dict(hour=0, cost=12.345, order={3: .001234567891, 1: -.002}), dict(hour=1, cost=.04, order=None)]
    out = day.hourly_of(log)
    assert out[0]["cost"] == 12.3 and out[1]["cost"] == 0. and out[1]["order"] == {}
    assert out[0]["order"] == {3: round(.001234567891*core.BASE_KW, 6), 1: round(-.002*core.BASE_KW, 6)}


def test_accuracy_load_at_pcc_and_kept_meter_load_line(smoke):
    """The grouping convention: a line of all n meters (the load at the PCC, without leaf n) is no extra line; a kept
    {i, n} line is a one-meter grouping, dropped, so meter i's path stays right."""
    n = smoke.f.n
    base = records.accuracy(smoke.f, smoke.true)
    with_pcc = records.accuracy(smoke.f, smoke.true+[tuple(range(n))])
    with_leaf = records.accuracy(smoke.f, smoke.true+[(0, n)])
    for a in (with_pcc, with_leaf):
        assert a["extra"] == 0 and a["right"] == base["right"] == 1.0 and a["f1"] == base["f1"] == 1.0
        assert a["mast"] == 1.0 and a["convention"] == cases.CONVENTION


def test_certified_lines_from_outcome_and_full(smoke, monkeypatch):
    roots = [(0, 1, 2, 3), (8, 9, 10, 11)]                  # SMOKE has no cabinet lines: two given ones
    monkeypatch.setattr(core, "root_lines", lambda f: roots)
    outcome = dict(certified=[True]+[False]*(len(roots)-1),
                   extra_big=[dict(line=[0, 1, 2, 3, 4, 5, 6], decided=True), dict(line=[8, 9], decided=False)])
    summary = dict(full=[dict(line=[2, 3], decided=True)])
    got = records.certified_lines(smoke.f, outcome, summary)
    assert got == [roots[0], (0, 1, 2, 3, 4, 5, 6), (2, 3)]


def test_solver_summary_counts():
    cap = lambda name, log, solves, full=False: dict(name=name, log=log, solves=solves, log_full=full, seconds=0.)
    row = dict(start=dict(solver=cap("start", [entry(2), entry(2), entry(9, 1.5)], [[2, .1, 2, 0.], [3, 1., 9, .2]])),
               days=[dict(hourly=[dict(solver=dict(status="optimal")), dict(solver=dict(status="time limit")),
                                  dict(solver=dict(status="empty")), dict(order=None)],
                          solver=dict(hours=cap("day1.hours", [entry(9, 4.6)], []),
                                      end=cap("day1.end", [], [], True)))])
    s = records.solver_summary(row)
    assert s["by_stage"]["start"] == dict(proved=2, stopped=1, node_proved=1, node_stopped=1, max_gap_H=1.5,
                                          stopped_gaps_H=[1.5], stopped_gaps_m=[round(1.5/core.M, 4)],
                                          stopped_kinds={"node": 1}, log_full=False)
    assert s["by_stage"]["day1.hours"]["stopped_gaps_m"] == [round(4.6/core.M, 4)]
    assert s["orders"] == dict(optimal=1, time_limit=1, empty=1)
    assert s["log_full"] is True and s["inconclusive"] is True


def test_log_full_at_max(monkeypatch):
    monkeypatch.setattr(core.solvelog, "MAX", 3)
    with core.Capture("x") as c:
        for _ in range(5):
            if len(core.LOG) < core.solvelog.MAX:
                core.LOG.append(entry(2))
    assert c.log_full is True and len(c.log) == 3
    core.LOG.clear()
    with core.Capture("y") as c:
        core.LOG.append(entry(2))
    assert c.log_full is False


def test_reset_clears_every_global_and_sets_threads():
    core.LOG.append(entry(2))
    core.STAGE[:] = ["certificate", 3]
    core.SOLVES.append((1, 1., 2, 0.))
    core.CLIMBS.append((1, True))
    core.DAY_MODEL.append("m")
    core.LAST_REFIT["x"] = 1
    core.LAST_FINISH["x"] = 1
    core.LAST_SEARCH[:] = [dict(), 1., [1]]
    core.search.THREADS = 8
    core.reset()
    assert core.LOG == [] and core.STAGE == ["other", None] and core.SOLVES == [] and core.CLIMBS == []
    assert core.DAY_MODEL == [] and core.LAST_REFIT == {} and core.LAST_FINISH == {}
    assert core.LAST_SEARCH == [None, 0., []] and core.search.THREADS == 1


def test_capture_slices_without_clearing():
    core.LOG.append(entry(2))
    core.SOLVES.append((1, 1., 2, 0.))
    with core.Capture("a") as a:
        core.LOG.append(entry(9, 1.))
        core.SOLVES.append((2, 1., 9, .1))
    assert len(core.LOG) == 2 and len(core.SOLVES) == 2                  # nothing cleared
    assert [e["status"] for e in a.log] == [9] and a.solves == [(2, 1., 9, .1)]
    assert a.record()["name"] == "a" and a.record()["solves"] == [[2, 1., 9, .1]]


def test_plain_and_file_name():
    x = records.plain(dict(a=np.int64(3), b=np.array([1., 2.]), c=(1, 2), d={1: np.float64(.5)}, e={3, 1}))
    assert x == dict(a=3, b=[1., 2.], c=[1, 2], d={"1": .5}, e=[1, 3])
    name = records.file_name(cases.parse("M2p:81:0:board:0.10:homes"), run.Point(5, 1), OPT)
    assert ":" not in name and name.startswith("M2p_81_0_board_0.10_homes__5+1__") and name.endswith(".json")


def test_file_name_ends_in_the_full_options_digest():
    """The file name carries the digest of the full options, never the effective one (5.3): forms that share their
    effective options at x + 0 (OPT and OPT with day_end val0 or climb D0; D and D3) get distinct files, so `run`
    never overwrites one with the other."""
    cid, point = cases.parse("A1:81:0"), run.Point(8, 0)
    forms = (OPT, replace(OPT, day_end="val0"), replace(OPT, climb="D0"), PRESETS["D"], PRESETS["D3"])
    for o in forms:
        assert records.file_name(cid, point, o).endswith("__"+options.digest(o)+".json")
    assert len({options.digest(options.effective(o, point)) for o in forms[:3]}) == 1
    assert options.digest(options.effective(forms[3], point)) == options.digest(options.effective(forms[4], point))
    assert len({records.file_name(cid, point, o) for o in forms}) == len(forms)


def test_price_record_and_penalty_of(monkeypatch):
    m = SimpleNamespace(penalty="p2", eta_hours=120, eta=np.float64(.3), beta=1., alpha=.2, N=np.int64(40), T=144,
                        leaves=12)
    assert records.price_record(m) == dict(kind="p2", eta_hours=120, eta=.3, beta=1., alpha=.2, N=40, T=144,
                                           leaves=12)
    seen = []
    monkeypatch.setattr(core, "information_ratio", lambda P, Q: seen.append(len(P)) or .7)
    passive = dict(P=np.zeros((144, 2)), Q=np.zeros((144, 2)))
    assert records.penalty_of(passive, ("p2", 120)) == dict(kind="p2", eta_hours=120, eta=.7) and seen == [120]
    assert records.penalty_of(passive, ("orig", None))["eta_hours"] is None and seen[-1] == 144
