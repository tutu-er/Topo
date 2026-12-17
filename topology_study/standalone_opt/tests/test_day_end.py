"""The day ends (DESIGN.md 6.1-6.3, 10 test_day_end): D's dual end chooses by raw H with the tie rule, the shared
start, the single end, the load leaf, VAL0's Settings in end_val0 whatever the options, the hours' climbs apart from
the end's, the price handed to every Model of the day, the hourly rounding and the chaining of two days. The kernel's
first_tree, probe_day, day_end and score, alg1.loop_from and the certificate are stubbed: no solver, no data (the
load-leaf test uses the real kernel on_leaves on a tiny fake model)."""
from __future__ import annotations

from dataclasses import asdict, replace
from types import SimpleNamespace

import numpy as np
import pytest

from opt import alg1, certify, core, day, options, records
from opt.options import PRESETS

OPT = PRESETS["OPT"]
N0 = [(0, 1), (2, 3)]
L0 = [(0, 1), (0, 1, 2)]                 # canonical order (alg1.lines sorts)


class FakeModel(SimpleNamespace):
    pass


def fake_model(n=4, load=False):
    return FakeModel(n=n, leaves=n+1 if load else n, penalty="p2", eta_hours=48, eta=.5, beta=1., alpha=.1, N=100,
                     T=72)


@pytest.fixture(autouse=True)
def clean_globals():
    """The stubs fill the kernel's process-global records (CLIMBS, DAY_MODEL, LAST_*): reset them after each test, so
    no test leaks into another module's (test_seams reads DAY_MODEL)."""
    yield
    core.reset()


@pytest.fixture
def end_stubs(monkeypatch):
    """first_tree returns N0 on a fake model; loop_from returns the H that `H` maps each start to (a start tree's key);
    the certificate records the tree it was asked for."""
    calls = dict(first=[], loop=[], cert=[])
    H = {}
    model = fake_model()

    def first_tree(P, Q, Y, V0sq, Ppcc, Qpcc, st, say=None, *, price):
        calls["first"].append(dict(st=st, price=price))
        return model, dict(load=False, share=0.), list(N0), list(N0), dict(status=2), {}

    def loop_from(m, start, o):
        calls["loop"].append(dict(model=m, start=[tuple(C) for C in start], o=o))
        k = day.tree_key(start)
        out = H[k]
        return dict(tree=[tuple(C) for C in start], H=out["H"], priced=out.get("priced"), passes=[], stop="stable",
                    node=dict(proved=0, stopped=0, stopped_gaps=[]), seconds=0., redundant=0, removed=0, moves=[],
                    settings=asdict(options.settings(o)))

    def certificate(m, tree, f):
        calls["cert"].append([tuple(C) for C in tree])
        return dict(tree=[list(C) for C in tree], found=[], certified=[], wrong=0), dict(certified=0, found=0, wrong=0,
                                                                                         false_cabinets=0, full_wrong=0,
                                                                                         full=[])

    monkeypatch.setattr(core, "first_tree", first_tree)
    monkeypatch.setattr(alg1, "loop_from", loop_from)
    monkeypatch.setattr(certify, "certificate", certificate)
    monkeypatch.setattr(core, "score", lambda m, X: float(len(X)))
    monkeypatch.setattr(records, "price_record", lambda m: dict(kind=m.penalty, eta_hours=m.eta_hours))
    return SimpleNamespace(calls=calls, H=H, model=model)


DATA = {k: np.zeros((3, 4)) for k in ("P", "Q", "Y", "V0sq")} | {k: np.zeros(3) for k in ("Ppcc", "Qpcc")}
F = SimpleNamespace(n=4)


def set_H(stubs, hn, hl, priced_n=None, priced_l=None):
    stubs.H[day.tree_key(N0)] = dict(H=hn, priced=priced_n)
    stubs.H[day.tree_key(L0)] = dict(H=hl, priced=priced_l)


def test_l_wins_by_more_than_the_tie(end_stubs):
    set_H(end_stubs, 10., 10.-1e-6)
    end = day.end_dual(F, DATA, L0, OPT, ("p2", 48), dual=True)
    assert end.record["path"] == "L" and end.record["kept"] is True and end.tree == L0
    assert end_stubs.calls["cert"] == [L0]                  # the kept tree is certified, once


def test_tie_keeps_n(end_stubs):
    set_H(end_stubs, 10., 10.-1e-10)
    end = day.end_dual(F, DATA, L0, OPT, ("p2", 48), dual=True)
    assert end.record["path"] == "N" and end.record["kept"] is False and end.tree == N0
    assert end_stubs.calls["cert"] == [N0]


def test_higher_l_keeps_n(end_stubs):
    set_H(end_stubs, 10., 11.)
    assert day.end_dual(F, DATA, L0, OPT, ("p2", 48), dual=True).record["path"] == "N"


def test_choose_reads_raw_h_not_the_priced_value(end_stubs):
    """H_L < H_N on raw H while H_L + w(c) > H_N: path L (choose never reads a priced value)."""
    rn, rl = dict(H=10., priced=10.), dict(H=9.5, priced=12.)
    assert day.choose(rn, rl, True) == "L"
    set_H(end_stubs, 10., 9.5, priced_n=10., priced_l=12.)
    end = day.end_dual(F, DATA, L0, OPT, ("p2", 48), dual=True)
    assert end.record["path"] == "L" and end.record["H"] == 9.5 and end.record["H_N"] == 10.


def test_choose_rule():
    assert day.DUAL_TIE == 1e-9
    assert day.choose(dict(H=1.), dict(H=1.-2e-9), True) == "L"
    assert day.choose(dict(H=1.), dict(H=1.-1e-9), True) == "N"        # exactly the tie: N
    assert day.choose(dict(H=1.), dict(H=0.), False) == "N"            # single: never L
    assert day.choose(dict(H=1.), None, True) == "N"


def test_shared_start_runs_the_loop_once(end_stubs):
    lead = [(2, 3), (1, 0)]                                  # N0 in another order: the same key
    assert day.tree_key(lead) == day.tree_key(N0)
    set_H(end_stubs, 10., 10.)
    end = day.end_dual(F, DATA, lead, OPT, ("p2", 48), dual=True)
    assert len(end_stubs.calls["loop"]) == 1 and end.record["shared"] is True and end.record["path"] == "N"
    assert end.record["start"]["identical"] is True and end.record["identical"] is True


def test_tree_key_is_day_s_own():
    assert day.tree_key([(3, 2), (1, 0)]) == ((0, 1), (2, 3))
    assert day.tree_key([(np.int64(1), np.int64(0))]) == ((0, 1),)
    assert day.tree_key is not getattr(options, "key")


def test_single_never_runs_l(end_stubs):
    set_H(end_stubs, 10., 1.)                               # L would be far lower
    o = replace(OPT, day_end="single")
    end = day.end_dual(F, DATA, L0, o, ("p2", 48), dual=False)
    assert [c["start"] for c in end_stubs.calls["loop"]] == [N0]
    assert end.record["path"] == "N" and end.record["H_L"] is None and end.record["runs"]["L"] is None
    assert end.record["rule"] == "single"


def test_first_tree_and_loops_get_the_options_settings_and_price(end_stubs):
    set_H(end_stubs, 10., 9.)
    for o in (OPT, PRESETS["D"], replace(OPT, reselect="conditional")):
        end_stubs.calls["first"].clear()
        end_stubs.calls["loop"].clear()
        price = options.price(o, 48)
        day.end_dual(F, DATA, L0, o, price, dual=True)
        (first,) = end_stubs.calls["first"]
        assert asdict(first["st"]) == asdict(options.first_settings(o)) and first["st"].reselect_every is False
        assert first["price"] == price
        assert [c["o"] for c in end_stubs.calls["loop"]] == [o, o]
        assert [c["model"] for c in end_stubs.calls["loop"]] == [end_stubs.model]*2


def test_load_leaf_dropped_from_the_lead_on_a_model_without_the_load(end_stubs):
    """The real kernel on_leaves: a lead tree holding leaf n (the unmetered load) on a model without it gives T_L^0
    without leaf n (leader_fixed.py:686)."""
    end_stubs.H[day.tree_key(N0)] = dict(H=10.)
    end_stubs.H[day.tree_key([(0, 1), (0, 1, 2)])] = dict(H=11.)
    end = day.end_dual(F, DATA, [(0, 1, 4), (0, 1, 2, 4)], OPT, ("p2", 48), dual=True)
    assert [tuple(C) for C in end.record["trees"]["L0"]] == [(0, 1), (0, 1, 2)]
    assert list(core.on_leaves([(0, 1, 4)], fake_model(load=True))) == [(0, 1, 4)]


# ------------------------------------------------------------------ run_day with probe_day and day_end stubbed
def hour(h, order=None, cost=0.):
    return dict(hour=h, lead="T", open={}, need={}, kappa={}, asked=False, fit=None, order=order, cost=cost)


@pytest.fixture
def day_stubs(monkeypatch, end_stubs):
    calls = dict(probe=[], day_end=[], penalty=[])
    model = fake_model()

    def probe_day(f, sim, data, tree, first_hour, seconds, attached, world, *, price, start_climb, switch_climb):
        calls["probe"].append(dict(tree=[tuple(C) for C in tree], first_hour=first_hour, seconds=seconds,
                                   attached=attached, world=world, price=price, start_climb=start_climb,
                                   switch_climb=switch_climb))
        core.CLIMBS.extend([(1, False), (10, True)])
        core.DAY_MODEL[:] = [model]
        lead = [tuple(C) for C in L0] if len(calls["probe"]) == 1 else [(1, 2, 3)]
        log = [hour(0, {3: .001234567891, 1: -.002}, 12.345), hour(1)]
        targets = dict(questions=2, lines=1, devices=[], attached=[], attached_status=[], estimate={}, asks=0, led=0,
                       lead="T", lead_tree=[list(C) for C in lead], end={})
        out = {k: np.concatenate([v, v[:1]]) for k, v in data.items()}
        return out, log, targets, lead

    def day_end(f, data, lead, seconds, undecided, *, st, price):
        calls["day_end"].append(dict(lead=[tuple(C) for C in lead], seconds=seconds, undecided=undecided, st=st,
                                     price=price))
        core.CLIMBS.append((3, True))
        core.LAST_SEARCH[:] = [dict(gate=dict(load=False), rounds=[], stop="stable"), 1., []]
        return [(0, 1)], model, [], True, [[0, 1]]

    real_penalty = records.penalty_of

    def penalty_of(passive, price):
        calls["penalty"].append(dict(hours=len(passive["P"]), price=price))
        return real_penalty(passive, price)

    monkeypatch.setattr(core, "probe_day", probe_day)
    monkeypatch.setattr(core, "day_end", day_end)
    monkeypatch.setattr(core, "information_ratio", lambda P, Q: .25)
    monkeypatch.setattr(records, "penalty_of", penalty_of)
    set_H(end_stubs, 10., 9.)
    return SimpleNamespace(calls=calls, end=end_stubs)


def passive(hours=48):
    return {k: np.arange(hours*4, dtype=float).reshape(hours, 4) for k in ("P", "Q", "Y", "V0sq")} | \
        {k: np.arange(hours, dtype=float) for k in ("Ppcc", "Qpcc")}


RUN_FORMS = dict(PRESETS, **{"OPT D1": replace(OPT, climb="D1"), "VAL0 D1": replace(PRESETS["VAL0"], climb="D1")})


@pytest.mark.parametrize("name", ["OPT", "D", "P2", "VAL0", "OPT-W0", "D3", "OPT D1", "VAL0 D1"])
@pytest.mark.parametrize("day_end", ["dual", "single", "val0"])
@pytest.mark.parametrize("eta_hours", [48, None])
def test_run_day_hands_every_model_the_price_and_probe_day_the_climbs(day_stubs, name, day_end, eta_hours):
    """Every climb form (D3: no climb; D1: start Climb only, start_climb != switch_climb, so a swap of the two shows;
    D0: both) reaches probe_day as its keyword arguments and the row's switches."""
    o = replace(RUN_FORMS[name], day_end=day_end)
    core.reset()
    price = options.price(o, eta_hours)
    data, tree, row = day.run_day(F, "sim", passive(), N0, 48, 1, o, eta_hours=eta_hours)
    (probe,) = day_stubs.calls["probe"]
    assert probe["price"] == price and (probe["start_climb"], probe["switch_climb"]) == options.climbs(o)
    assert probe["first_hour"] == 48 and probe["seconds"] == core.SECONDS and probe["attached"] == ()
    assert probe["world"] is None and probe["tree"] == N0
    if day_end == "val0":
        (call,) = day_stubs.calls["day_end"]
        assert call["price"] == price and call["undecided"] == [] and call["seconds"] == core.SECONDS
        assert day_stubs.end.calls["first"] == []
    else:
        (first,) = day_stubs.end.calls["first"]
        assert first["price"] == price and day_stubs.calls["day_end"] == []
    (pen,) = day_stubs.calls["penalty"]
    assert pen["price"] == price and pen["hours"] == 48                  # the rung's passive history
    assert row["switches"] == dict(start_climb=options.climbs(o)[0], switch_climb=options.climbs(o)[1],
                                   penalty=dict(kind=o.penalty, eta_hours=price[1], eta=.25))
    assert row["price"] == dict(kind="p2", eta_hours=48)                # the hour-24 Model's record (DAY_MODEL)
    assert len(data["P"]) == 49


def test_run_forms_cover_every_climb():
    assert {options.climbs(RUN_FORMS[n]) for n in ("OPT", "D", "OPT D1", "VAL0 D1")} == \
        {(False, False), (True, True), (True, False)}


@pytest.mark.parametrize("o", [replace(OPT, day_end="val0"), replace(PRESETS["D"], day_end="val0"), PRESETS["VAL0"],
                               replace(OPT, day_end="val0", settings=(("rounds", 4),)),
                               replace(OPT, day_end="val0", node_price="none", reselect="conditional", polish="after",
                                       penalty="bic")])
def test_end_val0_runs_val0_s_settings_whatever_the_options(day_stubs, o):
    core.reset()
    _, tree, row = day.run_day(F, "sim", passive(), N0, 48, 1, o, eta_hours=48)
    (call,) = day_stubs.calls["day_end"]
    assert asdict(call["st"]) == asdict(options.settings(PRESETS["VAL0"]))
    assert call["lead"] == L0                               # probe_day's leader tree
    assert row["end"]["settings"] == "VAL0" and row["end"]["rule"] == "val0"
    assert row["kept"] is True and tree == [(0, 1)] and row["undecided"] == []


def test_climbs_of_the_hours_apart_from_the_end_s(day_stubs):
    core.reset()
    _, _, row = day.run_day(F, "sim", passive(), N0, 48, 1, replace(OPT, day_end="val0"), eta_hours=48)
    assert row["targets"]["climbs"] == dict(n=2, max_passes=10, limit_hit=1, passes=[1, 10])
    assert row["end"]["climb"] == dict(n=1, max_passes=3, limit_hit=0, passes=[3])
    assert "climbed" not in row["targets"] and row["end"]["climbed"] == [[0, 1]]


def test_climbs_of_formula():
    assert day.climbs_of([]) == dict(n=0, max_passes=0, limit_hit=0, passes=[])
    assert day.climbs_of([(10, False), (10, True), (9, True)]) == dict(n=3, max_passes=10, limit_hit=1,
                                                                        passes=[10, 10, 9])


def test_dual_row_fields(day_stubs):
    core.reset()
    _, tree, row = day.run_day(F, "sim", passive(), N0, 48, 1, OPT, eta_hours=48)
    assert row["end"]["path"] == "L" and row["kept"] is True and row["moves"] == [] and row["undecided"] == []
    assert tree == L0 and row["tree"] == [list(C) for C in L0]          # the outcome of the kept tree
    assert row["end"]["trees"]["L0"] == [list(C) for C in L0] and row["end"]["trees"]["N0"] == [list(C) for C in N0]
    assert set(row["solver"]) == {"hours", "end"}
    assert row["solver"]["hours"]["name"] == "day1.hours" and row["solver"]["end"]["name"] == "day1.end"


def test_hourly_rounding(day_stubs):
    core.reset()
    _, _, row = day.run_day(F, "sim", passive(), N0, 48, 1, OPT, eta_hours=48)
    h0, h1 = row["hourly"]
    assert h0["cost"] == 12.3 and h1["cost"] == 0. and h1["order"] == {}
    assert h0["order"] == {"3": round(.001234567891*core.BASE_KW, 6), "1": round(-.002*core.BASE_KW, 6)}
    assert row["hours"] == 1 and row["homes"] == 2 and row["cost"] == 12.345
    assert row["kwh"] == pytest.approx((.001234567891+.002)*core.BASE_KW)


def test_two_days_chain(day_stubs):
    """Day 2 starts from day 1's kept tree; its T_L^0 is day 2's own lead_tree; eta stays the first 24 x hours'."""
    core.reset()
    data, tree, row1 = day.run_day(F, "sim", passive(), N0, 48, 1, OPT, eta_hours=48)
    day_stubs.end.H[day.tree_key([(1, 2, 3)])] = dict(H=20.)
    data, tree2, row2 = day.run_day(F, "sim", data, tree, 72, 2, OPT, eta_hours=48)
    assert day_stubs.calls["probe"][1]["tree"] == L0 == tree and day_stubs.calls["probe"][1]["first_hour"] == 72
    assert row2["end"]["trees"]["L0"] == [[1, 2, 3]] and row2["end"]["path"] == "N"
    assert [p["hours"] for p in day_stubs.calls["penalty"]] == [48, 48]
    assert [p["price"] for p in day_stubs.calls["penalty"]] == [("p2", 48)]*2
