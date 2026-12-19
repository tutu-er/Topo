"""WG and WS (2026-12-18; registered in the notes, c857b2e): OPT's node price moved from line generation to the
Re-selection. The arms are W2 with one field (select_price); line generation follows W0's rule; the Re-selection
charges every newly selected line w_C = 0.5 ln(2^c - c - 2), c at generation (WG) or in the pass-start tree T_k (WS),
with the prices fixed, and keeps T_k unless the penalised value is strictly lower. The registered checks 1-6. The stub
tests need no solver; the passes tests need Gurobi, no case files."""
import math
from dataclasses import fields, replace

import pytest

from ptid.method import identify
from ptid.method.sets import canonical, lines_of
from ptid.runs import main_cases as mc
from ptid.runs.node_study import Feeder, Simulator, model_of, truth

ARMS = mc.arm_settings(mc.limits("mid"))


def w_h(c):
    return .5*math.log(2**c-c-2)


# ------------------------------------------------------------------ the arms
def test_wg_and_ws_are_w2_with_only_select_price():
    w2 = ARMS["W2"]
    assert (ARMS["WG"].select_price, ARMS["WS"].select_price) == ("gen", "start")
    for a in ("WG", "WS"):
        assert replace(ARMS[a], select_price="") == w2
    differ = {f.name for f in fields(identify.Settings) if getattr(ARMS["WG"], f.name) != getattr(ARMS["WS"], f.name)}
    assert differ == {"select_price"}
    assert identify.Settings().select_price == ""                   # the default keeps every other arm as it was
    assert all(st.select_price == "" for name, st in ARMS.items() if name not in ("WG", "WS", "WGB", "WGT", "WGBT"))   # WGB: E2 (P0); WGT: WG with longer limits; WGBT: WGB with them
    assert ARMS["WGB"].select_price == "gen" and replace(ARMS["WGB"], wide_node_miqp=True, end_steps=True) == ARMS["WG"]
    assert "select_price" not in identify.END_ONLY                 # it changes the search: no shared search
    s = ARMS["WG"]
    assert s.reselect_every and s.loop_polish and not s.end_polish  # leader_fixed --loop-arm's assert
    assert (s.node_gamma, s.node_price_from, s.K) == (.5, 3, 9)    # W2's rule, no new value


# ------------------------------------------------------------------ stubs: prices, fallback, strictness, guard
A, B = (0, 1, 2, 3), (0, 1)                                         # A at the root of 6 leaves, B inside A


class Model:
    leaves, n, N = 6, 6, 2.                                         # N / 2 = 1: crit units are H units


def stub(monkeypatch, H, again):
    """Generation adds A (at T_k's root: 6 children), then B (inside A: 4 children at its scan, 6 in T_k); the
    Re-selection returns `again`; H: frozenset of lines -> crit (H) without prices."""
    seq = iter([(A, dict(best_raw_h=5.)), (B, dict(best_raw_h=2.)), (None, dict())])
    calls = {}

    def best_addition(model, T, *a, **kw):
        calls.setdefault("gamma", []).append(kw["node_gamma"])
        return next(seq)

    class Fit:
        def __init__(self, model, universe, extra=None):
            self.extra = extra or {}

        def crit(self, family):
            fam = lines_of(family, Model.leaves)
            return H[frozenset(fam)]+sum(self.extra.get(C, 0.) for C in fam)

    def solve(model, pool, starts, seconds, st, require=(), extra=None):
        calls.update(pool=set(lines_of(pool, Model.leaves)), starts=list(starts), extra=dict(extra or {}))
        return lines_of(again, Model.leaves), dict(status=2, crit=0., bound=0.)

    monkeypatch.setattr(identify, "best_addition", best_addition)
    monkeypatch.setattr(identify, "Fitter", Fit)
    monkeypatch.setattr(identify, "solve", solve)
    return calls


H_PAY = {frozenset(): 10., frozenset([A]): 6., frozenset([A, B]): 3.5, frozenset([B]): 8.}


@pytest.mark.parametrize("arm, c_b", [("WG", 4), ("WS", 6)])
def test_the_selection_charges_each_new_line_at_its_rules_width(monkeypatch, arm, c_b):
    calls = stub(monkeypatch, H_PAY, [A, B])
    tree, info = identify.price(Model(), (), (), [], 1., ARMS[arm])
    assert calls["gamma"] == [0., 0., 0.]                           # generation by W0's rule
    assert calls["pool"] == {A, B}                                  # P_k = T_k + A_k
    assert frozenset() in calls["starts"] and frozenset([A, B]) in calls["starts"]    # T_k and T_k + A_k
    assert calls["extra"] == pytest.approx({A: w_h(6), B: w_h(c_b)})            # fixed prices, new lines only
    assert set(tree) == {A, B}
    rec = info["priced_select"]
    by = {tuple(x["line"]): x for x in rec["lines"]}
    assert (by[A]["c_gen"], by[A]["c_start"], by[B]["c_gen"], by[B]["c_start"]) == (6, 6, 4, 6)
    assert all(x["c_start"] >= x["c_gen"] >= 3 for x in rec["lines"])            # checks 1 and 2
    assert rec["charged_h"] == pytest.approx(w_h(6)+w_h(c_b), abs=1e-3)
    assert rec["pen_selected_h"] < rec["H_start"] and rec["H_selected"] < rec["H_start"]   # check 3
    assert not rec["kept_start"] and rec["selected_new"] == [list(A), list(B)] and rec["rejected_new"] == []


@pytest.mark.parametrize("arm", ["WG", "WS"])
def test_the_pass_keeps_t_k_when_the_penalised_selection_is_not_lower(monkeypatch, arm):
    H = {frozenset(): 10., frozenset([A]): 9.5, frozenset([A, B]): 9., frozenset([B]): 9.8}   # nothing pays its price
    stub(monkeypatch, H, [A])
    tree, info = identify.price(Model(), (), (), [], 1., ARMS[arm])
    assert tree == ()                                               # T_k, not the generated tree
    rec = info["priced_select"]
    assert rec["kept_start"] and rec["rejected_new"] == [list(A), list(B)] and rec["selected_new"] == []
    assert sorted(info["reselect_removed"]) == sorted([list(A), list(B)])   # the generated tree's lines not kept
    assert info["certified"] is False and info["still_paying"] is None


def test_a_tie_with_t_k_keeps_t_k(monkeypatch):
    H = {frozenset(): 10., frozenset([A]): 10.-w_h(6), frozenset([A, B]): 9.9, frozenset([B]): 9.9}
    stub(monkeypatch, H, [A])                                       # pen({A}) = H(T_k) exactly: not strictly lower
    tree, info = identify.price(Model(), (), (), [], 1., ARMS["WG"])
    assert tree == () and info["priced_select"]["kept_start"]


O = (4, 5)                                                          # an old line of a non-empty T_k


def stub_tk(monkeypatch, H, again, seq):
    """As stub, from T_k = {O}: the scans return `seq`; the selection returns `again`."""
    seq = iter(seq)
    calls = {}

    def best_addition(model, T, *a, **kw):
        return next(seq)

    class Fit:
        def __init__(self, model, universe, extra=None):
            self.extra = extra or {}

        def crit(self, family):
            fam = lines_of(family, Model.leaves)
            return H[frozenset(fam)]+sum(self.extra.get(C, 0.) for C in fam)

    def solve(model, pool, starts, seconds, st, require=(), extra=None):
        calls.update(pool=set(lines_of(pool, Model.leaves)), starts=list(starts), extra=dict(extra or {}))
        return lines_of(again, Model.leaves), dict(status=2, crit=0., bound=0.)

    monkeypatch.setattr(identify, "best_addition", best_addition)
    monkeypatch.setattr(identify, "Fitter", Fit)
    monkeypatch.setattr(identify, "solve", solve)
    return calls


@pytest.mark.parametrize("arm, c_b", [("WG", 4), ("WS", 5)])
def test_a_non_empty_t_k_old_lines_are_free_and_may_be_dropped(monkeypatch, arm, c_b):
    # T_k = {O}: the root has 5 children (0, 1, 2, 3, O); A at the root (c 5), then B inside A (c 4 at its scan, 5 in T_k)
    H = {frozenset([O]): 10., frozenset([O, A]): 6., frozenset([O, A, B]): 4., frozenset([A, B]): 3.9}
    calls = stub_tk(monkeypatch, H, [A, B], [(A, dict(best_raw_h=4.)), (B, dict(best_raw_h=2.)), (None, dict())])
    tree, info = identify.price(Model(), (O,), (O,), [], 1., ARMS[arm])
    assert calls["pool"] == {O, A, B} and set(calls["extra"]) == {A, B}          # O is never charged
    assert calls["extra"] == pytest.approx({A: w_h(5), B: w_h(c_b)})
    assert set(tree) == {A, B}                                                  # O dropped on H
    rec = info["priced_select"]
    assert rec["dropped_old"] == [list(O)] and rec["selection_dropped"] == [list(O)]
    by = {tuple(x["line"]): x for x in rec["lines"]}
    assert (by[B]["c_gen"], by[B]["c_start"]) == (4, 5) and rec["widths_differ"]
    other = w_h(5)+w_h(5 if arm == "WG" else 4)                                 # the other rule's prices
    assert rec["other_pen_selected_h"] == pytest.approx(3.9+other, abs=1e-3)
    assert rec["other_accepts_selected"] is (3.9+other < 10.)
    assert rec["penalised"] and not rec["cap_reached"]


def test_a_pass_with_no_addition_is_w2s_unpriced_selection(monkeypatch):
    H = {frozenset([O]): 10.}
    calls = stub_tk(monkeypatch, H, [O], [(None, dict())])
    tree, info = identify.price(Model(), (O,), (O,), [], 1., ARMS["WS"])
    assert calls["extra"] == {} and calls["starts"] == [frozenset([O])]         # one start, no price
    rec = info["priced_select"]
    assert tree == (O,) and not rec["kept_start"] and not rec["penalised"] and rec["lines"] == []


def test_the_cap_is_flagged(monkeypatch):
    lines = [(0, 1), (2, 3), (4, 5), (0, 1, 2), (0, 1, 2, 3), (0, 1, 2, 3, 4)]  # nested, one per scan; the cap is 2
    seq = [(C, dict(best_raw_h=1.)) for C in lines[:3]]
    H = {frozenset(): 10., frozenset(lines[:1]): 9., frozenset(lines[:2]): 8.}
    calls = stub_tk(monkeypatch, H, [], seq)
    tree, info = identify.price(Model(), (), (), [], 1., replace(ARMS["WG"], repairs=2))
    rec = info["priced_select"]
    assert len(info["added"]) == 2 and rec["cap_reached"] and rec["kept_start"] and tree == ()


@pytest.mark.parametrize("bad", [dict(select=False), dict(select_loop=False), dict(node_refinement=False),
                                 dict(select_price="x")])
def test_the_guard_refuses_a_setting_that_would_charge_no_price(monkeypatch, bad):
    stub(monkeypatch, H_PAY, [A, B])
    with pytest.raises(ValueError):
        identify.price(Model(), (), (), [], 1., replace(ARMS["WG"], **bad))


def test_the_guard_refuses_a_pool_other_than_t_k(monkeypatch):
    stub(monkeypatch, H_PAY, [A, B])
    with pytest.raises(ValueError):
        identify.price(Model(), (), [B], [], 1., ARMS["WS"])        # universe != T_k (the anchored path's pool)


def test_the_default_path_never_reaches_price_select(monkeypatch):
    def refuse(*a, **kw):
        raise AssertionError("price_select on a default arm")
    monkeypatch.setattr(identify, "price_select", refuse)
    stub(monkeypatch, H_PAY, [A, B])
    for a in ("W0", "W1", "W2"):
        st = replace(ARMS[a], select=False)                         # no Re-selection: the stub generation alone
        identify.price(Model(), (), (), [], 1., st)
        stub(monkeypatch, H_PAY, [A, B])


# ------------------------------------------------------------------ Gurobi: passes on a synthetic junction
def narrow(seed=3, r=.012):
    """A junction of 5 blocks (narrower than K = 9) with a hidden segment feeding 3 of them (test_w_node_price)."""
    f = Feeder(blocks=5, per=2, shared=(0, 2, 3), r_shared=r, excitation=.32, hours=96, seed=seed)
    model, _ = model_of(Simulator(f).history())
    return f, model


QUICK = dict(rounds=4, node_seconds=10., short_seconds=10, long_seconds=10)


def run(arm, model, start, **kw):
    return identify.passes(model, start, [], replace(ARMS[arm], **QUICK, **kw))


def test_pass_0_generates_w0s_lines_and_every_pass_keeps_the_checks():
    f, model = narrow()
    _, flat, _ = truth(f)
    start = [tuple(C) for C in flat[:1]]
    w0 = run("W0", model, start)
    for arm in ("WG", "WS"):
        tree, _, rounds, stop = run(arm, model, start)
        assert rounds
        assert any(identify.pass_log(x)["priced"]["lines"] for x in rounds), arm          # not vacuous: lines priced
        assert rounds[0]["price"]["added"] == w0[2][0]["price"]["added"], arm      # check 5: W0's generation
        hs = []
        for x in rounds:
            log = identify.pass_log(x)
            rec = log["priced"]
            h = [log["H"][k] for k in ("start", "price", "swap", "polish") if k in log["H"]]
            assert all(b <= a+1e-6 for a, b in zip(h, h[1:])), (arm, h)             # check 3 within the pass
            hs.append(log["H"]["start"])
            for s in log["scans"]:
                assert not s["price_h"]                                              # no price in generation
                if s["best"] is not None and s["raw_best"] and sorted(s["raw_best"]["line"]) == sorted(s["best"]):
                    c = [x["c_gen"] for x in rec["lines"] if sorted(x["line"]) == sorted(s["best"])]
                    assert c == [s["raw_best"]["children"]], arm                     # c at generation, as logged
            for x in rec["lines"]:
                assert x["c_start"] >= x["c_gen"] >= 3                               # checks 1 and 2
                c = x["c_gen"] if arm == "WG" else x["c_start"]
                assert x["charged_h"] == pytest.approx(w_h(c), abs=1e-3)
            if rec["lines"] and not rec["kept_start"]:
                assert rec["pen_selected_h"] < rec["H_start"]+1e-6 and rec["H_selected"] < rec["H_start"]+1e-6
            if rec["kept_start"]:
                assert log["H"]["price"] == pytest.approx(rec["H_start"], abs=1e-4)
        assert all(b <= a+1e-6 for a, b in zip(hs, hs[1:]))                          # check 3 across passes
        assert stop.startswith("stable") or len(rounds) == QUICK["rounds"]


def test_with_zero_prices_the_selection_keeps_what_w0_keeps():
    f, model = narrow()
    _, flat, _ = truth(f)
    start = [tuple(C) for C in flat[:1]]
    w0_tree = canonical(run("W0", model, start)[0])
    for arm in ("WG", "WS"):                                        # check 5: gamma 0 (test only)
        assert canonical(run(arm, model, start, node_gamma=0.)[0]) == w0_tree, arm
