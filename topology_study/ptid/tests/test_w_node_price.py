"""W0-W2 (2026-12-17, the user: node-level complexity regularisation on top of D). The arms differ from D's loop
(main_cases' VLPE) only by the registered node-price rule; the price is charged where the rule says and logged with
the raw gain before it; W1's day-end loop is D's; every pass lowers H stage by stage. Needs Gurobi, no case files."""
import math
import os
import sys
from dataclasses import replace

import pytest

from ptid.method import identify
from ptid.method.search import best_addition
from ptid.method.sets import basis, canonical, children
from ptid.runs import main_cases as mc
from ptid.runs.node_study import Feeder, Simulator, model_of, truth

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "experiments", "node_miqp", "diagnostics"))

ARMS = mc.arm_settings(mc.limits("mid"))


def w_h(c):
    return .5*math.log(2**c-c-2)


def test_the_w_arms_are_d_with_only_the_registered_rule():
    d = ARMS["VLPE"]
    assert ARMS["W1"] == d
    assert ARMS["W0"] != d and replace(ARMS["W0"], node_gamma=.5) == d
    assert ARMS["W2"] != d and replace(ARMS["W2"], node_price_from=0) == d
    for a in ("W0", "W1", "W2"):
        s = ARMS[a]
        assert s.K == 9 and s.reselect_every and s.loop_polish and not s.end_polish
        assert not (s.root_swap or s.prev_root_swap or s.end_prune or s.prev_prune or s.decided_step or s.pair_swap
                    or s.node_pairs or s.loop_prune)
    assert (ARMS["W0"].node_gamma, ARMS["W1"].node_gamma, ARMS["W2"].node_gamma) == (0., .5, .5)
    assert (ARMS["W0"].node_price_from, ARMS["W1"].node_price_from, ARMS["W2"].node_price_from) == (0, 0, 3)
    assert identify.Settings().node_price_from == 0        # the default keeps every other arm as it was


def test_the_day_end_loop_of_w1_is_ds_loop():
    val0 = ARMS["VAL0"]
    d_loop = replace(val0, loop_polish=True, end_polish=False, reselect_every=True)   # leader_fixed.job_dual's D loop
    assert ARMS["W1"] == d_loop
    assert ARMS["W0"] != d_loop and ARMS["W2"] != d_loop


def narrow(seed=3, r=.012):
    """A junction of 5 blocks (narrower than K = 9) with a hidden segment feeding 3 of them."""
    f = Feeder(blocks=5, per=2, shared=(0, 2, 3), r_shared=r, excitation=.32, hours=96, seed=seed)
    model, _ = model_of(Simulator(f).history())
    return f, model


def junction(model, flat):
    fam = canonical([*basis(model.leaves), *flat])
    return max(children(fam, model.leaves).items(), key=lambda kv: len(kv[1]))


def test_the_price_is_charged_where_the_rule_says_and_logged_before_it():
    f, model = narrow()
    _, flat, target = truth(f)
    _, kids = junction(model, flat)
    c = len(kids)
    assert 3 <= c <= 9
    runs = {"W1": dict(node_gamma=.5), "W2": dict(node_gamma=.5, price_from=3), "W0": dict(node_gamma=0.)}
    out = {a: best_addition(model, flat, 9, 10., **kw) for a, kw in runs.items()}
    for a, (best, info) in out.items():
        at = [e for e in info["node_gains"] if e["children"] == c]
        assert at, a                                     # the junction's best union is logged
        e = at[0]
        assert e["w_h"] == pytest.approx(w_h(c), abs=1e-3)
        assert e["price_h"] == pytest.approx(w_h(c) if a == "W2" else 0., abs=1e-3)
        assert not e["wide"]
        if best is not None:                             # the accepted line: its raw gain less its price
            assert info["best_raw_h"]-info["best_price_h"] == pytest.approx(info["gain"]*model.N/2, abs=2e-4)   # logged to 4 decimals
    # W0 and W1 differ only at wide nodes, so on a narrow junction they accept the same line
    assert out["W0"][0] == out["W1"][0]
    # W2 accepts the raw best only when it pays the narrow-node price
    raw = out["W1"][1]["raw_best"]
    if raw["gain_h"] > w_h(c)+1e-6:
        assert out["W2"][0] is not None
    else:
        assert out["W2"][0] != out["W1"][0] and any(e.get("line") == raw["line"] for e in out["W2"][1]["node_gains"])


def test_a_wide_node_pays_in_w1_and_w2_and_not_in_w0():
    f = Feeder(blocks=11, per=2, shared=(0, 2, 3, 5, 7, 9), r_shared=.012, excitation=.32, hours=96, seed=3)
    model, _ = model_of(Simulator(f).history())
    _, flat, _ = truth(f)
    _, kids = junction(model, flat)
    c = len(kids)
    assert c > 9
    for kw, price in ((dict(node_gamma=.5), w_h(c)), (dict(node_gamma=.5, price_from=3), w_h(c)),
                      (dict(node_gamma=0.), 0.)):
        _, info = best_addition(model, flat, 9, 10., node_warm=True, **kw)
        e = [e for e in info["node_gains"] if e["children"] == c]
        assert e and e[0]["wide"] and e[0]["price_h"] == pytest.approx(price, abs=1e-3)


def test_every_pass_lowers_h_stage_by_stage_and_is_logged():
    f, model = narrow()
    _, flat, _ = truth(f)
    st = replace(ARMS["W2"], rounds=4, node_seconds=10., short_seconds=10, long_seconds=10)
    tree, _, rounds, stop = identify.passes(model, [tuple(C) for C in flat[:1]], [], st)
    assert rounds
    for x in rounds:
        log = identify.pass_log(x)
        h = [log["H"][k] for k in ("start", "price", "swap", "polish") if k in log["H"]]
        assert all(b <= a+1e-6 for a, b in zip(h, h[1:])), h      # descent within the pass
        assert set(log["trees"]) >= {"start", "price", "swap", "polish"}
        for s in log["scans"]:
            assert all(e["price_h"] == pytest.approx(w_h(e["children"]), abs=1e-3) for e in s["nodes"])   # W2
    hs = [identify.pass_log(x)["H"]["start"] for x in rounds]
    assert all(b <= a+1e-6 for a, b in zip(hs, hs[1:]))           # and across passes
