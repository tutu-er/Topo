"""Algorithm 1's plumbing (DEVIATIONS.md 34): the Settings and the price that alg1.algorithm1 and alg1.loop_from hand
to the kernel are the options' own, for every preset and every single flip, and the Fit records the Settings object
refit received (check 5 compares that record with the study's ST). H is the raw score of the returned tree and nothing
else (no node price w(c), whatever node_gamma; DESIGN.md 5.2, 6.2): core.score is stubbed with a value that depends on
the tree only, and the loop returns another tree than its start. core.refit, core.passes, core.finish and core.score
are stubbed: no solver, no data."""
from __future__ import annotations

from dataclasses import asdict, replace

import pytest

from opt import alg1, core, options
from opt.options import ENUMS, PRESETS

TREE = [(2, 0), (0, 1, 2)]
EXPECT = [(0, 2), (0, 1, 2)]                 # TREE canonical
OUT = [(3, 1), (3, 2, 1, 0)]                 # the loop's output (passes), not its start
OUT_EXPECT = [(1, 3), (0, 1, 2, 3)]          # OUT canonical


def fake_score(model, tree) -> float:
    """A raw score that depends on the tree's lines only (not on the Settings or any node price)."""
    lines = sorted(tuple(int(i) for i in C) for C in tree)
    return float(sum((k+1)*(10*len(C)+sum(C)) for k, C in enumerate(lines)))


def forms() -> dict:
    """Every preset; every single flip of OPT and of D over the options that set the Settings or the price; a
    development setting."""
    out = dict(PRESETS)
    for base in ("OPT", "D"):
        for name in ("node_price", "reselect", "polish", "penalty"):
            for v in ENUMS[name]:
                out[f"{base} {name}={v}"] = replace(PRESETS[base], **{name: v})
    out["OPT rounds=4"] = replace(PRESETS["OPT"], settings=(("rounds", 4),))
    return out


FORMS = forms()


@pytest.fixture
def stubs(monkeypatch):
    """Stubs for the kernel calls of alg1; `calls` collects their arguments."""
    calls = dict(refit=[], passes=[], finish=[])
    last = [None, 0., []]

    def refit(data, seconds=None, prev=None, undecided=None, search=None, *, st, price):
        calls["refit"].append(dict(data=data, seconds=seconds, prev=prev, undecided=undecided, search=search, st=st,
                                   price=price))
        last[:] = [dict(gate=dict(load=False), rounds=[], stop="stable"), 1.5, []]
        return list(TREE), "model", [dict(meter=1, dest=None, gain=.1)], False

    def passes(model, tree, pool, st, say=None):
        calls["passes"].append(dict(model=model, tree=tree, pool=pool, st=st))
        return list(OUT), None, [], "stable"

    def finish(model, tree, seconds=None, margin=None, gamma=None, root_swap=True):
        calls["finish"].append(dict(model=model, tree=tree, margin=margin, gamma=gamma, root_swap=root_swap))
        return list(tree), [dict(meter=0, dest=None, gain=.2)]

    monkeypatch.setattr(core, "refit", refit)
    monkeypatch.setattr(core, "passes", passes)
    monkeypatch.setattr(core, "finish", finish)
    monkeypatch.setattr(core, "score", fake_score)
    monkeypatch.setattr(core, "LAST_SEARCH", last)
    return calls


@pytest.mark.parametrize("name", sorted(FORMS))
@pytest.mark.parametrize("eta_hours", [None, 120])
def test_algorithm1_hands_refit_the_options_settings_and_price(stubs, name, eta_hours):
    o = FORMS[name]
    price = options.price(o, eta_hours)
    fit = alg1.algorithm1({"P": "data"}, o, price=price)
    (call,) = stubs["refit"]
    assert isinstance(call["st"], core.Settings) and asdict(call["st"]) == asdict(options.settings(o))
    assert call["price"] == price == (o.penalty, eta_hours if o.penalty == "p2" else None)
    assert call["seconds"] == core.SECONDS and call["prev"] is None and call["data"] == {"P": "data"}
    assert fit.settings == asdict(call["st"])           # the record is the object refit received, not a recomputation
    assert fit.tree == EXPECT and fit.moves == [dict(meter=1, dest=None, gain=.1)] and fit.stop == "stable"


def test_fit_settings_catch_a_plumbing_change(stubs, monkeypatch):
    """A refit that received another option's Settings shows in fit.settings, so check 5 compares the right thing."""
    o = replace(PRESETS["OPT"], node_price="wide")
    real = options.settings
    monkeypatch.setattr(options, "settings", lambda x: real(replace(x, node_price="general")))
    fit = alg1.algorithm1({}, o, price=options.price(o, None))
    assert fit.settings == asdict(stubs["refit"][0]["st"]) != asdict(real(o))


@pytest.mark.parametrize("name", sorted(FORMS))
def test_loop_from_hands_passes_the_options_settings(stubs, name):
    o = FORMS[name]
    out = alg1.loop_from("model", TREE, o)
    (call,) = stubs["passes"]
    assert isinstance(call["st"], core.Settings) and asdict(call["st"]) == asdict(options.settings(o))
    assert call["tree"] == TREE and call["pool"] == [] and out["settings"] == asdict(call["st"])
    if o.polish == "after":
        (f,) = stubs["finish"]
        assert f["margin"] == 1e-3 and f["root_swap"] is False and out["moves"] == [dict(meter=0, dest=None, gain=.2)]
    else:
        assert stubs["finish"] == [] and out["moves"] == []
    assert out["tree"] == OUT_EXPECT


@pytest.mark.parametrize("name", sorted(FORMS))
def test_h_is_the_raw_score_of_the_returned_tree(stubs, name):
    """Fit.H and loop_from's H (the H end_dual's choice reads) are core.score of the returned tree, unchanged: a node
    price term (node_gamma > 0 under general and wide) or the start tree's score would differ."""
    o = FORMS[name]
    fit = alg1.algorithm1({}, o, price=options.price(o, None))
    assert fit.H == fake_score("model", fit.tree) == fake_score(None, EXPECT)
    out = alg1.loop_from("model", TREE, o)
    assert out["tree"] == OUT_EXPECT and out["H"] == fake_score("model", out["tree"]) == fake_score(None, OUT_EXPECT)
    assert out["H"] != fake_score(None, TREE)
    assert any(len(C) >= 3 for C in OUT_EXPECT)          # a line where a node price term would show


def test_forms_include_node_price_forms():
    gammas = {options.settings(o).node_gamma for o in FORMS.values()}
    assert 0. in gammas and any(g > 0 for g in gammas)
