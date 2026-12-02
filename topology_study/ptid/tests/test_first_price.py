"""The first solve's vote price (identify.first_price, Settings.first_extra and vote_credit; 2026-12-02): the tree
MIQP with a per-line extra price returns the best tree by enumeration, the price follows the votes, and Algorithm 1
with it runs and scores within m of the method on a small feeder. Run from topology_study:
    python -m pytest -q ptid/tests/test_first_price.py"""
from dataclasses import replace
from itertools import combinations

from ptid.method.anchored import first_price
from ptid.method.identify import Settings, identify
from ptid.method.miqp import tree_miqp
from ptid.method.model import Fitter
from ptid.method.sets import canonical, compatible, lines_of
from ptid.runs.node_study import score
from ptid.tests.test_method import EXTRA, SYNTHETIC_LINES, synthetic_model
from ptid.tests.test_node_study import small


def test_tree_miqp_with_extra_prices_matches_enumeration():
    _, model = synthetic_model()
    pool = canonical([*SYNTHETIC_LINES, *EXTRA])
    trees = [S for k in range(len(pool)+1) for S in combinations(pool, k)
             if all(compatible(a, b) for a, b in combinations(S, 2))]
    plain = min(trees, key=Fitter(model, pool).crit)
    for k, C in enumerate(plain):                       # make the best plain tree's lines dearer, one at a time
        extra = {C: 5.*model.alpha}
        fit = Fitter(model, pool, extra)
        best = min(trees, key=fit.crit)
        r = tree_miqp(model, pool, 60., gap=1e-8, extra=extra)
        assert set(lines_of(r["family"], model.leaves)) == set(best), (C, r["family"], best)
        assert abs(r["crit"]-fit.crit(best)) < 1e-6*(1+abs(r["crit"]))


def test_price_follows_the_votes():
    _, model = synthetic_model()
    a, b = SYNTHETIC_LINES[0], SYNTHETIC_LINES[1]
    trees = [canonical([a, b])]*1+[canonical([a])]*8                   # a: 9 votes, b: 1 vote
    st = Settings(first_extra=9.2, vote_credit=9.2/9)
    x = first_price(model, trees, canonical([a, b]), st)
    assert x[a] == 0. and abs(x[b]-(9.2-9.2/9)*2/model.N) < 1e-12


def test_algorithm_1_with_the_price_runs():
    f, data, model = small()
    fast = Settings(short_seconds=20., long_seconds=20., flip_seconds=10., node_seconds=20., start_seconds=2.,
                    node_gamma=.5, node_swap=True, node_warm=True)
    out = identify(data["P"], data["Q"], data["Y"], data["V0sq"], st=replace(fast, first_extra=9.2, vote_credit=9.2/9))
    ref = identify(data["P"], data["Q"], data["Y"], data["V0sq"], st=fast)
    T = canonical(map(tuple, out["tree"]))
    assert all(compatible(C, D) for C in T for D in T)
    assert score(model, T) <= score(model, canonical(map(tuple, ref["tree"])))+4.6
