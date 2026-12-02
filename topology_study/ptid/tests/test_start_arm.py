"""Arm S's options (2026-12-02): the pool of lines with at least 3 builder votes, a separate limit for line 3's tree
MIQP, and rounds repeated until one leaves the tree unchanged. Run from topology_study:
    python -m pytest -q ptid/tests/test_start_arm.py"""
from collections import Counter
from dataclasses import replace

from ptid.method.builders import builder_trees
from ptid.method.identify import Settings, identify
from ptid.method.sets import canonical, compatible
from ptid.runs.node_study import score
from ptid.tests.test_node_study import small

FAST = Settings(short_seconds=20., long_seconds=20., flip_seconds=10., node_seconds=20., start_seconds=2.,
                node_gamma=.5, node_swap=True, node_warm=True)


def test_vote_pool_limit_and_stable_rounds():
    f, data, model = small()
    st = replace(FAST, labels=False, first_votes=3, first_seconds=30., rounds=8, until_stable=True)
    out = identify(data["P"], data["Q"], data["Y"], data["V0sq"], st=st)
    trees = builder_trees(data["P"], data["Q"], data["Y"], data["V0sq"], None)
    votes = Counter(C for t in trees for C in set(canonical(t)))
    assert all(votes[tuple(C)] >= 3 for C in out["first"]["tree"])          # the first tree uses the vote pool
    assert len(out["rounds"]) <= 8
    assert out["stop"].startswith("stable") or out["stop"] == "round limit"
    T = canonical(map(tuple, out["tree"]))
    assert all(compatible(C, D) for C in T for D in T)
    ref = identify(data["P"], data["Q"], data["Y"], data["V0sq"], st=FAST)
    assert score(model, T) <= score(model, canonical(map(tuple, ref["tree"])))+4.6
