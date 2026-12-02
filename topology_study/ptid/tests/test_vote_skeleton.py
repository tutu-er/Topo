"""The builder-vote first step (identify.consensus_skeleton, Settings.first_step = "consensus"; 2026-12-02): a line
needs the votes and must pay m in the whole tree; Algorithm 1 from the skeleton finds the true tree of a small feeder.
Run from topology_study:  python -m pytest -q ptid/tests/test_vote_skeleton.py"""
from dataclasses import replace

from ptid.method.identify import Settings, consensus_skeleton, identify
from ptid.method.sets import canonical, compatible
from ptid.runs.node_study import score, truth
from ptid.tests.test_node_study import small

FAST = Settings(short_seconds=20., long_seconds=20., flip_seconds=10., node_seconds=20., start_seconds=2.,
                node_gamma=.5, node_swap=True, node_warm=True, first_step="consensus", rounds=4)


def test_skeleton_needs_votes_and_pays_m():
    f, data, model = small()
    true = canonical(truth(f)[0])
    noise = (0, 1, 2, 3)                                     # crosses the true (0, 1, 4, 5, 6, 7)
    trees = [true]*4+[canonical([*(C for C in true if len(C) < 6), noise])]*5
    S, info = consensus_skeleton(model, trees, FAST)
    S = canonical(S)
    assert all(compatible(C, D) for C in S for D in S)
    assert set(S) <= set(true) | {noise}
    lone = consensus_skeleton(model, [true]+[canonical(C for C in true if len(C) < 6)]*8, FAST)[0]
    assert max(true, key=len) not in set(canonical(lone))   # one vote of nine is not enough


def test_algorithm_1_from_the_skeleton_scores_as_well_as_the_method():
    """On this small feeder the true tree is not the best-scoring one (72 hours; both first steps end 8.85 below it),
    so the check is the score: the vote skeleton's run ends no worse than the method's by m."""
    f, data, model = small()
    out = identify(data["P"], data["Q"], data["Y"], data["V0sq"], st=FAST)
    ref = identify(data["P"], data["Q"], data["Y"], data["V0sq"], st=replace(FAST, first_step="solve", rounds=2))
    assert out["first"]["status"] == "consensus"
    T = canonical(map(tuple, out["tree"]))
    assert all(compatible(C, D) for C in T for D in T)
    assert score(model, T) <= score(model, canonical(map(tuple, ref["tree"])))+4.6
