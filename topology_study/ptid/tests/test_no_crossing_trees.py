"""A crossing tree (two lines that share meters without one holding the other) is no network, so it is never a start, a
question, a leader or a kept tree, even where it scores better than every tree (the user, 2026-12-04: abandon a
crossing tree with its questions and any proposal for it; seed 81, M2p_0: a crossing start tree from before 79ba0b8
scored 1.9-2.6 below the truth and the probing day kept it). Run from topology_study:
    python -m pytest -q ptid/tests/test_no_crossing_trees.py"""
import numpy as np
import pytest

from ptid.method.sets import canonical, laminar
from ptid.runs import node_probe2

CROSS = [(0, 1, 2, 3), (2, 3, 4, 5)]          # share 2 and 3, neither holds the other


def test_laminar():
    assert laminar([(0, 1, 2, 3), (0, 1), (4, 5)])
    assert laminar([])
    assert not laminar(CROSS)
    assert not laminar([(0, 1, 2, 3, 4, 5, 6), (0, 1, 2, 3, 4), (3, 4, 5)])     # M2p_0's shape: a cabinet line
                                                                               # without 5, a lateral with it


def toy(monkeypatch, gain):
    """probe_cert with a toy score (H = 100 - each line's gain, crossing lines too) and no solver."""
    from types import SimpleNamespace
    from ptid.runs import probe_cert as P
    monkeypatch.setattr(P, "score", lambda model, tree: 100.-sum(gain.get(tuple(C), 0.) for C in tree))
    monkeypatch.setattr(P, "meter_moves", lambda model, tree, n, cross=None: {})
    monkeypatch.setattr(P, "node_label", lambda model, tree, L, seconds: {"other": None})
    monkeypatch.setattr(P, "polish", lambda model, tree, n, margin=1e-3: (tree, []))
    monkeypatch.setattr(P, "passive_rate", lambda model, trees, lead, keys, data, first: dict.fromkeys(keys, 0.))
    monkeypatch.setattr(P, "union_search", lambda model, tree, kids: None)
    monkeypatch.setattr(P, "node_miqp", lambda model, tree, kids, seconds, start=None: (None, None, 0))
    return P, SimpleNamespace(leaves=8, n=8)


def test_no_questions_on_a_crossing_tree(monkeypatch):
    P, model = toy(monkeypatch, {})
    with pytest.raises(ValueError):
        P.questions(model, CROSS)


def test_a_crossing_rival_is_dropped_however_well_it_scores(monkeypatch):
    """The node MIQP's new line (2, 3, 4, 5) at the root would cross the tree's (0, 1, 2, 3); with a toy score it is the
    best tree by far. It is not a question (new lines are unions of a node's children, so this is a guard)."""
    P, model = toy(monkeypatch, {(0, 1, 2, 3): 1., (2, 3, 4, 5): 50.})
    monkeypatch.setattr(P, "NEW_LINES", True)
    monkeypatch.setattr(P, "node_miqp", lambda model, tree, kids, seconds, start=None: ((2, 3, 4, 5), 0., 2))
    trees, _ = P.questions(model, [(0, 1, 2, 3)], within=100.)
    assert all(laminar(T) for T in trees.values())
    assert canonical(CROSS) not in trees.values()
    trees, _, _ = P.ask(model, [(0, 1, 2, 3)], None, 0, 24, led=[CROSS])     # a crossing earlier leader: not a rival
    assert canonical(CROSS) not in trees.values()


def test_a_crossing_start_tree_is_refused(monkeypatch):
    from ptid.runs import probe_cert as P
    with pytest.raises(ValueError, match="crossing start tree"):
        P.probe_day(None, None, None, CROSS, 0)


def test_meter_options_never_offer_a_crossing_tree():
    tree = canonical([(0, 1, 2, 3, 4), (0, 1)])
    for i in range(6):
        assert all(laminar(T) for _, T in node_probe2.meter_options(tree, i, 6))


def test_finish_refuses_a_crossing_tree():
    with pytest.raises(ValueError, match="crossing"):
        node_probe2.finish(None, CROSS)


def test_the_day_end_never_keeps_a_crossing_start(monkeypatch):
    """refit's keep of the day's starting tree (KEEP_BETTER): a crossing start that scores better than Algorithm 1's
    tree is not kept."""
    from types import SimpleNamespace
    monkeypatch.setattr(node_probe2, "identify", lambda *a: {"gate": {"load": False}, "tree": [(0, 1)], "lines": []})
    monkeypatch.setattr(node_probe2, "model_of", lambda data, load=False: (SimpleNamespace(n=8, leaves=8), None))
    monkeypatch.setattr(node_probe2, "finish", lambda model, tree, seconds=0, margin=0, gamma=None: (canonical(tree), []))
    monkeypatch.setattr(node_probe2, "score", lambda model, tree: -100. if not laminar(tree) else 0.)
    monkeypatch.setattr(node_probe2, "KEEP_BETTER", True)
    monkeypatch.setattr(node_probe2, "PRUNE_DAYS", False)
    monkeypatch.setattr(node_probe2, "DECIDED", False)
    data = dict.fromkeys(("P", "Q", "Y", "V0sq", "Ppcc", "Qpcc"), np.zeros(1))
    tree, _, _, kept = node_probe2.refit(data, 1., prev=CROSS)
    assert not kept and tree == canonical([(0, 1)])
    tree, _, _, kept = node_probe2.refit(data, 1., prev=[(0, 1), (2, 3)])       # a laminar start still can be kept
    assert kept
