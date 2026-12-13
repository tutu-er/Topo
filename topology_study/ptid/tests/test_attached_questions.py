"""Questions attached to a probing day's tree (probe_cert.ATTACH; 2026-12-06, the user: "when the probing day receiving
a topo, we can attach questions; and when use ALG1 to generate topo, we can pass the questions"): Algorithm 1's decided
step returns the lines it dropped (node_probe2.refit's `undecided`), and the day asks T + L for each of them unless T
holds L or T + L would cross. Run from topology_study:
    python -m pytest -q ptid/tests/test_attached_questions.py"""
from types import SimpleNamespace

import numpy as np

from ptid.method.sets import canonical
from ptid.runs import node_probe2


def toy(monkeypatch, gain):
    """probe_cert with a toy score (H = 100 - each line's gain) and no solver (as test_no_crossing_trees)."""
    from ptid.runs import probe_cert as P
    monkeypatch.setattr(P, "score", lambda model, tree: 100.-sum(gain.get(tuple(C), 0.) for C in tree))
    monkeypatch.setattr(P, "meter_moves", lambda model, tree, n, cross=None: {})
    monkeypatch.setattr(P, "node_label", lambda model, tree, L, seconds: {"other": None})
    monkeypatch.setattr(P, "polish", lambda model, tree, n, margin=1e-3: (tree, []))
    monkeypatch.setattr(P, "passive_rate", lambda model, trees, lead, keys, data, first: dict.fromkeys(keys, 0.))
    monkeypatch.setattr(P, "union_search", lambda model, tree, kids: None)
    monkeypatch.setattr(P, "node_miqp", lambda model, tree, kids, seconds, start=None: (None, None, 0))
    return P, SimpleNamespace(leaves=8, n=8)


def test_refit_passes_the_lines_its_decided_step_dropped(monkeypatch):
    """(2, 3) costs 1 < m to remove, so the decided tree drops it and refit hands it on with its rise; (0, 1) costs 10
    and stays. Without a list the call is as before."""
    gain = {(0, 1): 10., (2, 3): 1.}
    monkeypatch.setattr(node_probe2, "identify", lambda *a: {"gate": {"load": False}, "tree": [(0, 1), (2, 3)],
                                                             "lines": []})
    monkeypatch.setattr(node_probe2, "model_of", lambda data, load=False: (SimpleNamespace(n=8, leaves=8), None))
    monkeypatch.setattr(node_probe2, "finish", lambda model, tree, seconds=0, margin=0, gamma=None: (canonical(tree), []))
    monkeypatch.setattr(node_probe2, "score", lambda model, tree: 100.-sum(gain.get(tuple(C), 0.) for C in tree))
    monkeypatch.setattr(node_probe2, "KEEP_BETTER", False)
    monkeypatch.setattr(node_probe2, "PRUNE_DAYS", False)
    monkeypatch.setattr(node_probe2, "DECIDED", True)
    data = dict.fromkeys(("P", "Q", "Y", "V0sq", "Ppcc", "Qpcc"), np.zeros(1))
    undecided = []
    tree, _, _, kept = node_probe2.refit(data, 1., undecided=undecided)
    assert tree == canonical([(0, 1)]) and not kept
    assert undecided == [((2, 3), 1.)]
    assert node_probe2.refit(data, 1.)[0] == tree


def test_the_day_asks_each_attached_line(monkeypatch):
    P, model = toy(monkeypatch, {(0, 1, 2): 10., (3, 4): 1.})
    trees, _, _ = P.ask(model, [(0, 1, 2)], None, 0, 24, attached=[(3, 4)])
    assert trees["undecided 0"] == canonical([(0, 1, 2), (3, 4)])           # T + L, 1 better than T: open


def test_no_attached_question_when_the_tree_holds_it_or_it_would_cross(monkeypatch):
    P, model = toy(monkeypatch, {(0, 1, 2): 10.})
    trees, _, _ = P.ask(model, [(0, 1, 2)], None, 0, 24, attached=[(0, 1, 2), (2, 3)])
    assert not any(k.startswith("undecided") for k in trees)


def test_attach_off_gives_the_questions_of_the_tree_alone(monkeypatch):
    P, model = toy(monkeypatch, {(0, 1, 2): 10., (3, 4): 1.})
    alone, _, _ = P.ask(model, [(0, 1, 2)], None, 0, 24)
    monkeypatch.setattr(P, "ATTACH", False)
    off, _, _ = P.ask(model, [(0, 1, 2)], None, 0, 24, attached=[(3, 4)])
    assert off == alone


def test_each_attached_line_has_a_logged_fate(monkeypatch):
    """The fates logged at the day's start (FLEX_MODEL.md section 7): asked; held (the tree has it); crossing; the
    same tree as another question; out of reach (T + L at least m worse: answered without probing)."""
    P, model = toy(monkeypatch, {(0, 1, 2): 10., (3, 4): 1., (5, 6): -9.})
    fates = []
    trees, _, _ = P.ask(model, [(0, 1, 2)], None, 0, 24, attached=[(3, 4), (0, 1, 2), (2, 3), (3, 4), (5, 6)],
                        status=fates)
    assert fates == ["asked", "held", "crossing", "duplicate", "out of reach"]
    assert "undecided 0" in trees and "undecided 4" not in trees
    monkeypatch.setattr(P, "ATTACH", False)
    fates = []
    P.ask(model, [(0, 1, 2)], None, 0, 24, attached=[(3, 4)], status=fates)
    assert fates == []
