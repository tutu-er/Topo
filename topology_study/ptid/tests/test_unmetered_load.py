"""The unmetered load as leaf n (2026-12-02, standalone/UNMETERED_LOAD.md): the gate models it on the check feeder, the
true tree with it scores better than without it, the node flip test certifies a line's meters (the union that differs
only by the load is the load's place question, not a rival), and the load's place has its own certificate. Run from
topology_study:  python -m pytest -q ptid/tests/test_unmetered_load.py"""
from ptid.method.sets import canonical
from ptid.runs.node_probe2 import certify, load_place
from ptid.runs.node_study import LoadFeeder, Simulator, model_of, node_label, score, truth

F = LoadFeeder(blocks=6, per=2, shared=(0, 2, 3), r_shared=.012, excitation=.32, hours=72, seed=3, hidden=(1, .10))


def test_the_load_is_a_leaf_and_its_place_is_certified():
    data = Simulator(F).history()
    model, load = model_of(data)
    assert load and model.leaves == F.n+1                       # the gate: 10% of the metered power
    tree = canonical(F.truth_leaves())
    assert (2, 3, F.n) in tree                                  # the load inside lateral 1 (meters 2, 3)
    flat = canonical(truth(F)[0])                               # the same meter lines, the load at the root
    assert score(model, tree) < score(model, flat)              # the data prefer the load where it is
    place = load_place(model, tree)
    assert place["path"] == [[2, 3]] and place["decided"]       # every move of the load is at least m worse


def test_the_node_flip_test_does_not_count_the_load_as_a_rival():
    data = Simulator(F).history()
    model, _ = model_of(data)
    tree = canonical(F.truth_leaves())
    line = (2, 3, F.n)
    lab = node_label(model, tree, line, 30.)
    if lab["other"] is not None:                                # the best other union has other meters
        assert tuple(i for i in lab["other"] if i < F.n) != (2, 3)
    cert = certify(model, tree, line, F.n, 30.)
    assert cert["meter_gap"] > 0                                # the one-meter check moves meters only
