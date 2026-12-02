"""Algorithm 1 without labels and anchors (Settings.labels = False, arm N; 2026-12-02) runs, records the tree after
each step, and scores within m of the method on the small feeder. Run from topology_study:
    python -m pytest -q ptid/tests/test_labels_off.py"""
from dataclasses import replace

from ptid.method.identify import Settings, identify
from ptid.method.sets import canonical, compatible
from ptid.runs.node_study import score
from ptid.tests.test_node_study import small

FAST = Settings(short_seconds=20., long_seconds=20., flip_seconds=10., node_seconds=20., start_seconds=2.,
                node_gamma=.5, node_swap=True, node_warm=True)


def test_algorithm_1_without_labels():
    f, data, model = small()
    out = identify(data["P"], data["Q"], data["Y"], data["V0sq"], st=replace(FAST, labels=False))
    ref = identify(data["P"], data["Q"], data["Y"], data["V0sq"], st=FAST)
    assert out["anchors"] == () or len(out["anchors"]) == 0
    assert all(x["anchors"] == 0 for x in out["rounds"])
    assert all(set(x["trees"]) == {"solve", "price", "swap"} for x in out["rounds"] if "trees" in x)
    T = canonical(map(tuple, out["tree"]))
    assert all(compatible(C, D) for C in T for D in T)
    assert score(model, T) <= score(model, canonical(map(tuple, ref["tree"])))+4.6
