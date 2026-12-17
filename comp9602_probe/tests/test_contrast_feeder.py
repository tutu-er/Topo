"""Smoke checks against the locked six-household feeder."""
import numpy as np
import pytest

from contrast.feeder import classify, history, prepare, replay
from contrast.proof import signatures
from contrast.risk import DELTA
from probe.model import make_case


def test_closest_rule_for_every_gain():
    g = signatures(3, [(0, -1, 1, 2), (2, -1, 0, 1)])
    for z in (1., 1.01, 2., 4.):
        np.testing.assert_array_equal(classify(float(DELTA)*z*g, g), np.arange(len(g)))
    with pytest.raises(ValueError):
        classify(np.full(g.shape, np.nan), g)


def test_history_rebuild_and_ac_contract():
    case = make_case("small", 21, 6)
    h, u, info = prepare(case.inputs)
    assert info["nuisance"] == 0. and info["status"] == "ready" and info["menu_size"] == 2
    assert info["physical_difference"] < 1.e-16 and info["min_margin"] > 0
    first = history(h)
    second = history(h, stored=first["parameters"])
    assert first["summary"] == second["summary"] and first["summary"]["core"] == 4
    old = first["parameters"].copy()
    old[0, 0] = -1.
    with pytest.raises(ValueError):
        history(h, stored=old)
    rec = replay(case, h, u, info, first["summary"]["cap"])
    assert rec["truth"]["truth_in_set"] and rec["actual"] == (0, 1)
    assert all(v["ok"] for v in rec["ac"])
    for row in rec["rates"].values():
        assert row["total"] == row["correct"]+row["undecided"]+row["wrong"] == 1000
        assert len(row["mean"]) == 3 and sum(row["picks"].values()) == 1000
