"""HG-W, the half-gap weights (probe_cert.HALF_GAP, the default since the second freeze, 2026-12-06; the user: "fix the
g/2 + A2-W as the main probing way, give it a new name"): every open question weighs w_R = 2 / (1 + e^(g_R / 2)),
g_R = H_R - H_lead, recomputed every hour, and nothing else. Run from topology_study:
    python -m pytest -q ptid/tests/test_half_gap_weights.py"""
import math
from pathlib import Path
import sys

from ptid.runs import probe_cert as P

TREES = {"T": [(1, 2, 3)], "R": [(1, 2)], "S": [(1, 2, 3, 4)], "U": [(2, 3)]}


def test_half_gap_is_the_default():
    assert P.HALF_GAP is True and P.WEIGHTS == "accuracy" and P.STAKES


def test_twice_the_odds_with_half_the_gap():
    """At a tie 1; at a gap of 2, 2 / (1 + e); a rival scored above the leader (g < 0, the leader changes only by m)
    takes the same formula and weighs more than 1 (the user: "just use g/2 for all")."""
    H = {"T": 0., "R": 0., "S": 2., "U": -1.}
    w = P.question_weights(TREES, "T", H, {"R": P.M, "S": P.M-2, "U": P.M+1}, 74, None, 24, None)
    assert math.isclose(w["R"], 1.) and math.isclose(w["S"], 2/(1+math.e))
    assert math.isclose(w["U"], 2/(1+math.exp(-.5))) and w["U"] > 1.
    near = P.question_weights(TREES, "T", dict(H, S=4.4), {"S": .2}, 74)["S"]
    assert near > .19 and near/(2/(1+math.exp(4.4))) > 7      # near m: about 8 times the full-gap weight


def test_nothing_else_moves_the_weight():
    """No a_R, phi_R - pi_R, 1/n or m / delta_R: n, delta, the passive rate, the order rate and the hours left change
    nothing."""
    H = {"T": 0., "R": 3.}
    base = P.question_weights(TREES, "T", H, {"R": 1.6}, 74, {"R": .05}, 24, {"R": .4})["R"]
    assert math.isclose(base, 2/(1+math.exp(1.5)))
    assert P.question_weights(TREES, "T", H, {"R": 4.}, 10, {"R": 2.}, 1, None)["R"] == base
    assert P.question_weights(TREES, "T", H, {"R": .2}, 200, None, 24, {"R": 0.})["R"] == base


def test_the_weights_of_the_tested_replay_arm(monkeypatch):
    """weight_parts.py's KEEP=phalf, the replays HG-W was chosen on (e4b_parts_phalf.jsonl), weighs every question as
    HALF_GAP does, to the last bit; with HALF_GAP off the day weighs as the parts' KEEP=all (the first freeze)."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"experiments"/"node_miqp"/"diagnostics"))
    import weight_parts
    H = {"T": 0., "R": .3, "S": 4.1, "U": -2.2}
    delta, rate, reach = {"R": 4.3, "S": .5, "U": 6.8}, {"R": .05, "S": .02, "U": .1}, {"R": .4, "S": .3, "U": .5}
    for hours in (24, 7):
        args = (TREES, "T", H, delta, 74, rate, hours, reach)
        assert P.question_weights(*args) == weight_parts.weights_from({"phalf"})(*args)
        monkeypatch.setattr(P, "HALF_GAP", False)
        old = P.question_weights(*args)
        new = weight_parts.weights_from(weight_parts.parts_of("all"))(*args)
        assert old.keys() == new.keys() and all(math.isclose(old[k], new[k], rel_tol=1e-12) for k in old)
        monkeypatch.setattr(P, "HALF_GAP", True)
