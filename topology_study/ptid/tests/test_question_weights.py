"""The probing day's question weights (probe_cert.WEIGHTS, 2026-12-03): "accuracy" counts the meters a question would
correct, each once, a meter of cabinet scale counting ROOT, times twice the chance the leader is wrong, per unit of the
evidence still needed; "stakes" counts every meter whose set of lines differs. Run from topology_study:
    python -m pytest -q ptid/tests/test_question_weights.py"""
import math

from ptid.runs import probe_cert as P


def test_one_meter_moved_counts_one_meter():
    lead = [(1, 2, 3), (1, 2, 3, 4, 5)]
    rival = [(1, 2), (1, 2, 3, 4, 5)]
    assert P.moved(lead, rival, 10) == 1                       # meter 3 only
    assert P.stakes(lead, rival, 10) == 3                      # stakes: meters 1, 2 and 3 (their line changed)


def test_cabinet_scale_meters_count_root():
    big = tuple(range(12))
    lead, rival = [big, (0, 1, 2)], [(0, 1, 2)]                # the 12-meter line removed
    assert P.moved(lead, rival, 20, root=2.) == 24.
    grown = tuple(range(14))
    assert P.moved([big], [grown], 20, root=2.) == 4.          # a child of 2 meters moved into a 12-meter line
    assert P.moved([(0, 1, 2)], [(0, 1, 2, 3)], 20, root=2.) == 1.     # below cabinet scale: 1 each


def test_accuracy_weight_at_a_near_tie_and_far_from_it():
    lead, rival = [(1, 2, 3), (1, 2, 3, 4, 5)], [(1, 2), (1, 2, 3, 4, 5)]
    trees = {"T": lead, "R": rival}
    old = P.WEIGHTS
    try:
        P.WEIGHTS = "accuracy"
        tie = P.question_weights(trees, "T", {"T": 0., "R": 0.}, {"R": P.M}, 10)["R"]
        assert math.isclose(tie, 1/10)                         # a_R / n at p = 1/2 and delta = m
        far = P.question_weights(trees, "T", {"T": 0., "R": 4.}, {"R": P.M}, 10)["R"]
        assert math.isclose(far, 1/10*2/(1+math.exp(4.)))      # the leader far less likely wrong
        P.WEIGHTS = "stakes"
        assert math.isclose(P.question_weights(trees, "T", {"T": 0., "R": 0.}, {"R": P.M}, 10)["R"], 3/10)
    finally:
        P.WEIGHTS = old


def test_passive_discount():
    """pi_R: a question that a week of passive data settles anyway is worth little to probing; one it never settles keeps
    its full importance."""
    lead, rival = [(1, 2, 3), (1, 2, 3, 4, 5)], [(1, 2), (1, 2, 3, 4, 5)]
    trees, H = {"T": lead, "R": rival}, {"T": 0., "R": 0.}
    assert P.passive_settles(0., 2.) == 0.
    assert P.passive_settles(1., 2.) > .99                      # 168 units a week against a need of 2
    old = P.WEIGHTS
    try:
        P.WEIGHTS = "accuracy"
        none = P.question_weights(trees, "T", H, {"R": P.M}, 10, {"R": 0.})["R"]
        fast = P.question_weights(trees, "T", H, {"R": P.M}, 10, {"R": 1.})["R"]
        assert math.isclose(none, 1/10) and fast < 1e-3*none
    finally:
        P.WEIGHTS = old
