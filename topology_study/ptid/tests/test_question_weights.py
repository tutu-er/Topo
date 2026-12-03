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


def test_exact_count_against_the_overlap_count():
    """corrected (A_R = "mast"): the root-preserving MAST distance, times ROOT when a cabinet-scale line differs."""
    lead, rival = [(1, 2, 3), (1, 2, 3, 4, 5)], [(1, 2), (1, 2, 3, 4, 5)]
    assert P.corrected(lead, rival, 10) == P.moved(lead, rival, 10) == 1         # one meter moved: both 1
    assert P.corrected([(0, 1, 2)], [], 10) == 2 and P.moved([(0, 1, 2)], [], 10) == 3     # a line removed: k - 1
    big = tuple(range(12))
    assert P.corrected([big, (0, 1, 2)], [(0, 1, 2)], 20, root=2.) == 2*9         # keep the lateral and one more meter
    assert P.corrected([big], [tuple(range(14))], 20, root=2.) == 4.              # 2 meters moved into a 12-meter line
    assert P.corrected([tuple(range(10))], [tuple(range(9))], 20, root=2.) == 2.  # out of a 10-meter line: cabinet scale


def test_context_weights_wait_for_a_suspect_line_above():
    """WEIGHTS = "context": a question inside a suspect line is worth (1 - P_L) of its plain value; a question at the
    transformer is never discounted; with no suspect line the rule is the exact accuracy weight."""
    cab = tuple(range(10))
    lead = [cab, (0, 1)]
    trees = {"T": lead,
             "lat": [cab, (0, 1, 2)],                       # meter 2 into the lateral: inside the cabinet line
             "cab": [tuple(range(9)), (0, 1)]}              # meter 9 out of the cabinet line: at the transformer
    assert P.context_of(lead, trees["lat"]) == [cab] and P.context_of(lead, trees["cab"]) == []
    H = {"T": 0., "lat": 0., "cab": 0.}                     # both at a tie: P_cab = 1/2
    assert math.isclose(P.line_suspicion(trees, "T", H)[cab], .5)
    old = P.WEIGHTS
    try:
        P.WEIGHTS = "context"
        w = P.question_weights(trees, "T", H, {"lat": P.M, "cab": P.M}, 20)
        assert math.isclose(w["cab"], 1/20) and math.isclose(w["lat"], .5/20)
        far = dict(H, cab=50.)                              # the cabinet line settled: the lateral question at full value
        assert math.isclose(P.question_weights(trees, "T", far, {"lat": P.M}, 20)["lat"], 1/20, rel_tol=1e-9)
    finally:
        P.WEIGHTS = old


def test_no_a_r_counts_every_question_once():
    """A_R = "one": w_R = 2 p_R (1 - pi_R) / n * m / delta_R, whatever the rival changes."""
    trees = {"T": [tuple(range(12))], "big": [], "one": [tuple(range(11))]}
    old = P.WEIGHTS, P.A_R
    try:
        P.WEIGHTS, P.A_R = "accuracy", "one"
        w = P.question_weights(trees, "T", {"T": 0., "big": 0., "one": 0.}, {"big": P.M, "one": P.M}, 20)
        assert math.isclose(w["big"], 1/20) and math.isclose(w["one"], 1/20)
    finally:
        P.WEIGHTS, P.A_R = old


def test_default_weight_has_no_a_r_and_its_terms_are_the_hours():
    """The default (2026-12-03, the user): w_R = 2 p_R (1 - pi_R) / n * m / delta_R, whatever R changes, with p_R and pi_R
    from this hour's scores, rates and delta (`odds`): a cabinet line removed weighs what a one-meter move weighs."""
    assert P.WEIGHTS == "accuracy" and P.A_R == "one"
    big = tuple(range(12))
    trees = {"T": [big, (0, 1, 2)], "cab": [(0, 1, 2)], "one": [big, (0, 1)]}
    H, delta, rate = {"T": 0., "cab": 1., "one": 1.}, {"cab": 3., "one": 3.}, {"cab": .01, "one": .01}
    w = P.question_weights(trees, "T", H, delta, 20, rate)
    (p, pi), _ = P.odds(H, "T", delta, rate).values()
    assert math.isclose(w["cab"], w["one"]) and math.isclose(w["cab"], 2*p*(1-pi)/20*P.M/3.)
    later = P.question_weights(trees, "T", dict(H, cab=3.), dict(delta, cab=1.), 20, rate)   # an hour later: evidence
    assert later["cab"] < w["cab"]                         # against "cab" lowers p_R more than it raises m / delta_R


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
