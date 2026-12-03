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
    """pi_R (PI = "decided"): a question that the passive hours left will decide anyway (gap at least m at the end of
    the day) is worth little to probing; one they never decide keeps its full importance."""
    lead, rival = [(1, 2, 3), (1, 2, 3, 4, 5)], [(1, 2), (1, 2, 3, 4, 5)]
    trees, H = {"T": lead, "R": rival}, {"T": 0., "R": 0.}
    assert P.PI == "decided"
    assert P.settled_by_end(1., 0., 24) == 0. and P.settled_by_end(P.M, 0., 24) == 1.   # no passive evidence: the gap stays
    assert P.settled_by_end(0., 1., 24) > .99                  # 24 units in the day against m
    old = P.WEIGHTS
    try:
        P.WEIGHTS = "accuracy"
        none = P.question_weights(trees, "T", H, {"R": P.M}, 10, {"R": 0.})["R"]
        fast = P.question_weights(trees, "T", H, {"R": P.M}, 10, {"R": 1.})["R"]
        assert math.isclose(none, 1/10) and fast < .01*none
        late = P.question_weights(trees, "T", H, {"R": P.M}, 10, {"R": 1.}, hours=1)["R"]
        assert late > .99*none                                 # an hour before the end, passive data no longer decide it
    finally:
        P.WEIGHTS = old


def test_pi_follows_the_gap():
    """The user (2026-12-03): pi is the feedback. Orders that work raise the gap, so pi rises toward 1 and the weight
    1 - pi moves to other questions; orders that go the rival's way lower the gap and pi falls."""
    rate, hours = .05, 12                                      # 0.6 units of passive evidence left
    start = P.settled_by_end(2., rate, hours)
    assert P.settled_by_end(4., rate, hours) > start > P.settled_by_end(0., rate, hours)
    assert P.settled_by_end(6., rate, hours) > .9


def test_kappa_measures_usefulness_not_direction():
    """KAPPA = "usefulness": evidence that arrives as predicted keeps kappa at 1 whichever way it goes (when the rival
    was not ruled out); evidence that does not arrive lowers it. The old rule ("leader") read the rival's way as
    useless."""
    assert P.KAPPA == "usefulness"
    assert P.kappa_of(0., 0., .3) > .99                        # no data: the prior's mean, 1
    useful = P.kappa_of(4., 4., .3)                           # the gap grew as predicted
    harmful = P.kappa_of(-4., 4., .3)                         # it shrank as much: the rival's way
    useless = P.kappa_of(0., 4., .3)                          # it did not move
    assert useful > .9 and harmful > .7 and useless < .6
    assert P.kappa_of(-4., 4., 0.) < .4                        # a rival ruled out at the start: a shrinking gap is noise
    old = P.KAPPA
    try:
        P.KAPPA = "leader"
        assert P.kappa_of(-4., 4., .3) == P.KAPPA_MIN and math.isclose(P.kappa_of(2., 4., 0.), 2/3)
    finally:
        P.KAPPA = old
    assert 2/3 < P.kappa_of(2., 4., 0.) < .85                 # p0 = 0: the old rule's posterior kept at kappa >= 0
