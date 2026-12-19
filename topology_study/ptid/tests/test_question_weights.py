"""The probing day's feedback kappa_R (step 3b, probe_cert.kappa_of) and the log-only truth direction. The question
weights are HG-W's (test_half_gap_weights.py); the first freeze's weights and their tests (a_R, pi_R, phi_R, the
"stakes" and "context" rules) were removed at OF (2026-12-19) and run at 71769df or earlier. Run from topology_study:
    python -m pytest -q ptid/tests/test_question_weights.py"""
import math

from ptid.runs import probe_cert as P


def test_kappa_half_keeps_harmful_evidence_useful():
    """p0 = 1/2 (the default since 2026-12-04, the user; KAPPA_HALF until OF, the day's only p0 since). The gap fell
    from 2 to 0 as predicted (5 hours of 0.4): with p0 = p_R at the start (0.12) kappa fell to 0.73, half believing the
    orders failed; with p0 = 1/2 it stays above 0.9. A gap that does not move still lowers kappa either way."""
    gap_p0 = 1/(1+math.exp(2.))
    assert P.kappa_of(-2., 2., gap_p0) < .75 < .9 < P.kappa_of(-2., 2., .5)
    assert math.isclose(P.kappa_of(2., 2., .5), P.kappa_of(-2., 2., .5))       # direction-free at p0 = 1/2
    assert P.kappa_of(0., 6., .5) < .7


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


def test_truth_direction_on_a_check_feeder():
    """The log-only truth direction (E4b's aim checks) works on a node_study feeder, which has no truth() method: from a
    tree missing one true line, the truth is toward it (MAST and right paths both up) and a wrong extra line is away."""
    from ptid.method.sets import canonical
    from ptid.runs.node_study import Feeder, truth
    f = Feeder(blocks=6, per=2, shared=(0, 2, 3), r_shared=.012, excitation=.32, hours=24, seed=3)
    true = canonical(truth(f)[0])
    missing = max(true, key=len)                                  # the shared line over blocks 0, 2, 3
    base = [C for C in true if C != missing]
    wrong = canonical([*base, (0, 1, 2, 3)])                      # blocks 0 and 1 joined: not a true line
    d = P.truth_direction(f, {"T": base, "truth": true, "wrong": wrong})
    assert d["truth"][0] > 0 and d["truth"][1] > 0
    assert d["wrong"][0] <= 0 and d["wrong"][1] <= 0
