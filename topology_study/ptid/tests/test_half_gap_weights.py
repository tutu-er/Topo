"""HG-W, the half-gap weights (the second freeze, 2026-12-06; the user: "fix the g/2 + A2-W as the main probing way,
give it a new name"; the only rule since OF, 2026-12-19): every open question weighs w_R = 2 p_R,
p_R = 1 / (1 + e^(g_R / 2)), g_R = H_R - H_lead, recomputed every hour, and nothing else. Run from topology_study:
    python -m pytest -q ptid/tests/test_half_gap_weights.py"""
import math

from ptid.runs import probe_cert as P


def test_hg_w_is_the_only_rule():
    """STAKES on (HG-W's weights; off only in the UW ablation) and the first freeze's weight switches gone (OF)."""
    assert P.STAKES is True
    assert not any(hasattr(P, x) for x in ("HALF_GAP", "WEIGHTS", "PI", "PHI", "A_R", "ROOT", "PASSIVE_HOURS",
                                           "KAPPA_HALF", "DEVICES", "odds", "probing_settles", "order_rate",
                                           "context_weights"))


def test_twice_the_odds_with_half_the_gap():
    """At a tie 1; at a gap of 2, 2 / (1 + e); a rival scored above the leader (g < 0, the leader changes only by m)
    takes the same formula and weighs more than 1 (the user: "just use g/2 for all")."""
    H = {"T": 0., "R": 0., "S": 2., "U": -1.}
    w = P.question_weights(H, "T", {"R": P.M, "S": P.M-2, "U": P.M+1})
    assert math.isclose(w["R"], 1.) and math.isclose(w["S"], 2/(1+math.e))
    assert math.isclose(w["U"], 2/(1+math.exp(-.5))) and w["U"] > 1.
    near = P.question_weights(dict(H, S=4.4), "T", {"S": .2})["S"]
    assert near > .19 and near/(2/(1+math.exp(4.4))) > 7      # near m: about 8 times the full-gap weight


def test_weights_are_twice_p_r_to_the_bit():
    """The logged p_R is HG-W's, 1 / (1 + e^(g_R / 2)), and w_R = 2 p_R exactly (the day asserts it every hour); the
    shortfalls choose the questions only, never their weights."""
    import numpy as np
    rng = np.random.default_rng(19)
    for _ in range(200):
        H = {"T": float(rng.normal(0., 3.)), **{f"R{i}": float(rng.normal(0., 6.)) for i in range(6)}}
        delta = {k: float(rng.uniform(.01, 9.)) for k in H if k != "T"}
        w, p = P.question_weights(H, "T", delta), P.p_wrong(H, "T", delta)
        assert w.keys() == p.keys() == delta.keys()
        assert all(w[k] == 2*p[k] and p[k] == 1./(1.+math.exp(min(50., (H[k]-H["T"])/2))) for k in w)
        assert P.question_weights(H, "T", dict.fromkeys(delta, 1.)) == w
