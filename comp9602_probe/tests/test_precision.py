"""Sharp 48-trial controls. Historical eligibility is tested separately."""
from fractions import Fraction as F
from math import exp, sqrt

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import ndtr

from joint.balance import phi
from joint.converse import converse, exp_bounds, pair_lower
from joint.sharp import assignment, conditional, upper
from joint.sharp_check import audit_lower, audit_upper


def test_intersections():
    for x in (F(0), F(307, 100), F(38, 7), F(14)):
        lo, hi = exp_bounds(x)
        assert 0 <= hi-lo < F(1, 10**27)
        assert abs(float(lo)/exp(float(x))-1.) < 2e-15
    for t in (F(31, 10), F(13, 5)):
        v = pair_lower(t, F(1, 191))
        ref = quad(lambda x: phi(x)*ndtr(-(float(t)*191+x)/sqrt(191**2-1)),
                   float(t), 10, epsabs=1.e-15)[0]
        assert .9999*ref < float(v) <= ref
    for r in (F(1, 2), F(7, 10), F(87, 100)):
        val = conditional(F(7, 2), F(8, 5), r)
        ref = quad(lambda x: phi(x)*ndtr((1.6-float(r)*x)/sqrt(1-float(r)**2)), 3.5, 11)[0]
        assert ref <= float(val) < ref+1e-7


def test_two_universal_lower_bounds():
    z = converse()
    assert z["guaranteed_minimum"] == 3136 and z["equal"]["at"] == 5175
    assert .050001 < z["exactly36"]["error"] < .050003
    assert .050007 < z["equal"]["exact36"] < .050008
    assert min(audit_lower(z)) > z["exactly36"]["error"]


def test_feasible_template_and_blind_control():
    for j in range(12):
        p = assignment([i for i in range(12) if i != j])
        assert len(p) == 48 and len(set(p)) == 44 and j not in set(o.up for o in p)
    with pytest.raises(ValueError, match="access"):
        assignment(range(10))


def test_shared_plan_is_certified_for_all_4083_candidates():
    p = assignment(range(11))
    u = upper(p)
    assert u["minimum"] == "191/6912" and u["pairs"] == 8333403
    assert u["k"] == 3136 and u["equal"]["k"] == 5176
    assert max(u["corrected"]) < u["scale"]//20 < max(u["raw"])
    assert u["equal"]["flat"] < .05 < u["equal"]["initial"]
    assert np.array_equal(np.bincount(u["classes"]), [1, 36, 30, 4016])
    assert audit_upper(p, u)["entries"] == 2*8333403
    with pytest.raises(ValueError):
        upper(p[:-1]+[p[0]])
