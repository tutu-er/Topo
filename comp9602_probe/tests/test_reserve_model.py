"""Independent direct checks on the two-stage allocation and its bounds."""
from itertools import product

import numpy as np
import pytest
from scipy.optimize import minimize
from scipy.special import ndtr

from reserve.model import Problem, B, TARGET, bisect, planes, matched_point
from reserve.proof import certify, integer, success, GOAL


def all_losses(x, c, loss, reserve):
    """Exhaust both players' integer moves including incomplete attacks."""
    def value(e):
        choices = product(*(range(l+1) for l in e))
        return max(np.prod(ndtr(np.sqrt(c*(x-e+np.array(repair)))))
                   for repair in choices if sum(repair) <= reserve)
    return min(value(np.array(erase)) for erase in product(
        *(range(min(int(t), loss)+1) for t in x)) if sum(erase) <= loss)


@pytest.mark.parametrize("noise", [(1, 1, 1), (.5, 1., 2.), (1.4, 1.3, 1.2)])
def test_vertex_reduction_with_feedback(noise):
    for x in (np.array([7, 5, 6]), np.array([4, 4, 4])):
        for loss in range(5):
            for reserve in range(loss+1):
                p = Problem(noise, loss, reserve, 3)
                assert abs(all_losses(x, p.c, loss, reserve)
                           - p.probability([*x, reserve])) < 2.e-15


def test_outside_cap_counterexample():
    # In hundreds of records. A loss of 40 cannot be concentrated on
    # a site with only 26. Always restore that site first.
    c = 100*Problem((1., 1.), 0, 0, 1).c
    assert np.prod(ndtr(np.sqrt(c*[26, 40]))) > .95
    assert np.prod(ndtr(np.sqrt(c*[16, 50]))) < .93
    # Exactly the same obstruction on a small grid of 1000-record blocks.
    actual = all_losses(np.array([3, 5]), 10*c, 4, 3)
    assert actual == pytest.approx(np.prod(ndtr(np.sqrt(10*c*[3, 4]))))
    assert actual > .95 > np.prod(ndtr(np.sqrt(10*c*[2, 5])))
    with pytest.raises(ValueError, match="full exposure"):
        Problem((1., 1.), 4000, 3000, 3)


@pytest.mark.parametrize("p,expected", [
    (Problem((1,), 4000, 2000, 4), 6083),
    (Problem((1,)*10, 0, 0, 4), 50756),
    (Problem((1,)*10, 4000, 2000, 2), 58793),
    (Problem((1,)*10, 4000, 2000, 4), 62697),
    (Problem((1,)*10, 4000, 2000, 8), 65400),
    (Problem((1,)*10, 3000, 2000, 4), 58697)])
def test_integer_residue_and_independent_tangents(p, expected):
    z = bisect(p)
    a, b = certify(p, z), certify(p, planes(p))
    assert max(a["gap"], b["gap"]) < 1.e-6
    assert max(a["lower"], b["lower"]) <= min(a["upper"], b["upper"])
    w = integer(p, z, a)
    assert w["cost"] == expected and w["optimal"]
    assert w["test"]["surplus"] > 0 and w["test"]["residues"] <= p.n
    assert success(p, w["plan"]) >= GOAL
    if p.n == 10 and p.price == 8:
        assert w["cost"] > np.ceil(a["upper"])


def test_unequal_against_direct_constrained_solver():
    p = Problem((1., 1., 1.35, 1.5, 2.), 4000, 2000, 2)
    z = planes(p)
    cert = certify(p, z)
    assert cert["gap"] < 1.e-6 and cert["success"] >= TARGET
    # Direct product formulation in thousands, no supporting planes.
    def f(x):
        y = 1000*x[:-1] + np.eye(p.n)*(1000*x[-1]-p.loss)
        return ndtr(np.sqrt(y*p.c)).prod(axis=1)-TARGET
    ans = minimize(lambda x: p.cost@x, np.r_[[13.]*p.n, 1.], method="SLSQP",
                   bounds=[(4.1, None)]*p.n+[(0., 2.)], constraints=[dict(type="ineq", fun=f)],
                   options=dict(ftol=1.e-12, maxiter=250))
    assert ans.success and min(f(ans.x)) > -1.e-9
    assert cert["lower"]-.001 <= 1000*ans.fun <= cert["upper"]+.001
    assert integer(p, z, cert)["success"] >= TARGET
    with pytest.raises(ValueError):
        bisect(p)


def test_price_from_value_derivative_and_translation():
    p = Problem((1,)*10, 4000, 2000, 4)
    q = Problem((1,)*10, 3000, 2000, 4)
    a = np.asarray([matched_point(p.c[0], p.n, u) for u in np.linspace(B/10, .99*B, 80)])
    assert np.min(np.diff(a, axis=0)) > 0
    secant = p.n*np.diff(a[:, 0])/np.diff(a[:, 1])
    assert np.all((a[:-1, 2] < secant) & (secant < a[1:, 2]))
    v, w = bisect(p)["plan"], bisect(q)["plan"]
    assert abs(v[0]-w[0]) < .001 and abs(v[-1]-w[-1]-1000) < .001


def test_limit_and_bad_witness():
    p = Problem((1,)*10, 4000, 2000, 4)
    with pytest.raises(ArithmeticError):
        bisect(p, limit=1)
    with pytest.raises(ArithmeticError):
        planes(p, limit=1)
    z = bisect(p)
    z["weights"][2] = -1.
    with pytest.raises(ValueError, match="weights"):
        certify(p, z)
    with pytest.raises(ValueError):
        success(p, [5000]*10+[2001])
