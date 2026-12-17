from itertools import product

import numpy as np
from scipy.special import ndtr

from probe.model import make_case
from reserve.feeder import setup, masks, witnesses, schedule, validation
from reserve.model import SIGNAL, Problem, bisect
from reserve.proof import integer, certify
from reserve.reference import blind, signed, extra


def test_six_home_reconstruction_and_unreachable_group():
    case = make_case("small", 21, 0)
    h, u, info = setup(case.inputs)
    assert info["readers"] == [2, 4] and info["pulse_meter"] == 0
    for inside in (False, True):
        bits, z = masks(h, info, inside)
        assert bits[1, 0] == (-1 if inside else 1)
        assert z[1].tolist() == ([1, 1, 0, 0, 1, 1] if inside else [1, 1, 1, 1, 0, 0])
        w = witnesses(h, info, u[1], inside=inside)
        assert w["summary"]["min_slack"] > 10 and w["summary"]["contrast_error"] < 1.e-15
    a = blind(h, u, info)
    assert a["laterals"] == [1, 2] and a["max_residual"] < 1.e-14
    p = Problem((1,), 4000, 2000, 4)
    sol = bisect(p)
    rec = dict(whole=integer(p, sol, certify(p, sol)), loss=p.loss)
    v = validation(case, h, u, info, rec, a["cap"])
    assert v["truth"]["truth_in_set"] and v["correct"]+v["wrong"] == v["total"] == 1000


def test_signed_cube_and_threshold_for_nonvertex_losses():
    case = make_case("n6", 61, 4)
    h, _, info = setup(case.inputs)
    words = set()
    for inside in (False, True):
        b, u = masks(h, info, inside)
        assert len(b) == 1024
        assert np.all(u[1:, info["pulse_meter"]] == 1)
        assert np.all(u[1:, info["readers"][-1]] == inside)
        np.testing.assert_array_equal(b, u[:, info["readers"][:-1]]-u[:, info["readers"][-1:]])
        words.update(map(tuple, u))
    assert len(words) == 2047
    p = Problem((1.,)*10, 4000, 2000, 4)
    z = bisect(p)
    y = integer(p, z, certify(p, z))["plan"]
    ext = signed(p, y)
    assert ext["labels"] == 2047 and ext["cost"] == 68037 and set(extra(p)) == {534}
    for i, j in product(range(0, 2300, 121), (0, 1, 2)):
        t = np.array(y[:-1], float)
        t[j] -= i
        t[-1] -= 2321-i
        q = np.sqrt(p.c*t)
        u = np.sqrt(q*q+2*np.log(2))
        d = 2*np.sqrt(p.c*(t+extra(p)))
        assert np.all((2*ndtr(u)-1 >= ndtr(q)) & (ndtr(d-u) >= ndtr(q)))
        assert np.all(u*SIGNAL/d > SIGNAL/2)
    v = schedule(y, 48)
    assert np.ptp(v.sum(0)) == 1 and np.all(v.sum(1) == y[:-1])
