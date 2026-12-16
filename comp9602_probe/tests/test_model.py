from dataclasses import replace

import numpy as np
import pytest

from probe.certificates import Checker, check_counts, feasible_weights, master_upper
from probe.domain import Domain, toy
from probe.model import (BASE, EFF, ZBASE, actions, build, costs, covariance,
                         make_case, make_design, roles)
from probe.oracle import LinearOracle, Separator
from probe.screen import equipment, screen, structural_test


@pytest.fixture(scope="module")
def small():
    return make_case("small", 21, 6)


def test_units_costs_and_gate(small):
    h = build(small.inputs, 4)
    assert (h.model.n, h.model.T, h.model.p_s) == (6, 192, 2)
    assert ZBASE == pytest.approx(.8) and BASE == 200
    assert h.beta == pytest.approx(np.log(6*192) - 1.96)
    assert h.gate("tight")[1] is None
    assert h.gate("broad")[1] is not None
    assert [t.check["k"] for t in h.trees] == [3, 4]
    for t in h.trees:
        assert t.fit_gap < 1e-7
        assert t.score(t.fit) == pytest.approx(t.check["raw_score"], abs=1e-9)
    assert roles(small.inputs) == (0, 2, 4)
    menu = actions(small.inputs)
    np.testing.assert_allclose(costs(menu), [0, 3.6, 3.6, 15.6])
    assert not equipment(h, 2 * menu[1])["room"]
    assert not equipment(replace(h, p=h.p+1), menu[0])["capacity"]
    assert screen(replace(h, v0sq=.85**2), h.gate("broad")[1])[0] is None


def test_structure_overlap_and_noise(small):
    h = build(small.inputs, 4)
    dom = h.gate("broad")[1]
    menu, records = screen(h, dom)
    assert all(x["accepted"] for x in records)
    assert len(records[1]["voltage"][0]) == 6
    assert structural_test(h, dom, menu, 60, 3.6)["tree1_max_row_error"] == 0
    a, b, c = roles(small.inputs)
    R = h.trees[1].response(menu[1])
    x = dom[1].lo
    assert (R[b] - R[c]) @ x == pytest.approx(.00015)
    assert 4*EFF == pytest.approx(.01)
    Sigma = covariance([b, c], 60)
    assert Sigma[0, 0] == pytest.approx(2 * Sigma[0, 1])
    assert covariance([b], 1)[0, 0] == pytest.approx(60 * Sigma[0, 0])
    # A and C considered separately can each be mimicked. The same
    # impedances cannot simultaneously mimic their joint allocation.
    d = make_design(h.trees, dom, menu, [b], 3.6, 60)
    sep = Separator(d)
    assert sep(np.array([0, 1, 0, 0])).hi < 1e-8
    assert sep(np.array([0, 0, 1, 0])).hi < 1e-8
    z = sep(np.array([0, 1, 1, 0]))
    exact = .00015**2 / (8 * Sigma[0, 0])
    assert z.lo - 1e-12 <= exact <= z.hi + 1e-12
    h0 = build(small.inputs, 0, model=h.model)
    assert structural_test(h0, h0.gate("broad")[1], menu, 60, 3.6)["max_common_q"] == 0.


def test_n6_start_and_refit():
    case = make_case("n6", 61, 4)
    assert case.validation_label() == -1  # past proposal need not be the truth
    h = build(case.inputs, 4)
    s = [t.check["old_box_score"] for t in h.trees]
    assert s[0] - s[1] == pytest.approx(case.legacy_gain, abs=1e-6)
    assert h.gate("tight")[1] is not None


def test_support_and_exact_checker():
    dom = Domain(np.zeros(2), np.ones(2), np.eye(2), np.full(2, .5), .25, np.full(2, .5))
    oracle = LinearOracle(dom)
    for c in (np.array([3., -4.]), np.array([-2., 1.])):
        target = .5 * c.sum() - .25 * np.linalg.norm(c)
        lo, hi, _ = oracle(c)
        assert lo <= target + 1e-12 and hi >= target - 1e-12
        assert hi - lo < 1e-7
    with pytest.raises(ArithmeticError):
        Checker(toy()).values(np.array([1.000001]))
    with pytest.raises(ValueError):
        replace(toy(), budget=-.1)
    # Deliberately perturbed LP dual, repaired before computing an upper bound.
    costs2 = np.array([0., 2.])
    w = feasible_weights(np.array([-1e-8, 1+1e-8]), costs2, .3)
    check_counts(w, costs2, .3)
    ub = master_upper([np.array([0., 1.]), np.array([1., 0.])],
                      costs2, .3, np.array([-.5000001, -1., 1e-7]))
    assert .15 <= ub < .15001
    with pytest.raises(ValueError):
        check_counts(np.array([1, 1]), costs2, .3)
