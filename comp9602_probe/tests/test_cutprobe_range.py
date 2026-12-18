"""Check the proofs on raw label boxes, including failures of the reduction."""

from fractions import Fraction as Q
from itertools import combinations

import numpy as np
import pytest

from cutprobe.overlap_check import exact_game
from cutprobe.range_check import certify, qlap, raw_score, reference, resistances
from cutprobe.rangegame import premium, probes, solve, uniform_test


@pytest.mark.parametrize(
    "c", ([1, 16], [1, 1, 1, 5], [1, 2, 3, 16], [1, 2, 4, 8, 16, 32])
)
@pytest.mark.parametrize("start", ("price", "uniform"))
def test_cost_bracket(c, start):
    trace = []
    ans = solve(c, start=start, record=lambda *state: trace.append(state))
    assert ans.status == "tolerance" and ans.steps == len(trace)
    proof = certify(c, ans.edges, ans.weights, ans.witness)
    assert 0 <= proof["gap"] <= Q(1, 10**6)
    assert abs(ans.upper / float(proof["upper"]) - 1) <= 1e-6
    assert abs(ans.lower / float(proof["lower"]) - 1) <= 1e-6
    assert ans.edges.min() > 0
    assert ans.weights.sum() == pytest.approx(1)
    u = probes(len(c), ans.edges)
    assert np.all(u.sum(axis=1) == 0)
    assert np.dot(c, (u**2).sum(0)) == pytest.approx(1)
    m = len(c)
    i, j = np.triu_indices(m, 1)
    d = np.array(c)
    w = (
        np.maximum(d[i] + d[j] - d.mean(), 1e-6 * d.mean())
        if start == "price"
        else np.ones(len(i))
    )
    last = -1
    for k, low, high, avg, lower, upper in trace:
        assert low <= high + 1e-10 and lower >= last
        assert np.log(upper / lower) * k <= np.log(w.sum() / min(w)) + 1e-8
        assert avg >= upper - 1e-10
        last = lower
    equal = 2 * (m - 1) * np.mean(c)
    if uniform_test(c) >= 0:
        assert proof["lower"] <= Q(float(equal)) <= proof["upper"]
    else:
        assert float(proof["upper"]) < equal
    if m <= 4:
        assert raw_score(u, 1).min() * float(proof["scale"]) == pytest.approx(
            1, abs=1e-10
        )
        assert raw_score(u, 3).min() * float(proof["scale"]) == pytest.approx(
            1, abs=1e-10
        )


@pytest.mark.parametrize(
    "m,price", [(2, 16), (3, 4), (3, 30), (4, 1), (4, 5), (4, 16), (4, 120)]
)
@pytest.mark.parametrize("width", [0, 0.05, 0.25, 1 / 3, 0.4, 0.5, 1, 3])
def test_entire_frontier(m, price, width):
    rec = premium(m, price, width)
    i, j = np.triu_indices(m, 1)
    g = np.where(j == m - 1, rec.premium_edge, rec.ordinary_edge)
    c = np.array([1] * (m - 1) + [price])
    assert (c[i] + c[j]) @ g == pytest.approx(rec.cost)
    score = raw_score(probes(m, g), width)
    assert len(score) == (2**m - 1) * (2**m - 2) // 2
    assert min(score) == pytest.approx(1, abs=2e-11)
    if m == 2 or min(width, 0.5) <= rec.switch:
        assert rec.equal_cost == rec.cost
    else:
        assert rec.equal_cost > rec.cost
    uniform = np.full_like(g, rec.equal_cost / (sum(c) * (m - 1)), dtype=float)
    assert min(raw_score(probes(m, uniform), width)) == pytest.approx(1)


@pytest.mark.parametrize("width", [0, 0.18, 1 / 3, 0.45, 1.5])
def test_independent_optimization(width):
    c = np.array([1, 1, 1, 16])
    ans = reference(c, width)
    assert ans["value"] == pytest.approx(premium(4, 16, width).cost, rel=3e-7)
    if width >= 1:
        assert reference(c)["value"] == pytest.approx(ans["value"], rel=3e-7)


def test_exact_examples():
    game = premium(4, 16, 3)
    assert game.switch == pytest.approx(1 / 3)
    assert game.cost == 27 and game.equal_cost == 28.5
    assert game.ordinary_edge == pytest.approx(6 / 7)
    assert game.premium_edge == pytest.approx(3 / 7)
    x = qlap(4, [Q(3 if j == 3 else 6, 7) for i, j in combinations(range(4), 2)])
    assert resistances(x) == [Q(2, 3), Q(2, 3), 1, Q(2, 3), 1, 1]
    f = np.array([Q(0), Q(1, 3), Q(1, 3), Q(1)])
    assert f @ x @ f == 1
    assert np.diag(x) @ [1, 1, 1, 16] == 27
    # The adversary uses a star, but the optimal probing graph is complete.
    opt = solve([1, 1, 1, 16])
    assert opt.steps == 1
    assert np.allclose(
        opt.edges * 27, [6 / 7, 6 / 7, 3 / 7, 6 / 7, 3 / 7, 3 / 7], atol=3e-6
    )
    star = np.array([0, 0, 1 / 3, 0, 1 / 3, 1 / 3])
    assert np.allclose(opt.weights, star, atol=3e-6)


def test_cut_to_resistance_and_width_counterexample():
    # Edges in the order 12,13,14,23,24,34.
    path = probes(4, [1, 0, 0, 1, 0, 1])
    assert exact_game(path)["phi"] == 1
    assert min(raw_score(path, 0)) == pytest.approx(1)
    assert min(raw_score(path, 0.5)) > 1 / 3
    assert min(raw_score(path, 1)) == pytest.approx(1 / 3)
    for a in (0.1, 0.01):
        u = probes(4, [1 / a, 0, 0, 1 / (1 - 2 * a), 0, 1 / a])
        assert min(raw_score(u, 1 - 2 * a)) > 1
        assert min(raw_score(u, 1 - a)) == pytest.approx(1)
    island = probes(4, [1, 0, 0, 0, 0, 1])
    assert min(raw_score(island, 1)) == 0
    with pytest.raises(ArithmeticError):
        resistances(qlap(4, [1, 0, 0, 0, 0, 1]))


def test_dense_signals_after_background_elimination():
    # A dense design need not be a Laplacian for the oscillation reduction.
    rng = np.random.default_rng(9602)
    for m in (3, 4):
        u = rng.normal(size=(m + 2, m))
        total = u.sum(1)
        q = u - np.outer(total, total @ u) / (total @ total)
        assert np.allclose(q.sum(1), 0)
        assert np.all((q * q).sum(0) <= (u * u).sum(0))
        inv = np.linalg.pinv(q.T @ q, hermitian=True)
        b = np.eye(m)
        res = max((x - y) @ inv @ (x - y) for x, y in combinations(b, 2))
        assert min(raw_score(q, 1)) == pytest.approx(1 / res, abs=1e-10)


def test_price_start_near_zero_dual_weights():
    # A previous BVLS setting stopped early on three nonbinding pairs.
    c = [1, 1, 1, 5]
    ans = solve(c)
    scale = float(certify(c, ans.edges, ans.weights, ans.witness)["scale"])
    fits = raw_score(probes(4, ans.edges * scale), 1)
    assert len(fits) == 105 and min(fits) == pytest.approx(1)
    assert np.allclose(fits[[80, 82, 83]], 4.0, atol=1e-9, rtol=0)


def test_finite_cap_and_bad_data():
    out = solve([1, 2, 3, 16], max_steps=1)
    assert out.status == "limit" and out.upper > out.lower * 1.000001
    for c in ([2], [1, -1], [0, 1], [1, np.nan], [[2, 3]]):
        with pytest.raises(ValueError):
            solve(c)
    with pytest.raises(ValueError):
        solve([1, 2], start="other")
    with pytest.raises(ValueError):
        premium(3, 2, -0.1)
    with pytest.raises(ValueError):
        probes(3, [1, 0, -1])
    with pytest.raises(ValueError):
        solve([1, 2], max_steps=0)
