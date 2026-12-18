"""Check the reduced game against dense arithmetic, including unbalanced masks."""

from fractions import Fraction as Q
from itertools import combinations
from math import ceil, log2

import numpy as np
import pytest

from .model import Game, evaluate, solve, uniform_bounds, required
from .policy import Plan, probes


def dense(x, w, n):
    k = len(x)
    a = np.diag(w) - np.outer(w, w) / (n + sum(w))
    b = a.sum(axis=1) * x.sum(axis=1)
    d = np.linalg.lstsq(a * x, b, rcond=None)[0]
    r = np.ones((k, k)) - np.diag(d)
    m = r @ a @ r
    return np.sum(x * m), m, d


def weights(g):
    for low in combinations(range(g.k), g.bad):
        w = np.ones(g.k)
        w[list(low)] = float(g.eta)
        yield w


@pytest.mark.parametrize(
    "k,n,bad,eta",
    [
        (2, 1, 1, "1/9"),
        (4, 1, 2, "1/4"),
        (3, 2, 1, "0.7"),
        (5, 4, 3, "1/64"),
        (6, 2, 4, "1/1000"),
        (7, 1, 0, "1/4"),
        (4, 3, 4, "0.1"),
        (5, 1, 2, "1"),
    ],
)
def test_dual_mix_over_every_mask(k, n, bad, eta):
    game = Game(k, n, bad, eta)
    ans = solve(game)
    assert ans.steps <= ceil(log2(k * k * 1e12))
    assert ans.last.gap <= Q(1, 10**12)
    assert game.single()[0] <= ans.last.upper
    for i, bracket in enumerate(ans.trace):
        assert bracket.left.slope >= 0 >= bracket.right.slope
        assert bracket.gap <= Q(k * k, 2**i)
        assert bracket.lower <= ans.last.lower and bracket.upper >= ans.last.upper
        if i not in (0, ans.steps // 2, ans.steps):
            continue
        both = []
        for p in [bracket.left, bracket.right]:
            u = probes(k, float(p.share))
            x = u @ u.T
            np.testing.assert_allclose(
                x, (np.eye(k) * (1 - float(p.rho)) + float(p.rho)) / k, atol=2e-14
            )
            mats = []
            for w in weights(game):
                f, m, d = dense(x, w, n)
                np.testing.assert_allclose(f, float(p.gain), atol=2e-13, rtol=0)
                expect = np.array(
                    [
                        float(p.high if i == 1 and p.high is not None else p.low)
                        for i in w
                    ]
                )
                np.testing.assert_allclose(d, expect, atol=1e-10, rtol=0)
                mats.append(m)
            mix = np.mean(mats, axis=0)
            expected = float(p.c) * np.eye(k) + float((p.a - p.c) / k)
            np.testing.assert_allclose(mix, expected, atol=1e-10, rtol=0)
            both.append(mix)
        t = float(bracket.mix)
        np.testing.assert_allclose(
            t * both[0] + (1 - t) * both[1],
            np.eye(k) * float(bracket.upper),
            atol=2e-10,
            rtol=0,
        )


@pytest.mark.parametrize("k,n,bad", [(2, 1, 1), (4, 1, 2), (5, 4, 2), (7, 2, 6)])
def test_strict_rank_via_swapped_stationarity(k, n, bad):
    g = Game(k, n, bad, Q(1, 9))
    p = solve(g).last.best
    assert 0 < p.rho < 1 and 0 < p.low < p.high < k
    total = n + k - bad + bad * g.eta
    assert total * (p.high - p.low) == (1 - p.rho) * (p.high - g.eta * p.low)
    # Independently solve the full overdetermined system for a symmetric X.
    idx = np.triu_indices(k)
    basis = []
    for i, j in zip(*idx, strict=True):
        b = np.zeros((k, k))
        b[i, j] = b[j, i] = 1
        basis.append(b)
    eqs = []
    for w in weights(g):
        a = np.diag(w) - np.outer(w, w) / (n + w.sum())
        d = np.where(w == 1, float(p.high), float(p.low))
        eqs.extend(np.array([np.diag(a @ (1 - np.diag(d)) @ b) for b in basis]).T)
    eqs.append([np.trace(b) for b in basis])
    col, _, rank, _ = np.linalg.lstsq(eqs, np.eye(len(eqs))[-1], rcond=None)
    assert rank == len(basis)
    np.testing.assert_allclose(
        col, ((1 - float(p.rho)) * np.eye(k) + float(p.rho))[idx] / k, atol=1e-12
    )


@pytest.mark.parametrize(
    "k,n,c", [(2, 1, 3), (4, 1, 3), (8, 4, 2), (6, 3, 1), (12, 1, 32)]
)
def test_blind_closed_form_and_interior_precision(k, n, c):
    g = Game.with_cap(k, c, n)
    lo, hi = uniform_bounds(g)
    a, b = solve(g.pooled()).energy()
    assert a <= 16 * hi and 16 * lo <= b
    sol = solve(g)
    assert sol.last.upper * hi >= 1
    tagged = Plan.tagged(sol, alpha=0.15, sigma=0.35)
    blind = Plan.untagged(g, alpha=0.15, sigma=0.35)
    rng = np.random.default_rng(22)
    for _ in range(8):
        x = rng.uniform(size=k)
        x *= min(1, g.bad / x.sum())
        w = 1 - (1 - float(g.eta)) * x
        for test in [tagged.decode(w), blind.decode()]:
            v = test.score
            np.testing.assert_allclose(v.sum(axis=0), 0, atol=1e-12)
            np.testing.assert_allclose(np.diag(v[:k] @ test.probe.T), 0, atol=1e-12)
            assert np.sum(v**2 / np.r_[w, np.ones(n)][:, None]) <= 1 + 2e-12
            assert test.distance**2 >= float(required(0.15)) * 0.35**2 - 1e-11
            expected = np.sum(v[:k] @ test.probe.T)
            np.testing.assert_allclose(expected, test.distance, atol=1e-12)
            u = test.probe
            # The true common shift and arbitrary local differences cancel.
            raw = np.outer(np.ones(k + n), rng.normal(size=k))
            raw[:k] += rng.normal(size=k)[:, None] * u
            np.testing.assert_allclose(
                test.probability(raw), test.probability(np.zeros_like(raw)), atol=2e-12
            )
        np.testing.assert_array_equal(tagged.inputs, tagged.decode(w).probe)


@pytest.mark.parametrize(
    "game", [Game.with_cap(2, 3), Game.with_cap(4, 3), Game.with_cap(7, 4, n=3, bad=5)]
)
def test_single_witness_for_any_signed_vector(game):
    k, n = game.k, game.n
    maxval, p = game.single()
    rng = np.random.default_rng(90)
    candidates = [
        np.r_[np.ones(p), np.zeros(k - p)],
        np.arange(k, dtype=float) - 1,
        np.ones(k),
        *rng.normal(size=(30, k)),
    ]
    for index, u in enumerate(candidates):
        u = u[np.argsort(-np.abs(u))]
        u = u / np.linalg.norm(u)
        w = np.r_[np.ones(k - game.bad), np.full(game.bad, float(game.eta))]
        scale = u.sum() / np.abs(u).sum()
        alpha = -np.diff(np.r_[np.abs(u), 0])
        bias = 0
        local = np.zeros(k)
        for j, a in enumerate(alpha, 1):
            mass = w[j:].sum()
            v = j * mass / (n + mass)
            bias += scale * a * v
            local[:j] += scale * a * (j - v)
        d = np.divide(local, u, out=np.zeros_like(local), where=u != 0)
        assert max(abs(d)) <= k + 1e-12
        f = n * bias**2 + w @ ((u.sum() - bias - d * u) ** 2)
        assert f <= float(maxval) + 1e-12
        if index == 0:
            np.testing.assert_allclose(f, float(maxval), atol=1e-12)


def test_six_hand_calculation_and_degeneracies():
    g = Game.with_cap(2, 3)
    assert g.single() == (Q(1, 10), 1)
    e = evaluate(g, 0)
    assert (e.high, e.low) == (Q(9, 10), Q(1, 2))
    assert e.gain == Q(3, 10)  # half of .5 + .1
    assert evaluate(g, 1).gain == 0
    assert Game.with_cap(4, 3).single() == (Q(11, 20), 1)
    assert solve(Game.with_cap(10**6, 3), tol=Q(1, 100)).last.gap <= Q(1, 100)
    for fn in [
        lambda: Game(1, 1, 0, 1),
        lambda: Game(3, 0, 1, 1),
        lambda: Game.with_cap(3, 3),
        lambda: Game.with_cap(2, 0),
        lambda: Game.with_cap(4, 2, bad=1).pooled(),
        lambda: solve(g, tol=0),
        lambda: required(0.5),
        lambda: Plan.untagged(g).decode([1, 1]),
        lambda: Plan.tagged(solve(g)).decode([0.1, 1]),
        lambda: Plan.tagged(solve(g)).decode([0.2, 0.2]),
    ]:
        with pytest.raises(ValueError):
            fn()
