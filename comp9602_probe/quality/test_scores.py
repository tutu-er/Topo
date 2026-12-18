"""Check what quality-dependent recalibration can recover after compression."""

import numpy as np
import pytest

from .model import Game, fixed_score_bounds, solve
from .policy import Plan
from .reference import masks
from .scores import fixed_witness, confirm_scores, score_count


@pytest.mark.parametrize(
    "k,n,bad", [(2, 1, 1), (3, 2, 2), (4, 1, 2), (5, 3, 1), (6, 2, 3), (7, 2, 5)]
)
def test_scalar_bound_including_nonsymmetric_inputs(k, n, bad):
    game = Game.with_cap(k, 3, n, bad)
    fixed = Plan.fixed_score(game, sigma=0.4)
    w = masks(game)
    lo, hi = fixed_score_bounds(game)
    a, b = solve(Game(k, n, k, 1 / game.variance())).energy()
    assert 16 * lo <= b and 16 * hi >= a
    np.testing.assert_allclose(
        16 * float(lo), fixed.energy / fixed.sigma**2, rtol=2e-14
    )
    if 2 * bad != k:
        with pytest.raises(ValueError):
            Plan.untagged(game)
    tag = Plan.tagged(solve(game), sigma=fixed.sigma)
    record = confirm_scores(tag, w)
    assert tag.energy <= record["fixed_energy"] + 1e-10
    assert np.any((w == record["witness"]["w"]).all(axis=1))
    rng = np.random.default_rng(k)
    for t in (1, 2, k + 1):
        u = rng.normal(size=(k, t))
        u *= np.sqrt(fixed.energy) / np.linalg.norm(u)
        linear = rng.normal(size=(k + n, t))
        result = fixed_witness(game, u, linear, fixed.sigma)
        full = np.hstack([1 / w, np.ones((len(w), n))])
        np.testing.assert_allclose(
            max(full @ np.sum(linear**2, axis=1)), result["variance_factor"]
        )
        np.testing.assert_allclose(result["universal_lower"], 0.1, atol=1e-13)
        assert result["risk_lower"] >= 0.1 - 2e-13
        for law in result["laws"]:
            s, p = law["support"], law["probabilities"]
            np.testing.assert_allclose(
                p @ s.reshape((len(p), -1)), law["mean"].ravel(), atol=1e-12
            )
            np.testing.assert_allclose(
                np.sum(linear * s[0]), result["shared_score"], atol=1e-12
            )
            err = (s - law["mean"]).reshape((len(p), -1))
            cap = fixed.sigma**2 * np.diag(
                np.repeat(np.r_[1 / result["w"], np.ones(n)], t)
            )
            assert np.linalg.eigvalsh(cap - (err.T * p) @ err).min() >= -1e-11
        zero = fixed_witness(game, u, np.zeros_like(linear), fixed.sigma)
        assert zero["risk_lower"] == 0.5


@pytest.mark.parametrize(
    "k,n,bad,cap,m",
    [
        (2, 1, 1, 3, 2),
        (4, 1, 2, 3, 6),
        (5, 2, 2, 2, 10),
        (6, 3, 3, 3, 15),
        (7, 2, 3, 2, 21),
        (5, 3, 0, 3, 1),
        (4, 1, 4, 2, 1),
        (5, 1, 3, 1, 1),
    ],
)
def test_score_span_and_projected_distance(k, n, bad, cap, m):
    g = Game.with_cap(k, cap, n, bad)
    plan = Plan.tagged(solve(g))
    rules = [plan.decode(w) for w in masks(g)]
    bank = np.stack([r.score.ravel() for r in rules])
    _, s, rows = np.linalg.svd(bank, full_matrices=False)
    assert np.sum(s > 1e-10) == m == score_count(g)
    lost = False
    for rule, w in zip(rules, masks(g), strict=True):
        c = np.repeat(np.r_[1 / w, np.ones(n)], k)
        delta = rule.distance * c * rule.score.ravel()
        for length in (m, m - 1):
            f = rows[:length]
            projected = f @ delta
            dist = projected @ np.linalg.solve((f * c) @ f.T, projected)
            assert dist <= rule.distance**2 + 1e-11
            if length == m:
                np.testing.assert_allclose(dist, rule.distance**2, atol=1e-12, rtol=0)
        if dist < rule.distance**2 - 1e-7:
            lost = True
    assert lost
