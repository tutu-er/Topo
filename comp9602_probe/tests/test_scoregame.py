"""Run with python -m pytest -q tests/test_scoregame.py."""

from fractions import Fraction as Q
from itertools import combinations

import numpy as np
import pytest

from cutprobe.range_check import raw_score
from scoregame.controls import comparisons, diagonal, leaves
from scoregame.design import (
    evaluate,
    full,
    geometric,
    price_step,
    probes,
    response,
    score,
    solve,
)
from scoregame.proof import certify, charges, game, inverse, qarray, support
from scoregame.reference import boxes, single


@pytest.mark.parametrize("c", [[1], [0, 1], [1, -2], [np.inf, 1], [[1, 1]]])
def test_prices(c):
    with pytest.raises(ValueError):
        solve(c, 1)


@pytest.mark.parametrize(
    "rule", [0, 4, True, 1.5, [1], [1, 2, 4], [1, 2, 1], [0, 0, 0]]
)
def test_rule(rule):
    with pytest.raises(ValueError):
        solve([1, 2, 3], rule)


@pytest.mark.parametrize("m", [2, 3, 4, 5, 10, 30])
def test_weighted_log_maximizer(m):
    rng = np.random.default_rng(m)
    for _ in range(8):
        z = rng.lognormal(0, 3, m)
        z /= z.sum()
        rules = [
            1,
            (m + 1) // 2,
            m,
            np.cumsum(np.sort(rng.uniform(size=m))[::-1]),
            np.ones(m),
            np.minimum(np.arange(1, m + 1), m / 2),
        ]
        for rule in rules:
            p = price_step(z, rule)
            assert min(p) > 0 and np.isclose(support(p, rule), 1)
            # Necessary and sufficient first-order condition on the full set.
            assert abs(score(z / p, rule) - 1) < 5e-13


def test_averaging():
    rng = np.random.default_rng(3)
    x, y = (rng.standard_normal((4, 4)) for _ in range(2))
    a, b = x.T @ x + np.eye(4), y.T @ y + np.eye(4)
    t = 0.38
    g = geometric(a, b, t)
    np.testing.assert_allclose(
        np.linalg.inv(g), geometric(np.linalg.inv(a), np.linalg.inv(b), t), atol=3e-14
    )
    for u in rng.standard_normal((20, 4)):
        assert u @ g @ u <= (u @ a @ u) ** (1 - t) * (u @ b @ u) ** t + 1e-12


@pytest.mark.parametrize("m", [2, 3, 4, 9])
def test_response_and_original_contrasts(m):
    rng = np.random.default_rng(9)
    ij = np.triu_indices(m, 1)
    q = rng.random(m) + 0.4
    w = rng.dirichlet(np.ones(len(ij[0])))
    y, z, s = response(q, w, ij)
    f = np.vstack((np.eye(m - 1), -np.ones(m - 1)))
    b = (np.eye(m)[ij[0]] - np.eye(m)[ij[1]])[:, :-1]
    np.testing.assert_allclose(
        y @ f.T @ np.diag(q) @ f @ y, b.T @ np.diag(w) @ b, atol=2e-14
    )
    d, r = evaluate(y, z, q, ij)
    np.testing.assert_allclose([sum(d), w @ r], [s, s])
    x = full(y)
    np.testing.assert_allclose(probes(y).T @ probes(y), x, atol=1e-14)
    np.testing.assert_allclose(
        r, [v @ np.linalg.pinv(x) @ v for v in (np.eye(m)[ij[0]] - np.eye(m)[ij[1]])]
    )
    if m <= 4:
        assert abs(min(raw_score(probes(y), 1.0)) * max(r) - 1) < 1e-10


def test_ramp_and_labels():
    u = np.diff(np.eye(4), axis=0)
    assert len(raw_score(u, 1)) == 105
    assert np.isclose(min(raw_score(u, 0)), 1)
    assert np.isclose(min(raw_score(u, 1)), 1 / 3)
    assert np.isclose(min(raw_score(u, 2)), 1 / 3)


@pytest.mark.parametrize("c", [[1, 4], [2, 2, 1], [6, 5, 1, 1], [1, 1, 1, 1]])
def test_robust_references(c):
    c = np.asarray(c, float)
    g = game(c)
    records = boxes(c)
    for k, ref in enumerate(g.ranks, 1):
        assert abs(records[f"k{k}"]["value"] / float(ref.upper) - 1) < 1e-6
    for key, r in [("joint", g.joint), ("ends", g.ends)]:
        assert r.gap < Q(1, 10**6)
        assert abs(records[key]["value"] / float(r.upper) - 1) < 1e-6
    assert abs(single(c)["value"] / float(g.joint.upper) - 1) < 1e-6
    comp = comparisons(g)
    if len(c) == 4 and c[0] == 6:
        assert g.ends.upper < g.joint.lower
        assert comp["ends"]["lo"] > Q("1.088") > g.joint.upper
        assert comp["tuned"]["lo"] > Q("1.124")
        assert g.joint.lower > Q("1.06018") and g.joint.upper < Q("1.06019")
    else:
        assert g.joint.lower <= 1 <= g.joint.upper


def test_iteration_bound_and_scaling():
    c = np.array([2.0, 6, 3.0, 5])
    w = np.array([1, 1.8, 2.5, 3])
    trace = []
    sol = solve(c, w, record=lambda *t: trace.append(t))
    scaled = solve(c * 9, w * 9)
    assert sol.status == "tolerance" and len(trace) == sol.steps
    assert np.isclose(sol.upper, scaled.upper)
    np.testing.assert_allclose(sol.gram, scaled.gram, atol=1e-9)
    for t, lo, u in trace:
        assert (u / lo) <= (4 * 4 * 6) ** (1 / t) + 1e-13
    assert min(np.diff([lo for _, lo, _ in trace])) >= 0
    assert max(np.diff([u for _, _, u in trace])) <= 0


def test_nonconvergence_and_invalid_witness():
    a = solve([1, 1, 5, 6], 1, limit=1)
    assert a.status == "limit"
    assert certify([1, 1, 5, 6], a, 1).gap > Q("0.01")
    with pytest.raises(ArithmeticError):
        game([1, 1, 5, 6], limit=1)
    a.pairs[0] = -1
    with pytest.raises(ArithmeticError):
        certify([1, 1, 5, 6], a, 1)
    with pytest.raises(ArithmeticError):
        inverse(qarray([[1, 2], [2, 3]]))


@pytest.mark.parametrize("m", [2, 3, 4, 8])
def test_two_price_theorem(m):
    # Exercise both threshold branches and exact equalities in the layer proof.
    rng = np.random.default_rng(7)
    ratio = Q(3 * (m - 1), 2 * m - 1)
    for r in [Q(1, 2), Q(3, 4), Q(1)]:
        for k in range(1, m + 1):
            if k == 1 and r > Q(1, 2):
                continue
            bound = Q(2 * (m - 1), m) if k == m else Q(2 * k, k + 1)
            lower = bound * (1 + (k - 1) * r)
            paid = (1 + r) * (k - (r + k - 1) / (m - 1 + r))
            assert paid <= ratio * lower
    for c in [np.ones(m), np.arange(1, m + 1), rng.lognormal(size=m)]:
        x, d = diagonal(c)
        assert max(abs(x.sum(axis=1))) == 0
        assert min(x.diagonal()) >= 1
        ranks = np.argsort(-c)
        assert all(d[i] >= d[j] for i, j in combinations(ranks, 2))
        if m > 2:
            assert x[ranks[1], ranks[1]] == leaves(m - 1, x[ranks[0], ranks[0]])
        _, scale = charges(qarray(c), x[:-1, :-1])
        assert scale == 1


def test_permutation_equivariance():
    c = np.array([1.0, 2.0, 3.0, 6.0])
    perm = np.array([2, 0, 3, 1])
    a = solve(c, 2)
    b = solve(c[perm], 2)
    np.testing.assert_allclose(full(a.gram)[perm][:, perm], full(b.gram), atol=1e-9)


def test_published_tables_and_exact_certificates():
    from scoregame.study import HERE, verify_tables

    records, rows = verify_tables(HERE / "results")
    assert len(records) == 3 and len(rows["summary"]) == 16
    assert max(r["gap"] for r in rows["summary"]) < 2e-8
    assert max(r["error"] for r in rows["summary"]) < 5e-8


def test_target_exit_is_distinct_from_convergence():
    out = solve([1, 1, 5, 6], 3, target=lambda lo, hi: lo > 0)
    assert out.steps == 1 and out.status == "target"
    assert out.upper / out.lower > 1 + 1e-8


def test_screening_bound_includes_every_optimizer():
    from scoregame.screen import screen, exceeds
    from scoregame.study import inputs, verify_tables, HERE

    records, _ = verify_tables(HERE / "results")
    assert not exceeds(Q(9), Q(1), Q(4))
    assert exceeds(Q(10), Q(1), Q(4))
    for name, c in inputs():
        answer, used, flags, radius2 = screen(c)
        low, high = map(Q, records[name]["cert"]["joint"]["interval"])
        assert max(answer.lower, low) <= min(answer.upper, high)
        assert radius2 >= 0 and answer.gap < Q(1, 10**7)
        if name == "homes10":
            assert flags == {2: "slack", 3: "slack"}
            assert answer is used["ends"] and all(
                used[f"probe{k}"].plan.status == "target" for k in (2, 3)
            )
            assert used["probe3"].gap > Q("0.01")
        if name == "stress":
            assert flags == {2: "violated", 3: "slack"}
            assert answer is used["joint"] and answer.lower > used["ends"].upper


def test_matching_endpoint_values_do_not_imply_strict_slack():
    from scoregame.screen import screen

    ans, used, flags, _ = screen([1, 1, 1, 1], use_equal=False)
    assert ans is used["joint"] and ans.lower <= 1 <= ans.upper
    assert flags == {2: "undecided", 3: "undecided"}


def test_second_moment_strengthens_price_bound():
    c = np.array([2.0, 1.0, 2.0, 4.0])
    ij = np.triu_indices(4, 1)
    y, z, s = response(c, np.ones(6) / 6, ij)
    _, r = evaluate(y, z, c, ij)
    a = solve(c, 4, limit=1)
    assert a.lower > s * s
    assert np.isclose(a.lower, r @ r / 6, atol=1e-12)
    assert abs(float(certify(c, a, 4).lower) - a.lower) < 1e-12


def test_recheck_shortcut_without_solver():
    from scoregame.study import HERE
    from scoregame.screen import verify_screen

    data = verify_screen(HERE / "results" / "screen.json")
    assert data["homes6"]["steps"] == 0
    assert data["homes10"]["steps"] == 241
    assert data["stress"]["steps"] == 734


@pytest.mark.parametrize(
    "prices,all_scores,total",
    [
        ([4, 1], True, True),
        ([9, 2, 9, 9], True, True),
        ([1, 1, 3, 3], False, True),  # exact threshold for total cost
        ([1, 1, 3, 3.000000000000001], False, False),
        ([1, 1, 5, 6], False, False),
    ],
)
def test_price_tests_and_laplacian_stationarity(prices, all_scores, total):
    from scoregame.screen import equal_tests, screen, signals

    assert equal_tests(prices) == (all_scores, total)
    m = len(prices)
    base = 2 * (qarray(np.eye(m)) - Q(1, m))
    h = base @ np.diag(qarray(prices)) @ base
    assert (max(h[np.triu_indices(m, 1)]) <= 0) == total
    if all_scores:
        ans, used, flags, radius = screen(prices)
        assert not used and not flags and not radius
        assert ans.upper == ans.lower == 1
        u = signals(ans)
        np.testing.assert_allclose(u.T @ u, base.astype(float), atol=1e-14)
        assert abs(min(raw_score(u, 1.0)) - 1) < 1e-10


def test_price_rule_saves_only_the_total_calibration():
    from scoregame.screen import screen, signals
    from scoregame.study import inputs

    c = dict(inputs())["homes10"]
    fast, used, flags, _ = screen(c)
    basic, other, checks, _ = screen(c, use_equal=False)
    assert flags == checks == {2: "slack", 3: "slack"}
    assert max(fast.lower, basic.lower) <= min(fast.upper, basic.upper)
    assert "k4" not in used and other["k4"].plan.steps == 164
    assert sum(x.plan.steps for x in used.values()) == 241
    assert sum(x.plan.steps for x in other.values()) == 405
    assert abs(min(raw_score(signals(fast), 1.0)) - 1) < 1e-10
