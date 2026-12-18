"""Proof checks for the overlap game, including nonattainment examples."""

from fractions import Fraction as Q
from math import sqrt

import cvxpy as cp
import numpy as np
import pytest

from cutprobe.overlap import (
    TOL,
    Point,
    equal_energy,
    frame,
    overlap,
    point,
    price,
    solve,
    value,
)
from cutprobe.overlap_cases import calendar, orders, score
from cutprobe.overlap_check import certify, check_frame, cones, exact_game


@pytest.mark.parametrize("m", [2, 3, 4, 7, 16, 64])
@pytest.mark.parametrize("rho", [0, Q(1, 100), Q(2, 5), Q(3, 4), Q(99, 100), 1, 2])
def test_primal_dual(m, rho):
    q = Q(rho, m)
    sol = solve(m, q)
    certify(m, q, sol)
    u = frame(m, sol.point)
    check_frame(u, sol.point, q)
    assert len(sol.history) <= 38
    if m <= 4:
        game = exact_game(u)
        assert game["phi"] == game["cut"]
        assert abs(game["phi"] - sol.lower) < Q(1, 10**12)
        assert game["budget"] <= 1
        assert 0 <= game["shift"] <= Q(1, 2)
        assert exact_game(u, floor=0)["phi"] == 0
    if rho >= 1:
        assert np.all(u.sum(1) == 0) and sol.lower == Q(1, m)
    elif not rho:
        assert np.isclose(float(sol.lower), 1 / (m + 2 / sqrt(m - 1)))
        assert u[1, 0] == 0
    else:
        assert q < sol.lower < Q(1, m)
        assert all(u[:2, 0] > 0)
        assert not np.all(u.sum(1) == 0)
        assert price(m - 1, q, sol.t) >= sol.point.z


@pytest.mark.parametrize("m", [2, 3, 4, 8, 64])
def test_exact_equation_and_shape(m):
    n = m - 1
    last = None
    for j in range(1001):
        t = Q(j, 1000)
        if n * t * (1 + t) < 1 or n * t * t >= 1:
            continue
        p = point(n, t)
        q = overlap(n, t)
        assert p.z == value(n, t) == price(n, q, t)
        assert p.c**2 == q * p.y
        assert p.z - p.c == t * (p.y - p.z)
        if last is not None:
            assert last[0] > q and last[1] > p.z
        last = q, p.z
    vals = [float(solve(m, Q(k, 10 * m)).lower) for k in range(12)]
    assert np.diff(vals).min() >= 0
    assert np.diff(vals, 2).max() < 1e-9


@pytest.mark.parametrize("m", [2, 4, 8])
def test_clarabel_and_extreme_q(m):
    for q in (Q(0), Q(1, 2 * m), Q(1, m)):
        sol = solve(m, q)
        assert abs(cones(m, q)["value"] - float(sol.lower)) < 1e-7
    # Last bracket may include an irrational endpoint. Keep the radical.
    for q in [Q(1, 10**50), Q(1, m) - Q(1, 10**50)]:
        sol = solve(m, q)
        certify(m, q, sol)
        assert m * (sol.upper - sol.lower) <= TOL


def test_x_is_an_auxiliary_and_not_always_the_early_norm():
    # Raw x=y=3/5 and a tail with trace 1/5 give a star of weight 1/10.
    p = Point(Q(3, 5), Q(3, 5), 0, Q(3, 40))
    u = frame(4, p, pairs=True)
    z = exact_game(u)["phi"]
    assert float(z) == pytest.approx(0.1)
    raw = u[:, 0] @ u[:, 0] + np.dot(u[:, 1:].sum(1), u[:, 1:].sum(1)) / 3
    assert float(raw + 8 * z / 3) == pytest.approx(16 / 15)
    assert float(z) < solve(4, 0).lower


def test_a_cut_need_not_be_the_worst_pair_for_arbitrary_rows():
    # Equally excited first two players cannot be distinguished.
    u = np.array([[0.0, 0.0, 0.0], [0.25, 0.25, -0.50]])
    exact = exact_game(u)
    assert exact["phi"] == 0 and exact["cut"] == Q(1, 16)
    assert exact["min_edge"] < 0


def test_projection_must_treat_a_tiny_nonzero_net_as_nonzero():
    u = np.array([[0.5, -0.5]])
    assert exact_game(u)["phi"] == Q(1, 4)
    u[0, 0] = np.nextafter(0.5, 0.0)
    assert exact_game(u)["phi"] == 0


@pytest.mark.parametrize("m", [2, 3, 4, 6])
def test_arbitrary_rows_obey_comparison_bound(m):
    rng = np.random.default_rng(238 + m)
    n = m - 1
    for k in range(10):
        u = rng.integers(-4, 5, size=(m + 2, m)) / 64
        u[0, 1:] = 0
        u[3:, 0] = 0
        q = sum(Q(float(x)) ** 2 for x in u[1:3, 0])
        z = exact_game(u)["phi"]
        assert z <= solve(m, q).upper
        for t in (Q(0), Q(1, 5), Q(1, 3)):
            assert z <= price(n, q, t)


def test_without_private_round_the_same_q_is_not_enough():
    for m in (2, 4, 5):
        q = Q(1, 2 * m)
        u = frame(m, Point(q, q, q, q))
        assert not u[0].any() and not u.sum(1).any()
        assert abs(exact_game(u)["phi"] - q) < 1e-12
        assert solve(m, q).lower > q


@pytest.mark.parametrize("m", [2, 3, 4, 5, 16, 64])
def test_best_equal_effort(m):
    n = m - 1
    e = 1 / m
    for q in (0, e / 20, e / 2, 0.9 * e, e, 2 * e):
        p = equal_energy(m, q)
        u = frame(m, p)
        check_frame(u, p, q)
        np.testing.assert_allclose(np.sum(u**2, 0), e, rtol=0, atol=1e-13)
        assert e * (1 - 1 / m) - 1e-14 <= p.z <= float(solve(m, q).upper) + 1e-13
        # At the crossing, the singleton and mean bounds coincide.
        if q <= e:
            assert abs((n * n * e + p.y + 2 * n * sqrt(q * p.y)) / m**2 - p.z) < 1e-14
            assert abs(e - (e + p.y - 2 * sqrt(q * p.y)) / m**2 - p.z) < 1e-14
        if m <= 5:
            assert abs(exact_game(u)["phi"] - p.z) < 1e-13
    # This is the exact budget at which the global optimizer has equal energies.
    t = Q(1, n)
    q = overlap(n, t)
    assert abs(equal_energy(m, q).z - value(n, t)) < 1e-13


def lifted_check(kw, allow_private, equal=False):
    """Independent relaxation over a PSD matrix per round.

    Ignore rank and non-singleton comparisons. Singleton-versus-empty
    at every shift still gives an upper bound on the abstract optimum.
    """
    m = len(kw)
    early, T, _ = calendar(m)
    X = [cp.Variable((m, m), PSD=True) for _ in range(T)]
    G = sum(X)
    z = cp.Variable()
    cons = [cp.trace(G) <= 1]
    if equal:
        cons.append(cp.diag(G) == 1 / m)
    for row, M in enumerate(X):
        for j in range(m):
            active = (
                row == 1
                or (row == 0 and j == early and allow_private)
                or (row > 1 and j != early)
            )
            if active:
                cons.append(M[j, j] <= float((kw[j] / 3) ** 2))
            else:
                cons.append(M[j, :] == 0)
    for j in range(m):
        cons.append(
            cp.bmat([[G[j, j] - z, cp.sum(G[j, :])], [cp.sum(G[:, j]), cp.sum(G)]]) >> 0
        )
    prob = cp.Problem(cp.Maximize(z), cons)
    ans = prob.solve(
        solver="CLARABEL", tol_gap_abs=1e-9, tol_feas=1e-9, tol_gap_rel=1e-9
    )
    assert prob.status == cp.OPTIMAL
    return ans


@pytest.mark.parametrize(
    "kw,val",
    [
        ((1.490255250501366, 2.563103360881592), 0.42774401563),
        (
            (
                0.9955347782228392,
                0.7328915461229625,
                1.330590158811767,
                0.9188606927869354,
            ),
            0.24622010014,
        ),
    ],
)
def test_two_calendars(kw, val):
    m = len(kw)
    caps = tuple(map(Q, kw))
    q = (caps[calendar(m)[0]] / 3) ** 2
    sol = solve(m, q)
    controls = orders(m, q, sol.point)
    scores = {k: score(u, caps) for k, u in controls.items()}
    assert abs(scores["optimum"]["phi"] - val) < 1e-10
    assert all(r["phi"] <= val + 1e-10 for r in scores.values())
    assert scores["balanced"]["phi"] == pytest.approx(float(q))
    assert lifted_check(caps, True) == pytest.approx(val, abs=1e-7)
    assert lifted_check(caps, False) == pytest.approx(float(q), abs=1e-7)
    if m == 4:
        assert lifted_check(caps, True, equal=True) == pytest.approx(
            scores["fair"]["phi"], abs=1e-7
        )
        assert scores["equal"]["phi"] < scores["fair"]["phi"] < val
    else:
        assert 2 * q < Q(1, 2)
        assert "fair" not in controls
    bad = controls["optimum"].copy()
    bad[2, calendar(m)[0]] = 1e-4
    with pytest.raises(ArithmeticError):
        score(bad, caps)


def test_invalid_parameters():
    with pytest.raises(ValueError):
        solve(1, 0)
    with pytest.raises(ValueError):
        solve(2, -1)
    with pytest.raises(ValueError):
        solve(2, 0.1, tol=0)
    with pytest.raises(ValueError):
        point(3, Q(1, 8))
    with pytest.raises(ValueError):
        price(4, 0, Q(1, 2))
