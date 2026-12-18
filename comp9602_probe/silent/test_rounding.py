"""Algebraic tests for the 9/8 bound. The search never needs this rounding."""

from itertools import product
from math import sqrt

import numpy as np
import pytest

from .design import solve
from .proof import enclose
from .reference import refit
from .risk import one_trial


def trial(k, n, b, t, q, j):
    """First q caps >= t. Listen at j of them and keep the small caps."""
    m = k - q
    a = t / (t + b[q:])
    gamma = t - a.sum()
    x = np.r_[np.ones(j), np.zeros(q - j), a]
    x[np.r_[0:j, q:k]] += (gamma - j) / (m + j)
    p = x / t
    assert min(p) >= -1e-14 and sum(p) == pytest.approx(1)
    u = np.maximum(1 - b * p, 0)
    lower = u @ u / (1 / n + p @ p)
    raw = refit(b, n, u[:, None] / np.linalg.norm(u))
    assert raw["value"] ** 2 >= lower - 1e-10
    c = t**2 - gamma**2 + m * (q - 2 * gamma)
    excess = (j - gamma) ** 2 / (j * (q - j) + c)
    assert t**2 / lower <= 1 + excess + 1e-12
    return excess


def test_unequal_ties_and_breakpoints():
    tested = set()
    for q, n, small in product(
        [2, 3, 4, 7], [1, 3, 19], [[], [0.5001], [1.0], [0.7, 0.7], [0.55, 0.75, 1.0]]
    ):
        s = len(small)
        k = q + s
        # Choose the scaled low-cap detector entries first and solve
        # q - 2*gamma = t^2/n, gamma = t - sum(a).
        t = sqrt(n * (n + q + 2 * sum(small))) - n
        gamma = t - sum(small)
        if gamma <= 0:
            continue
        assert 0 < gamma < q / 2
        low = np.array([t * (1 - z) / z for z in small])
        # An active coordinate is also allowed to be exactly at its cap.
        caps = np.r_[t, np.full(q - 1, k + t), low]
        run = solve(caps, n, 1e-10)
        lo, hi, _ = enclose(caps, n, run)
        assert float(lo) - 1e-12 <= t <= float(hi) + 1e-12
        if gamma < 0.5:
            assert s > 0
            candidates = [0, 1]
        else:
            candidates = [int(gamma + 0.5)]
        best, count = min((trial(k, n, caps, t, q, j), j) for j in candidates)
        assert best <= 1 / 8 + 1e-12
        tested.add(count)
    assert {0, 1, 2, 3} <= tested


def test_sharp_family_without_allocating_large_matrices():
    ratios = []
    for n in [1, 10, 10**3, 10**6, 10**9]:
        beta = sqrt(n / (n + 3))
        t = 3 * beta / (1 + beta)
        _, gap = one_trial(3, n)
        ratios.append((t / gap) ** 2)
    assert all(x < y for x, y in zip(ratios, ratios[1:]))
    assert 0 < 9 / 8 - ratios[-1] < 1e-9
