"""Cheapest linear measurements of a subset with uncertain positive weights.

Only NumPy is needed.  A design is returned as one unit of cost split over
the complete graph, in np.triu_indices(m, 1) order. Scale its edge weights
by the reported upper bound for a squared separation of at least one.
Floating estimates are checked separately in range_check.py.
"""

from dataclasses import dataclass
from math import sqrt

import numpy as np


@dataclass(frozen=True)
class Plan:
    lower: float
    upper: float
    edges: np.ndarray
    weights: np.ndarray
    witness: np.ndarray
    steps: int
    status: str


@dataclass(frozen=True)
class Premium:
    switch: float
    equal_cost: float
    cost: float
    ordinary_edge: float
    premium_edge: float
    level: float


def prices(c):
    c = np.asarray(c, dtype=float)
    if c.ndim != 1 or len(c) < 2 or not (np.isfinite(c) & (c > 0)).all():
        raise ValueError("At least two finite positive prices are required")
    return c


def uniform_test(c):
    """For width >= 1, return the sum of the cheapest two minus the mean."""
    c = prices(c)
    return float(np.sort(c)[:2].sum() - c.mean())


def premium(m, p, width):
    """Exact frontier (evaluated in floats) for (1,...,1,p), any width."""
    if (
        not isinstance(m, (int, np.integer))
        or m < 2
        or not np.isfinite([p, width]).all()
        or p < 1
        or width < 0
    ):
        raise ValueError("Need m >= 2, p >= 1 and width >= 0")
    n = m - 1
    u = min(width, 0.5)
    level = n / (n - 1 + sqrt(1 + n * p))
    value = 1 + (n - 1) * (u**2 + (1 - u) ** 2)
    equal = n * (n + p) / value
    if n == 1 or u <= level:
        return Premium(level, equal, equal, 1 / value, 1 / value, u)
    h = 1 / (n - (n - 1) * level)
    return Premium(level, equal, n / level**2, h * (1 - level) / level, h, level)


def probes(m, edges):
    """Each row contrasts one pair. Zero weights are allowed."""
    i, j = np.triu_indices(m, 1)
    g = np.asarray(edges, dtype=float)
    if g.shape != i.shape or not (np.isfinite(g) & (g >= 0)).all():
        raise ValueError("Expected one nonnegative conductance per pair")
    rows = np.zeros((len(g), m))
    rows[np.arange(len(g)), i] = np.sqrt(g)
    rows[np.arange(len(g)), j] = -np.sqrt(g)
    return rows


def solve(c, *, rtol=1e-6, max_steps=100_000, start="price", record=None):
    """Multiplicative updates for the wide game. One eigensolve per step.

    The best one-step upper bound competes with a harmonic-mean bound
    for the running average. No assumed monotonicity of the iterates.
    The optional record callback receives scalar diagnostics only.
    """
    c = prices(c)
    if not (
        np.isfinite(rtol) and rtol > 0 and isinstance(max_steps, int) and max_steps > 0
    ):
        raise ValueError("Tolerance and iteration cap must be positive")
    m = len(c)
    i, j = np.triu_indices(m, 1)
    root = np.sqrt(c)
    if start == "price":
        # At the equal energy optimum, C projected off 1 is a Laplacian.
        # Read off its edge weights, retaining a positive floor for the proof.
        w = np.maximum(c[i] + c[j] - c.mean(), rtol * c.mean())
        w /= w.sum()
    elif start == "uniform":
        w = np.full(len(i), 1 / len(i))
    else:
        raise ValueError("start must be 'price' or 'uniform'")
    mean, inv = np.zeros_like(w), np.zeros_like(w)
    lower, upper = 0.0, np.inf
    for k in range(1, max_steps + 1):
        # M = C^(1/2) L(w) C^(1/2). Its only null mode is C^(-1/2) 1.
        lap = np.zeros((m, m))
        lap[i, j] = lap[j, i] = -w
        np.fill_diagonal(lap, -lap.sum(axis=1))
        eig, v = np.linalg.eigh(root[:, None] * lap * root)
        if eig[1] <= 0:
            raise ArithmeticError("Singular contrast space")
        d, v = np.sqrt(eig[1:]), v[:, 1:]
        s = d.sum()
        f = v / root[:, None]
        g = -((f * d) @ f.T)[i, j] / s
        f = v * root[:, None]
        b = (f / d) @ f.T
        r = s * (b[i, i] + b[j, j] - 2 * b[i, j])
        low, high = s**2, r.max()
        if not (np.isfinite(low + high) and g.min() > 0 and r.min() > 0):
            raise ArithmeticError("Lost a positive cost or edge in floating point")

        if low > lower:
            lower, dual, witness = low, w.copy(), b
        if high < upper:
            upper, best = high, g
        mean += (g - mean) / k
        inv += 1 / r
        average_bound = k / inv.min()
        if average_bound < upper:
            upper, best = average_bound, mean.copy()
        if record is not None:
            record(k, low, high, average_bound, lower, upper)
        if upper <= (1 + rtol) * lower:
            return Plan(lower, upper, best, dual, witness, k, "tolerance")
        if k < max_steps:
            w *= r / low
            w /= w.sum()
            if not (w > 0).all():
                raise ArithmeticError("A positive pair weight underflowed")
    return Plan(lower, upper, best, dual, witness, k, "limit")
