"""Rational certificates for the score benchmarks, the final design and controls.

Only the heuristic search in design.py uses floating-point linear algebra.
This checker reads every binary64 number as the exact fraction it represents.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations
from numbers import Integral

import numpy as np

from .design import costs, full, prefix, solve


def require(test, issue):
    if not test:
        raise ArithmeticError(issue)


def qarray(a):
    return np.vectorize(Q, otypes=[object])(np.asarray(a).astype(object))


def inverse(a):
    """Symmetric positive definite check and inverse by exact elimination."""
    n = len(a)
    require(a.shape == (n, n) and np.array_equal(a, a.T), "Expected symmetry")
    aug = np.column_stack((a, np.eye(n, dtype=int).astype(object)))
    for j in range(n):
        require(aug[j, j] > 0, "Nonpositive pivot")
        aug[j] = aug[j] / aug[j, j]
        for i in range(n):
            if i != j:
                aug[i] -= aug[i, j] * aug[j]
    return aug[:, n:]


def charges(c, gram):
    """Return feasible charges by scaling the trial to unit separation."""
    g = qarray(gram)
    m = len(c)
    require(g.shape == (m - 1, m - 1), "Wrong Gram dimension")
    inv = np.full((m, m), Q(0), dtype=object)
    inv[:-1, :-1] = inverse(g)
    scale = max(
        inv[i, i] + inv[j, j] - 2 * inv[i, j] for i, j in combinations(range(m), 2)
    )
    return c * full(g).diagonal() * scale, scale


def support(p, rule):
    """Gauge of the nonnegative dual price set."""
    if isinstance(rule, Integral):
        return max(max(p), sum(p) / rule)
    # Decompose a sorted price into weighted indicators of nested sets.
    v = sorted(p, reverse=True)
    return sum(b * (a - d) for b, a, d in zip(rule, v, v[1:] + [0], strict=True))


def dual_cost(c, rule, plan):
    p, w, a = map(qarray, (plan.price, plan.pairs, plan.witness))
    m = len(c)
    require(p.shape == (m,) and min(p) > 0, "Expected positive prices")
    require(a.shape == (m - 1, m - 1) and min(w) >= 0, "Invalid witnesses")
    if not isinstance(rule, Integral):
        gaps = np.diff([Q(0), *rule])
        require(
            len(rule) == m
            and gaps[0] > 0
            and min(gaps) >= 0
            and max(np.diff(gaps)) <= 0,
            "Invalid concave envelope",
        )
    q = c * p / support(p, rule)
    C = np.diag(q[:-1]) + q[-1]
    total = Q(0)
    used = np.full_like(C, Q(0))
    vectors = np.eye(m, dtype=int)[:, :-1].astype(object)
    for (i, j), weight in zip(combinations(range(m), 2), w, strict=True):
        b = vectors[i] - vectors[j]
        v = a @ b
        used += weight * np.outer(v, v)
        total += weight * (b @ v) ** 2
    # used <= (1+slack) C by two induced infinity norm bounds.
    slack = max(abs(used - C).sum(axis=1)) * max(abs(inverse(C)).sum(axis=1))
    return total / (1 + slack), slack


@dataclass
class Certificate:
    plan: object
    charge: np.ndarray
    scale: Q
    slack: Q
    lower: Q
    upper: Q

    @property
    def gap(self):
        return self.upper / self.lower - 1


def certify(c, plan, rule, lower_budgets=None):
    """The lower bound uses upper budgets and conversely for the upper."""
    c = qarray(costs(c))
    d, scale = charges(c, plan.gram)
    lower, slack = dual_cost(c, rule, plan)
    sums = prefix(d)
    if isinstance(rule, Integral):
        require(1 <= rule <= len(c), "Invalid rank")
        upper = sums[rule - 1]
    else:
        budgets = rule if lower_budgets is None else lower_budgets
        require(
            all(0 < lo <= hi for lo, hi in zip(budgets, rule, strict=True)),
            "Invalid budget intervals",
        )
        upper = max(sums / budgets)
    require(0 < lower <= upper, "Inconsistent primal and dual certificates")
    return Certificate(plan, d, scale, slack, lower, upper)


def endpoints(b):
    """Only ranks one and m, encoded by a concave envelope."""
    return np.array([min(k * b[0], b[-1]) for k in range(1, len(b) + 1)])


@dataclass
class Game:
    c: np.ndarray
    ranks: list
    low: np.ndarray
    high: np.ndarray
    joint: Certificate
    ends: Certificate


def game(c, *, tol=1e-8, limit=50000, trace=None):
    """Solve the m benchmarks, the simultaneous game and an endpoint control."""
    c = costs(c)

    def run(label, rule, lower=None):
        def record(step, lo, hi):
            if trace is not None:
                trace(label, step, lo, hi)

        arg = rule if isinstance(rule, Integral) else np.asarray(rule, dtype=float)
        ans = solve(c, arg, tol=tol, limit=limit, record=record)
        require(ans.status == "tolerance", f"{label} hit the iteration limit")
        return certify(c, ans, rule, lower)

    ranks = [run(f"k{k}", k) for k in range(1, len(c) + 1)]
    low = np.array([rec.lower for rec in ranks])
    # The pointwise minimum of concave feasible prefix curves is concave.
    high = np.min([prefix(rec.charge) for rec in ranks], axis=0)
    require((low <= high).all(), "Crossed calibration intervals")
    joint = run("joint", high, low)
    ends = run("ends", endpoints(high), endpoints(low))
    return Game(qarray(c), ranks, low, high, joint, ends)
