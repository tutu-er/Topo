"""Robust design with symmetric amplitude limits, for the COMP9602 examples.

x is cost, i.e. p on an individual slot and twice w on a pair. Fractions
keep a feasible lower bound and a dual upper bound separate from floating
point solver tolerances. The all-pairs benchmark never constructs a cut.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations
from time import perf_counter

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

from .alternatives import cut_program
from .design import Cut, Menu, simplex, worst
from .reference import raw


def complete(m):
    return Menu(m, tuple(range(m)), tuple(combinations(range(m), 2)))


def cost_limits(menu, kw, unit=3):
    """kw includes both directions and the interruptible part of demand."""
    if len(kw) != menu.n or unit <= 0 or min(kw) < 0:
        raise ValueError("Invalid device limits")
    a = [(Q(v) / Q(unit)) ** 2 for v in kw]
    return tuple(
        [a[i] for i in menu.solos] + [2 * min(a[i], a[j]) for i, j in menu.edges]
    )


def feasible(raw_x, cap):
    """Only reduce positive spending. Never stretch a device-limited plan."""
    if len(raw_x) != len(cap) or not all(np.isfinite(float(v)) for v in raw_x):
        raise ValueError("Invalid spending vector")
    x = [max(Q(0), min(Q(v), b)) for v, b in zip(raw_x, cap, strict=True)]
    scale = max(Q(1), sum(x))
    return tuple(v / scale for v in x)


def equal(cap):
    """Raise all unsaturated action costs at the same rate."""
    remaining = Q(1)
    x = [Q(0)] * len(cap)
    for k, j in enumerate(sorted(range(len(cap)), key=cap.__getitem__)):
        x[j] = min(cap[j], remaining / (len(cap) - k))
        remaining -= x[j]
    return tuple(x)


def transfers(menu, cap):
    if menu != complete(menu.n):
        raise ValueError("The uniform transfer result requires all pairs and solos")
    m = menu.n
    w = min(Q(1, m * (m - 1)), min(cap[:m]))
    return (Q(0),) * m + (2 * w,) * len(menu.edges)


def value(menu, x):
    """A global cut priced for any budget, including partially idle plans."""
    x = tuple(map(Q, x))
    if len(x) != menu.size or min(x) < 0 or sum(x) > 1:
        raise ValueError("Invalid budget")
    scale = sum(x)
    if not scale:
        return Q(0), Cut(1, Q(0))
    phi, side = worst(menu, tuple(v / scale for v in x))
    return phi * scale, side


def upper(menu, cap, certificate):
    """An average of feasible comparisons bounds the full optimum above."""
    if sum(weight for side, weight in certificate) != 1 or any(
        weight < 0 or side.b > Q(1, 2) for side, weight in certificate
    ):
        raise ValueError("Invalid probability mixture or shift")
    prices = [Q(0)] * menu.size
    for side, weight in certificate:
        for j, coefficient in enumerate(side.row(menu)):
            prices[j] += weight * coefficient
    # Maximize this linear function by filling the most valuable slots.
    remain = Q(1)
    bound = Q(0)
    for j in sorted(range(menu.size), key=prices.__getitem__, reverse=True):
        take = min(cap[j], remain)
        bound += take * prices[j]
        remain -= take
    return bound


def supports(menu, masks, dual):
    """Read approximate cone duals as suggestions for valid affine supports.

    A multiplier (t,u,v) on (P+d,2p(S),P-d) gives weight t-v on d
    and minimizing shift -u/(t-v) for its quadratic support. Clip and
    reprice. Validity of the resulting bound does not require dual accuracy.
    """
    top, (h, last) = dual
    weights = simplex(top - last)
    proof = []
    for mask, t, u, v, q in zip(masks, top, h, last, weights, strict=True):
        if not q:
            continue
        b = Q(float(np.clip(-u / (t - v), 0, 1))).limit_denominator(10**8)
        mask = int(mask)
        if b > Q(1, 2):
            mask, b = ((1 << menu.n) - 1) ^ mask, 1 - b
        proof.append((Cut(mask, b), q))
    return tuple(proof)


@dataclass
class Solution:
    x: tuple
    lower: Q
    upper: Q
    candidate: tuple
    proof: tuple
    cuts: int
    iterations: int
    seconds: float
    conic_value: float
    status: str


def solve(menu, cap, tol=1.0e-7):
    """A single finite SOCP. Require an independently checked bracket."""
    if not menu.solos or len(cap) != menu.size or min(cap) < 0:
        raise ValueError("Expected nonnegative spending limits and solo columns")
    cap = tuple(map(Q, cap))
    start = perf_counter()
    model, x, masks, cone = cut_program(menu, cap)
    model.solve(
        solver="CLARABEL",
        tol_gap_abs=1e-10,
        tol_gap_rel=1e-10,
        tol_feas=1e-10,
        max_iter=300,
    )
    if model.status not in {cp.OPTIMAL, cp.OPTIMAL_INACCURATE} or not np.isfinite(
        model.value
    ):
        raise ArithmeticError(model.status)
    # Even on an inaccurate status a valid certificate would stand on its
    # own. Always require both the verified bound and the proposal check.
    raw_x = feasible(x.value, cap)
    proof = supports(menu, masks, cone.dual_value)
    ub = upper(menu, cap, proof)
    # Use simple exact representatives in the two regimes with known optima.
    answer = raw_x
    if sum(cap) <= 1:
        answer = tuple(cap)
    elif menu == complete(menu.n) and min(cap[: menu.n]) >= Q(1, menu.n * (menu.n - 1)):
        candidate = transfers(menu, cap)
        if all(a <= b for a, b in zip(candidate, cap, strict=True)):
            answer = candidate
    lb = value(menu, answer)[0]
    approx = value(menu, raw_x)[0]
    if (
        max(lb, approx) > ub
        or ub - min(lb, approx) > tol
        or abs(float(lb) - model.value) > tol
    ):
        raise ArithmeticError(
            f"Check bounds {float(lb):.12f} {float(ub):.12f} proposal {float(approx):.12f}"
        )
    return Solution(
        answer,
        lb,
        ub,
        raw_x,
        proof,
        len(masks),
        model.solver_stats.num_iters,
        perf_counter() - start,
        float(model.value),
        model.status,
    )


def nominal(menu, cap, parameters):
    """A point-fit maximin LP under exactly the same cost and action limits."""
    _, pairs, d, B = raw(menu)
    theta = np.asarray(parameters, float)
    means = theta[:, 0, None] * d + theta[:, 1, None] * B
    D = (means[pairs[:, 0]] - means[pairs[:, 1]]) ** 2
    k = menu.size
    fit = linprog(
        np.r_[np.zeros(k), -1.0],
        np.vstack([np.column_stack((-D, np.ones(len(D)))), np.r_[np.ones(k), 0]]),
        np.r_[np.zeros(len(D)), 1.0],
        bounds=[(0, float(v)) for v in cap] + [(None, None)],
        method="highs-ds",
        options={
            "primal_feasibility_tolerance": 1e-9,
            "dual_feasibility_tolerance": 1e-9,
        },
    )
    if not fit.success:
        raise ArithmeticError(fit.message)
    x = feasible(fit.x[:k], cap)
    return x, float((D @ np.asarray(x, float)).min())


def benchmark(menu, cap):
    """Full minimax dual over engineering boxes, independent of the graph theorem.

    Use a probability per pair and perspective constraints on its squared
    response costs. The support of the capped simplex uses one nonnegative
    budget price and one nonnegative price per action upper bound.
    """
    _, pairs, g, B = raw(menu)
    n, k = len(pairs), menu.size
    prob = cp.Variable(n, nonneg=True)
    offset, r, s = [cp.Variable(n) for _ in range(3)]
    h = cp.Variable((n, k), nonneg=True)
    price = cp.Variable(nonneg=True)
    extra = cp.Variable(k, nonneg=True)
    constraints = [
        cp.sum(prob) == 1,
        offset >= -15 * prob,
        offset <= 15 * prob,
        r >= prob,
        r <= 4 * prob,
        s >= prob,
        s <= 4 * prob,
        cp.sum(h, axis=0) <= price + extra,
    ]
    for j in range(k):
        z = (
            g[j] * offset
            + cp.multiply(B[pairs[:, 0], j], r)
            - cp.multiply(B[pairs[:, 1], j], s)
        )
        constraints.append(
            cp.SOC(prob + h[:, j], cp.vstack([2 * z, prob - h[:, j]]), axis=0)
        )
    ref = cp.Problem(cp.Minimize(price + np.asarray(cap, float) @ extra), constraints)
    ref.solve(
        solver="CLARABEL",
        max_iter=300,
        tol_gap_abs=1e-9,
        tol_gap_rel=1e-9,
        tol_feas=1e-9,
    )
    if ref.status != cp.OPTIMAL or not np.isfinite(ref.value):
        raise ArithmeticError(ref.status)
    return float(ref.value)
