"""Enclose the first gain width at which the large-width optimum is exact.

Use a feasible graph from the unmodified spectral algorithm. For its cost B,
lower bound L, and the two highest prices other than the maximum, the trial
half-resistance differs from the exact threshold by at most
sqrt((B-L) * sum_i (1/c_i)) / 4. All endpoints use exact rational arithmetic
on the supplied binary64 prices and spectral output. See the Chinese notes.
"""

from fractions import Fraction as Q
from itertools import combinations
import json
from math import isqrt

import numpy as np

from .range_check import certify, qlap, rationals, reference, require, resistances
from .rangegame import prices, solve


def enclose(c, plan):
    """Rigorous interval, valid also for a nonconverged but certifiable plan."""
    c = prices(c)
    m = len(c)
    proof = certify(c, plan.edges, plan.weights, plan.witness)
    if m == 2:
        return Q(0), Q(0)
    i, j = sorted(np.argsort(c, kind="stable")[-3:-1])
    index = list(combinations(range(m), 2)).index((i, j))
    raw = resistances(qlap(m, rationals(plan.edges)))
    center = raw[index] / (2 * proof["scale"])
    squared = (proof["upper"] - proof["lower"]) * sum(1 / rationals(c)) / 16
    # Integer square root plus one unit rounds the error outwards.
    scale = 10**14
    units = isqrt(int(squared * scale**2))
    radius = Q(units, scale)
    if radius**2 < squared:
        radius += Q(1, scale)
    return max(Q(0), center - radius), min(Q(1, 2), center + radius)


def example():
    """The four distinct prices used in Figure 3, at higher precision."""
    c = np.array([1, 2, 3, 16])
    tol = 1e-13
    plan = solve(c, rtol=tol)
    lo, hi = enclose(c, plan)
    require(Q("0.45702") < lo <= hi < Q("0.45703"), "Width check failed")
    proof = certify(c, plan.edges, plan.weights, plan.witness)
    refs = {}
    for width in ("0.45", "0.46"):
        check = reference(c, float(width))
        check.pop("seconds")
        refs[width] = check
    cost = float(proof["upper"])
    require(refs["0.45"]["value"] < cost - 0.01, "Expected strictly lower cost")
    require(abs(refs["0.46"]["value"] / cost - 1) < 1e-6, "Expected plateau")
    return dict(
        prices=c.tolist(),
        solve_tolerance=tol,
        iterations=plan.steps,
        pair_one_based=[2, 3],
        width_interval=[str(lo), str(hi)],
        cost_interval=[str(proof["lower"]), str(proof["upper"])],
        all_label_references=refs,
    )


if __name__ == "__main__":
    print(json.dumps(example(), indent=2, allow_nan=False))
