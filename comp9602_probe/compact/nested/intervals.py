"""Optional exact SDP for a few narrow positive-gain intervals. No trial cap."""

import csv
from itertools import product
from pathlib import Path

import cvxpy as cp
import numpy as np

from cases import benchmark
from checks import pair_distance

OUT = Path(__file__).parent / "results"


def boxes(width):
    """Shared difference boxes. All private differences are free."""
    w = np.asarray(width, float)
    if w.ndim != 1 or not np.isfinite(w).all() or np.any(w < 0):
        raise ValueError("Nonnegative widths required")
    narrow = np.flatnonzero(w < 1)
    # Without a narrow toggle, one wide line changes by one. Other wide
    # coordinates can be free, since we may rescale at the largest one.
    for j in np.flatnonzero(w >= 1):
        lo, hi = np.full_like(w, -np.inf), np.full_like(w, np.inf)
        lo[narrow], hi[narrow] = -w[narrow], w[narrow]
        lo[j] = hi[j] = 1
        yield lo, hi
    # Otherwise orient the first nonzero narrow toggle positively. A wide
    # coordinate ranges from -(1+w) to 1+w without gaps.
    for code in product((-1, 0, 1), repeat=len(narrow)):
        if code <= (0,) * len(narrow):
            continue
        s = np.array(code)
        lo, hi = -1 - w, 1 + w
        lo[narrow] = np.where(s > 0, 1, s - w[narrow])
        hi[narrow] = np.where(s < 0, -1, s + w[narrow])
        yield lo, hi


def mixed(net, width):
    """Return a unit-spend plan and numerical cost lower bound."""
    if len(width) != net.m:
        raise ValueError("Supply one width per line")
    X = cp.Variable((net.k, net.k), symmetric=True)
    F = cp.multiply(net.M, net.B.T @ X @ net.B)
    tests = []
    for lo, hi in boxes(width):
        i = np.isfinite(hi)
        c, r = (lo[i] + hi[i]) / 2, (hi[i] - lo[i]) / 2
        y = cp.Variable(len(c))
        g = net.E[:, i] @ y[:, None]
        cone = cp.bmat([[F, g], [g.T, np.ones((1, 1))]]) >> 0
        side = c @ y - r @ cp.abs(y) >= 1
        tests.append((lo, hi, cone, side))
    problem = cp.Problem(cp.Minimize(cp.trace(X)), [X >> 0] + [v for t in tests for v in t[-2:]])
    problem.solve(
        solver="CLARABEL",
        max_threads=1,
        tol_gap_abs=1e-9,
        tol_gap_rel=1e-9,
        tol_feas=1e-9,
        max_iter=250,
    )
    if problem.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        raise ArithmeticError(problem.status)
    eig, V = np.linalg.eigh(X.value)
    Y = (V * np.maximum(eig, 1e-10)) @ V.T
    # Turn dual suggestions into explicit directions inside each test box.
    # Any such directions and nonnegative weights give a global bound.
    H = np.zeros_like(net.M)
    total = 0.0
    for lo, hi, cone, side in tests:
        a = side.dual_value
        Z = cone.dual_value
        if a <= 1e-9 or Z[-1, -1] <= 0:
            continue
        d = -2 * Z[:-1, -1] / a
        d[: net.m] = np.clip(d[: net.m], lo, hi)
        weight = a * a / (4 * Z[-1, -1])
        H += weight * np.outer(d, d)
        total += weight
    return Y / np.trace(Y), total / np.linalg.eigvalsh(net.adjoint(H))[-1], len(tests)


def main():
    net = benchmark("ten")
    rows = []
    for w in [(0, 0, 0), (0, 3, 3), (0.05, 3, 3), (0.10, 3, 3), (3, 0.05, 0.05), (3, 3, 3)]:
        X, lo, count = mixed(net, w)
        hi = 1 / pair_distance(net, net.inputs(X), np.array(w))
        r = sum(t < 1 for t in w)
        assert count == (net.m - r) + (3**r - 1) // 2
        gap = hi / lo - 1
        assert -1e-8 <= gap < 2e-5, (w, lo, hi)
        rows.append(dict(parent=w[0], AB=w[1], CE=w[2], tests=count, lower=lo, upper=hi, gap=gap))
        print(w, count, lo, hi, gap)
    with (OUT / "intervals.csv").open("w", encoding="utf8", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
