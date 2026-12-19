"""Optional checks. Run 'python -m audit.verify' from the compact directory.

Compare with the unreduced block SDP. Refit Z at the returned share over the
rationals in an independent basis, using the binary float share as exact data.
"""

import csv
from itertools import permutations
from pathlib import Path

import cvxpy as cp
import numpy as np
import sympy as sp

from robust import solve


def reference(sd, rule, n=1):
    k = len(sd)
    X = cp.Variable((k, k), symmetric=True)
    t = cp.Variable()
    constraints = [cp.trace(X) == 1]
    for i, s in enumerate(sorted(set(permutations(sd)))):
        if i == 0 or rule != "fixed":
            R = cp.Variable((k, k), symmetric=True)
            Z = cp.Variable((k, k))
            constraints += [
                cp.bmat([[X, Z.T], [Z, R]]) >> 0,
                cp.diag(Z) == 0,
                cp.sum(Z) == 1,
            ]
            if rule == "meter":
                # The common value in each row is a free variable.
                r = cp.Variable((k, 1))
                constraints += [Z == cp.multiply(1 - np.eye(k), r)]
        C = np.diag(np.square(s)) + 1 / n
        constraints += [cp.trace(C @ R) <= t]
    problem = cp.Problem(cp.Minimize(t), constraints)
    problem.solve(solver="CLARABEL", tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    if problem.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError(problem.status)
    residual = max(float(np.max(c.violation())) for c in constraints)
    return problem.status, problem.value, residual


def exact(sd, n, rule, x):
    k = len(sd)
    x = sp.Rational(float(x))
    Q = sp.ones(k) / k
    P = sp.eye(k) - Q
    C = sp.diag(*(sp.Rational(str(s)) ** 2 for s in sd)) + sp.ones(k) / n
    X = x * Q + (1 - x) * P / (k - 1)
    # Each column of B is one admissible basis matrix, flattened by rows.
    edges = [(i, j) for i in range(k) for j in range(k) if i != j]
    count = {"fixed": 1, "meter": k, "pair": len(edges)}[rule]
    B = sp.zeros(k * k, count)
    for index, (i, j) in enumerate(edges):
        col = {"fixed": 0, "meter": i, "pair": index}[rule]
        B[i * k + j, col] = sp.Rational(count, len(edges))
    H = B.T * sp.kronecker_product(C, X.inv()) * B
    coefficients = H.inv() * sp.ones(count, 1)
    Z = (B * coefficients / sum(coefficients)).reshape(k, k)
    p2 = sp.trace(C * Z * Q * Z.T)
    q2 = (k - 1) * sp.trace(C * Z * P * Z.T)
    high = p2 / x + q2 / (1 - x)
    slope = q2 / (1 - x) ** 2 - p2 / x**2
    low = max(sp.Rational(1, k * n), high - k * n * slope**2 / 4)
    assert 0 < low <= high and high == 1 / sum(coefficients)
    return low, high


def run(stream):
    rows = csv.writer(stream, lineterminator="\n")
    rows.writerow(
        "k,n,sd,rule,share,updates,variance,sdp,status,abs_error,violation,gap_exact,lower,upper".split(
            ","
        )
    )
    cases = [([1, t] * m, 1) for m in (1, 2) for t in (1, 1.5, 2, 3, 4)]
    for sd, n in cases + [([1, 1.7, 2.3], 2), ([1, 1, 1, 3], 1), ([1, 3, 3, 3], 1)]:
        for rule in ("fixed", "meter", "pair"):
            x, bounds = solve(sd, rule, n)
            low, high = exact(sd, n, rule, x)
            gap = high / low - 1
            assert gap < sp.Rational(1, 10**12)
            value = bounds[-1, 1]
            assert abs(float(high) - value) < 2e-13
            status, ref, violation = reference(sd, rule, n)
            err = abs(value - ref)
            rows.writerow(
                [
                    len(sd),
                    n,
                    " ".join(map(str, sd)),
                    rule,
                    x,
                    len(bounds) - 1,
                    value,
                    ref,
                    status,
                    err,
                    violation,
                    float(gap),
                    low,
                    high,
                ]
            )
            if not max(err, violation) < 2e-6:
                raise ArithmeticError("Inspect SDP diagnostics.")


def check_additional():
    # Refit each plotted sensitivity case, plus the practical one-update rule.
    for tau in (2, 3, 4):
        for ell, n in [(j, 1) for j in range(5)] + [(2, j) for j in (2, 4, 8, 16)]:
            sd = [1] * (4 - ell) + [tau] * ell
            for rule in ("fixed", "meter", "pair"):
                x, trace = solve(sd, rule, n)
                low, high = exact(sd, n, rule, x)
                assert high / low - 1 < sp.Rational(1, 10**12)
                assert abs(float(high) - trace[-1, 1]) < 2e-13
    for sd in ([1, 3], [1, 1, 3, 3]):
        x, trace = solve(sd, tol=1e-4)
        low, high = exact(sd, 1, "pair", x)
        assert len(trace) == 2 and high / low - 1 < sp.Rational(1, 10**4)
        print(len(sd), "inputs. One-update relative bound", float(high / low - 1))


if __name__ == "__main__":
    check_additional()
    with (
        Path(__file__)
        .with_name("reference.csv")
        .open("w", encoding="utf8", newline="") as stream
    ):
        run(stream)
    print(
        "39 full SDP comparisons and rational enclosures written to audit/reference.csv."
    )
