"""Outward intervals from feasible witnesses, independent of the SVD accuracy.

Treat input floats as exact dyadic data. Correct centering, silence and
unit norms in Q. Upper bound the operator norm by a rational PD test.
"""

from fractions import Fraction as Q
from math import isqrt

import numpy as np


def sqrt_up(x, bits=66):
    if x < 0:
        raise ValueError("Negative radicand")
    grid = 1 << bits
    j = isqrt(int(x * grid**2))
    return Q(j + (j**2 < x * grid**2), grid)


def strictly_positive(matrix):
    """Test a rational symmetric matrix by successive Schur complements."""
    while matrix.size:
        if matrix[0, 0] <= 0:
            return False
        col = matrix[1:, :1]
        matrix = matrix[1:, 1:] - col @ col.T / matrix[0, 0]
    return True


def rational(array):
    return np.vectorize(lambda x: Q(float(x)), otypes=[object])(array)


def feasible(run):
    u, v = rational(run.probe), rational(run.decoder)
    if u.shape[1] == 2:
        u[:, 1] -= sum(u[:, 1]) / len(u)
    v -= v.sum(axis=0) / len(v)
    u /= sqrt_up((u * u).sum())
    v /= sqrt_up((v * v).sum())
    if (u * u).sum() > 1 or (v * v).sum() > 1 or v.sum(axis=0).any():
        raise ArithmeticError("Infeasible primal witness")
    if u.shape[1] == 2 and sum(u[:, 1]):
        raise ArithmeticError("Second column has nonzero sum")
    return u, v


def enclose(widths, n, run):
    b = rational(widths)
    k = len(b)
    u, v = feasible(run)
    if u.shape[0] != k or v.shape != (k + n, u.shape[1]):
        raise ValueError("Wrong trial or meter count")
    signal = u.sum(axis=0) @ v[:k].sum(axis=0)
    lower = max(Q(0), signal - b @ abs((u * v[:k]).sum(axis=1)))

    d = rational(run.fit)
    if len(d) != k or (abs(d) > b).any():
        raise ArithmeticError("Infeasible fitted difference")
    c = Q(1) - np.diag(d)
    gram = c.T @ c - np.outer(c.sum(axis=0), c.sum(axis=0)) / (k + n)
    # The supplied value is only a starting guess. Test every upper bound.
    margin = Q(1, 1 << 48)
    base = max(Q(0), Q(float(run.upper)))
    eye = np.eye(k, dtype=int)
    while not strictly_positive((base + margin) ** 2 * eye - gram):
        margin *= 2
    upper = base + margin
    if lower > upper:
        raise ArithmeticError("Crossed certificates")
    return lower, upper, signal / 2


def rounded(q, up, digits=13):
    unit = 10**digits
    j = -int((-q * unit) // 1) if up else int((q * unit) // 1)
    return f"{j // unit}.{j % unit:0{digits}d}"


def certify(widths, n, run):
    lo, hi, threshold = enclose(widths, n, run)
    return {
        "distance": [rounded(lo, False), rounded(hi, True)],
        "radius": [rounded(lo / 2, False), rounded(hi / 2, True)],
        "gap_at_most": rounded(hi - lo, True),
        "corrected_threshold": float(threshold),
    }
