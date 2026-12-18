"""Check the best one-trial comparator on the eight inputs.

The unrestricted solver never calls this module. A relaxed bound on a
detector simplex and an actual one-column experiment must agree. See the
derivations, pp. 10 and 13, for the curvature argument and the special case.
"""

from dataclasses import replace
from fractions import Fraction as Q
from math import sqrt

import numpy as np

from .proof import enclose, rounded
from .risk import required


def ten_bound(c):
    """One small cap, three large ones and one outside reference.

    The candidate maximizes (2+(1-c*x)^2)/(1+x^2+(1-x)^2).
    Use the smaller derivative root as a guess only. The negative
    discriminant at the upper guess proves the inequality for every x.
    """
    if not 0 < c <= 1:
        raise ValueError("Expected one small calibration bound")
    a, b, d = 2 * c - c**2, 2 * c**2 - 6, 3 - 2 * c
    x = Q(2 * float(d) / (-float(b) + sqrt(b * b - 4 * a * d)))
    r = (2 + (1 - c * x) ** 2) / (1 + x**2 + (1 - x) ** 2) + Q(1, 2**45)
    # Zero large listeners give the first term. Two or three give at
    # most 3/2 by Cauchy-Schwarz on all nonzero detector coefficients.
    if r < max((3 + (1 - c) ** 2) / 2, Q(3, 2)):
        raise ArithmeticError("Another listener count needs to be checked")
    if c**2 >= 2 * r or (2 * r - 2 * c) ** 2 >= 4 * (c**2 - 2 * r) * (3 - 2 * r):
        raise ArithmeticError("One-listener ratio exceeds its upper guess")
    return x, r


def compare(widths, n, run, alpha=0.1):
    """Return a rational enclosure and the single trial achieving its upper cost."""
    b = [Q(float(z)) for z in widths]
    k = len(b)
    _, upper, _ = enclose(widths, n, run)
    large = [i for i, z in enumerate(b) if z >= 1 and z**2 > 2 * upper**2]
    p = np.zeros(k)
    if len(large) == k:
        method = "disjoint"
        value, count = max((Q(n * j * (k - j), n + j), j) for j in range(1, k))
        p[:count] = 1 / count
    elif (k, len(large), n) == (4, 3, 1):
        method = "one small cap"
        small = next(i for i in range(k) if i not in large)
        x, value = ten_bound(b[small])
        p[small], p[large[0]] = float(x), 1 - float(x)
    else:
        method = "first column"
        value = upper**2
        probe, detector = run.probe[:, :1], run.decoder[:, :1]
    if method != "first column":
        u = np.maximum(1 - np.asarray(widths) * p, 0)
        v = np.r_[p, np.full(n, -1 / n)]
        probe, detector = u[:, None] / np.linalg.norm(u), v[:, None] / np.linalg.norm(v)
    trial = replace(run, probe=probe, decoder=detector)
    lo, _, _ = enclose(widths, n, trial)
    if not lo or not lo**2 <= value <= lo**2 + Q("1e-11"):
        raise ArithmeticError("No matching one-column witness for this instance")
    target = required(alpha, True)
    return dict(
        proof=method,
        probe=probe,
        detector=detector,
        square_gap=[rounded(lo**2, False), rounded(value, True)],
        energy=[rounded(target / value, False, 10), rounded(target / lo**2, True, 10)],
    )
