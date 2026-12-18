"""One private round, one common round, then contrasts among the other players.

The parameter m includes the early player. All scalar operations on interior
points use fractions. The endpoints are given by closed forms. No optimizer
or subset enumeration is used here.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from math import isqrt, sqrt

import numpy as np

TOL = Q(1, 10**10)


@dataclass(frozen=True)
class Point:
    x: float | Q
    y: float | Q
    c: float | Q
    z: float | Q


@dataclass(frozen=True)
class Solution:
    point: Point
    lower: Q
    upper: Q
    t: Q | None
    history: tuple  # (bisection midpoint, lower bound, upper bound)


def validate(m, q):
    if not isinstance(m, int) or m < 2 or q < 0:
        raise ValueError("Need m >= 2 and nonnegative overlap")


def value(n, t):
    """Z(t) on the full bisection bracket [0,1]."""
    return 1 / ((1 + t) * (1 + n * t**3) + n - Q(1, n))


def point(n, t):
    """R = y/z and a rank-one slack give the attainable point."""
    if n * t * (1 + t) < 1 or n * t**2 > 1:
        raise ValueError("Use the decreasing branch only")
    z = value(n, t)
    y = n * t * (1 + t) * z
    return Point(z + (y - z) * t**2, y, z - (y - z) * t, z)


def overlap(n, t):
    """Q(t) = c(t)^2/y(t), decreasing from 1/m to zero."""
    return (1 + t) * (1 - n * t**2) ** 2 * value(n, t) / (n * t)


def price(n, q, t):
    """Upper bound at any fixed comparison weight, no cone dual needed."""
    if t < 0 or n * t * t >= 1:
        raise ValueError("Need 0 <= t < 1/sqrt(n)")
    return (1 + n * q * t**2 / (1 - n * t**2)) / ((1 + t) ** 2 + n - Q(1, n))


def separated(m, tol):
    """Exact radical at q=0 with a rational enclosure of its value."""
    n = m - 1
    scale = max(10**18, 4 * m * tol.denominator)
    root = isqrt(n * scale**2)
    lo = Q(root, m * root + 2 * scale)
    hi = Q(root + 1, m * (root + 1) + 2 * scale)
    s = sqrt(n)
    z = 1 / (m + 2 / s)
    return Solution(Point((1 + 1 / s) * z, (1 + s) * z, 0, z), lo, hi, None, ())


def solve(m, q, tol=TOL):
    """Bisect the unique price parameter. Stop on m times the value gap.

    Use [0,1] in place of irrational endpoints. Tests n*t*(1+t)<1 and
    n*t^2>1 classify points outside the physical branch without radicals.
    """
    q, tol = Q(q), Q(tol)
    validate(m, q)
    if tol <= 0:
        raise ValueError("Require a positive tolerance")
    n, ceiling = m - 1, Q(1, m)
    if q >= ceiling:
        return Solution(
            Point(ceiling, ceiling, ceiling, ceiling), ceiling, ceiling, None, ()
        )
    if q == 0:
        return separated(m, tol)

    left, right = Q(0), Q(1)
    steps = []
    while True:
        t = (left + right) / 2
        if n * t * (1 + t) < 1 or (n * t * t < 1 and overlap(n, t) > q):
            left = t
        else:
            right = t
        lower = value(n, right)
        upper = min(ceiling, value(n, left))
        steps.append((t, lower, upper))
        if m * (upper - lower) <= tol:
            if n * right**2 >= 1:
                # For a near-zero q, the feasible endpoint is more accurate
                # than extrapolating outside the branch.
                zero = separated(m, tol)
                if m * (upper - zero.lower) <= tol:
                    return Solution(zero.point, zero.lower, upper, None, tuple(steps))
                continue
            return Solution(point(n, right), lower, upper, right, tuple(steps))


def equal_energy(m, q):
    """Optimum with every column of squared norm 1/m in the canonical game."""
    validate(m, q)
    n, e = m - 1, Q(1, m)
    if q >= e:
        return Point(e, e, e, e)
    a = (n - 1) * sqrt(q)
    s = 2 * n * e / (sqrt(a * a + 4 * n * e) + a)
    c = s * sqrt(q)
    return Point(e, s * s, c, (n * e + c) / m)


def inward_root(squared):
    """Round downward to a dyadic before multiplying by an integer.

    This preserves exact zero row sums after cancellation. Even a tiny
    net component can cost a whole dimension with an unrestricted offset.
    """
    a = Q(squared)
    return isqrt((a.numerator << 100) // a.denominator) / 2**50


def frame(m, p, *, pairs=False, repeats=1):
    """Realize a feasible cone point. First column is the early player.

    The default uses a Helmert basis for the late subspace. The alternative
    spreads the same Gram matrix over equally weighted, repeated pairs.
    """
    from itertools import combinations

    n = m - 1
    if n < 1 or not isinstance(repeats, int) or repeats < 1:
        raise ValueError("Invalid frame dimensions")
    if p.z <= 0 or p.y <= 0 or not 0 <= p.c <= p.z:
        raise ValueError("Need a positive target and 0 <= c <= z")
    rest = p.x - p.c**2 / p.y
    if rest < -1.0e-14:
        raise ValueError("Imaginary private amplitude")
    count = n * (n - 1) // 2 * repeats if pairs else n - 1
    u = np.zeros((2 + count, m))
    u[0, 0] = inward_root(max(0, rest))
    a = inward_root(p.y / (n * n))
    u[1, 0] = n * a if p.c == p.y else inward_root(p.c**2 / p.y)
    u[1, 1:] = -a
    if pairs:
        a = inward_root(m * p.z / (n * n * repeats))
        for k, (i, j) in enumerate(combinations(range(1, m), 2)):
            u[2 + k * repeats : 2 + (k + 1) * repeats, [i, j]] = (a, -a)
    else:
        for k in range(1, n):
            a = inward_root(m * p.z / (n * k * (k + 1)))
            u[k + 1, 1 : k + 1], u[k + 1, k + 1] = a, -k * a
    return u
