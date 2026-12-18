"""Exact comparison test for equal energy at any uncertainty width.

This optional extension uses sorting and prefix sums. It does not compute
a nonuniform optimum. See the last two pages of the Chinese derivation.
All comparisons are rational for rational inputs.
"""

from fractions import Fraction as Q
from numbers import Integral


def _rational(x):
    # Unbox fixed-width integers before any Fraction arithmetic.
    if isinstance(x, Integral):
        return Q(int(x))
    if hasattr(x, "as_integer_ratio"):
        a, b = x.as_integer_ratio()
        return Q(int(a), int(b))
    return Q(x)


def first_failure(prices, width):
    """Return the smallest violated prefix length k or None if equality wins."""
    c = sorted(_rational(v) for v in prices)
    u = min(_rational(width), Q(1, 2))
    m = len(c)
    if m < 2 or c[0] <= 0 or u < 0:
        raise ValueError("Positive prices, at least two members, nonnegative width")
    if u == 0:
        return None
    f = 1 + (m - 2) * (u**2 + (1 - u) ** 2)
    threshold = u**2 * sum(c) / f
    deficit = threshold - c[0]
    if deficit <= 0:
        return None
    slope = (1 - 2 * u) / (2 * u + (m - 4) * u**2)
    subtotal = 0
    for k, price in enumerate(c[1:], 1):
        subtotal += price - threshold
        if subtotal < k * (1 + (k - 1) * slope) * deficit:
            return k
    return None
