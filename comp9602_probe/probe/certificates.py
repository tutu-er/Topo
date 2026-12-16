"""Check bounds independently of solver status.

All model arrays are the stored binary64 coefficients. We lift these and
the witnesses to integers on a common dyadic scale. No decimal rounding of
model coefficients is allowed. Costs/budgets are exact decimal quotes.
Only the arbitrary cone multiplier may be rounded. Square roots of its
squared norm are rounded up, and displayed scalar bounds round outwards.
"""
from fractions import Fraction
import math

import numpy as np

BITS = 192
S = 1 << BITS
CAST = np.frompyfunc(int, 1, 1)


def fixed(x, *, free=False):
    """Exact for model and primal data. A multiplier may be any vector."""
    y = np.ldexp(np.asarray(x, dtype=float), BITS)
    if not np.isfinite(y).all() or (not free and np.any(y != np.trunc(y))):
        raise ArithmeticError("Number out of the exact checker range")
    return CAST(y)


def ceil_norm(v):
    s = int(np.sum(v * v))
    near = math.isqrt(s)
    return near + int(near * near != s)


def up(x):
    return math.nextafter(float(x), math.inf) if x else 0.


def down(x):
    return math.nextafter(float(x), -math.inf) if x else 0.


def money(x):
    return Fraction(str(float(x)))


def feasible_weights(w, costs, budget):
    """Return integer numerators and their sum, adding any residue to idle.

    2^40 is used only to encode a returned LP candidate. The original
    master and its dual bound are continuous. Exact integer plans are
    passed directly, without going through this conversion.
    """
    counts = np.floor(np.maximum(0., w) * (1 << 40)).astype(np.int64)
    cheap = int(np.argmin(costs))
    counts[cheap] = 0
    target = 1 << 40
    counts[cheap] = target - int(counts.sum())
    quotes = list(map(money, costs))
    excess = sum(int(n) * q for n, q in zip(counts, quotes)) - target * money(budget)
    for j in np.argsort(-costs):
        if counts[cheap] >= 0 and excess <= 0:
            break
        if j == cheap or counts[j] == 0:
            continue
        diff = quotes[j] - quotes[cheap]
        repair = math.ceil(excess / diff) if diff else 0
        amount = min(int(counts[j]), max(-int(counts[cheap]), repair))
        counts[j] -= amount
        counts[cheap] += amount
        excess -= amount * diff
    if min(counts) < 0 or excess > 0 or counts.sum() != target:
        raise ArithmeticError("Could not repair LP allocation")
    return counts


def check_counts(counts, costs, budget):
    if (not np.issubdtype(counts.dtype, np.integer) or len(counts) != len(costs)
            or min(counts) < 0 or sum(map(int, counts)) <= 0):
        raise ValueError("Expected nonnegative integer numerators")
    if sum(int(n) * (money(c) - money(budget)) for n, c in zip(counts, costs)) > 0:
        raise ValueError("Budget exceeded")


def master_upper(cuts, costs, budget, dual):
    """An exactly feasible LP dual, including the free intercept."""
    lam = Fraction(max(0., float(-dual[0])))
    mix = [Fraction(max(0., float(-v))) for v in dual[1:]]
    if len(mix) != len(cuts) or not sum(mix):
        raise ArithmeticError("No LP dual mass on cuts")
    total = sum(mix)
    mix = [v / total for v in mix]
    nu = max(sum(v * Fraction(float(row[j])) for v, row in zip(mix, cuts) if v)
             - lam * money(c) for j, c in enumerate(costs))
    return up(nu + money(budget) * lam)


class CheckedDomain:
    def __init__(self, domain):
        self.lo, self.hi, self.A, self.c = map(fixed, (domain.lo, domain.hi, domain.A, domain.c))
        self.r = int(fixed(domain.radius))

    def require(self, x):
        if np.any(x < self.lo) or np.any(x > self.hi):
            raise ArithmeticError("Exact box check failed")
        residual = self.A @ x - S * self.c
        if int(np.sum(residual**2)) > (S * self.r)**2:
            raise ArithmeticError("Exact history cone check failed")

    def correction(self, v):
        """Return A'v and c'v+radius*||v|| rounded conservatively at scale S^2."""
        vi = fixed(v, free=True)
        return self.A.T @ vi, int(self.c @ vi) + self.r * ceil_norm(vi)

    def linear_interval(self, g, x, v):
        """Bounds on min g'x from a conic multiplier and a feasible x."""
        xi, gi = fixed(x), fixed(g)
        self.require(xi)
        dv, charge = self.correction(v)
        grad = gi * S + dv
        corner = np.where(grad >= 0, self.lo, self.hi)
        lo = int(grad @ corner) - S * charge
        hi = int(gi @ xi)
        if lo > hi * S:
            raise ArithmeticError("Reversed linear bounds")
        return down(lo / S**3), up(hi / S**2)


class Checker:
    def __init__(self, design):
        self.design = design
        self.blocks = [CheckedDomain(d) for d in design.domains]
        self.F, self.shift = fixed(design.F), fixed(design.shift)

    def values(self, x):
        """Feasible cut and its raw integer differences and squared lengths."""
        xi = fixed(x)
        for block, sl in zip(self.blocks, self.design.slices):
            block.require(xi[sl])
        delta = self.F @ xi + self.shift * S
        square = np.sum(delta**2, axis=1)
        cut = np.array([up(int(val) / (2*S**4)) for val in square])
        return cut, delta, square

    def interval(self, counts, x, vectors):
        """Check an inner bound by the supporting plane of squared distance.

        The tangent q(y) >= d'y - ||d||^2/2 with d from the candidate
        supplies one affine function. Add v'(A x-c) - radius*||v|| per
        tree. Minimize the resulting affine minorant exactly over the box.
        The factor 2*N*S^4 is common to both interval endpoints.
        """
        check_counts(counts, self.design.costs, self.design.budget)
        cut, delta, square = self.values(x)
        weights = counts.astype(object)
        N = sum(map(int, counts))
        grad = np.sum(self.F * (weights[:, None] * delta)[:, :, None], axis=(0, 1))
        lo = int(weights @ (2*S*np.sum(delta * self.shift, axis=1) - square))
        for block, sl, v in zip(self.blocks, self.design.slices, vectors, strict=True):
            dv, charge = block.correction(v)
            partial = grad[sl] + N*S*dv
            corner = np.where(partial >= 0, block.lo, block.hi)
            lo += 2*int(partial @ corner) - 2*N*S**2*charge
        hi = int(weights @ square)
        if lo > hi:
            raise ArithmeticError("Reversed quadratic bounds")
        den = 2*N*S**4
        return max(0., down(lo / den)), up(hi / den), cut
