"""The permutation-reduced saddle problem. All optimization arithmetic is rational.

A weight is a lower bound on normalized precision, not on variance.
The reference precision is one. The line has normalized gain >= 1.
The local difference set must contain [-k,k]^k at gain one. Upper
bounds need not be equal. See the history checks for the two examples.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from math import isqrt
from operator import index


def number(x):
    return x if isinstance(x, Q) else Q(str(x))


@dataclass(frozen=True)
class Game:
    k: int
    n: int
    bad: int
    eta: Q

    def __post_init__(self):
        for name in ("k", "n", "bad"):
            object.__setattr__(self, name, index(getattr(self, name)))
        if self.k < 2 or self.n < 1 or not 0 <= self.bad <= self.k:
            raise ValueError("Need k >= 2, n >= 1, 0 <= bad <= k")
        object.__setattr__(self, "eta", number(self.eta))
        if not 0 < self.eta <= 1:
            raise ValueError("Require 0 < eta <= 1")

    @classmethod
    def with_cap(cls, k, cap, n=1, bad=None):
        """cap is the worst multiplier on the standard deviation."""
        c = number(cap)
        if c < 1:
            raise ValueError("The cap must be at least one")
        if bad is None:
            if k % 2:
                raise ValueError("Specify an integer degradation budget for odd k")
            bad = k // 2
        return cls(k, n, bad, 1 / c**2)

    def pooled(self):
        """Uniform-precision surrogate. Exact blind optimum at half budget."""
        if self.bad * 2 != self.k and self.bad not in (0, self.k) and self.eta != 1:
            raise ValueError("Complementary masks require bad = k/2")
        mean = 1 + (1 / self.eta - 1) * self.bad / self.k
        return Game(self.k, self.n, self.k, 1 / mean)

    def variance(self):
        """Largest realized variance averaged over the k inside meters."""
        return 1 + (1 / self.eta - 1) * self.bad / self.k

    def single(self):
        """Best robust single input. Tie break in favor of fewer senders."""

        def value(p):
            listening = self.k - p
            mass = listening - (1 - self.eta) * min(listening, self.bad)
            return p * self.n * mass / (self.n + mass)

        senders = max(range(1, self.k), key=value)
        return value(senders), senders


@dataclass(frozen=True)
class Point:
    rho: Q  # common pairwise correlation of the rows, X_ij = rho/k for i!=j
    share: Q  # energy in the direction of the all-ones vector
    gain: Q  # worst squared gap at unit energy
    a: Q  # eigenvalue along the sum
    c: Q  # eigenvalue on contrasts
    high: Q | None  # fitted gain at unit precision
    low: Q | None  # fitted gain at the precision floor

    @property
    def slope(self):
        """Derivative with respect to the energy share."""
        return self.a - self.c


def evaluate(game, rho):
    """Exact fit and two eigenvalues using just the two precision classes."""
    rho = number(rho)
    if not 0 <= rho <= 1:
        raise ValueError("Require 0 <= rho <= 1")
    k, n = game.k, game.n
    groups = [(k - game.bad, Q(1)), (game.bad, game.eta)]
    total = n + sum(size * w for size, w in groups)
    share = (1 + (k - 1) * rho) / k
    denom = [total - (1 - rho) * w for _, w in groups]
    mass = sum(size * w / h for (size, w), h in zip(groups, denom, strict=True))
    scale = n * k * share / (1 - rho * mass)
    d = [
        scale / h if size else None for (size, _), h in zip(groups, denom, strict=True)
    ]
    active = [(m, w, x) for (m, w), x in zip(groups, d, strict=True) if m]
    if not all(0 < x <= k * share for _, _, x in active):
        raise ArithmeticError("Local fit outside the guaranteed box")

    def centered(t):
        return (
            sum(m * w * (t - x) ** 2 for m, w, x in active)
            - sum(m * w * (t - x) for m, w, x in active) ** 2 / total
        )

    a = centered(k) / k
    c = (
        sum(m * w * (1 - w / total) * x * x for m, w, x in active) - centered(0) / k
    ) / (k - 1)
    f = share * a + (1 - share) * c
    if f != share * n / total * sum(m * w * (k - x) for m, w, x in active):
        raise ArithmeticError("Stationarity identity failed")
    return Point(rho, share, f, a, c, *d)


@dataclass(frozen=True)
class Bracket:
    left: Point
    right: Point

    @property
    def best(self):
        return max((self.left, self.right), key=lambda p: p.gain)

    @property
    def lower(self):
        return self.best.gain

    @property
    def mix(self):
        """Adversary's mass on the left fit, after averaging flag permutations."""
        p, q = self.left, self.right
        if p.slope == q.slope == 0:
            return Q(1)
        return -q.slope / (p.slope - q.slope)

    @property
    def upper(self):
        p, q, t = self.left, self.right, self.mix
        u = t * p.a + (1 - t) * q.a
        if not (0 <= t <= 1 and u == t * p.c + (1 - t) * q.c and u >= self.lower):
            raise ArithmeticError("Adversary failed to bound the primal value")
        return u

    @property
    def gap(self):
        return self.upper - self.lower


@dataclass(frozen=True)
class Solution:
    game: Game
    trace: tuple[Bracket, ...]

    @property
    def last(self):
        return self.trace[-1]

    @property
    def steps(self):
        return len(self.trace) - 1

    def energy(self, alpha=Q(1, 10)):
        """Exact bounds on B/sigma^2, with a private decision draw."""
        target = required(alpha)
        return target / self.last.upper, target / self.last.lower


def required(alpha):
    risk = number(alpha)
    if not 0 < risk < Q(1, 2):
        raise ValueError("Need a class-conditional error target in (0,1/2)")
    return 4 * (1 / (2 * risk) - 1)


def solve(game, tol=Q(1, 10**12)):
    """Bisect the slope. Stop on a certified global absolute gap in squared distance."""
    tol = number(tol)
    if tol <= 0:
        raise ValueError("Require a positive tolerance")
    p, q = evaluate(game, 0), evaluate(game, 1)
    if not p.slope > 0 > q.slope:
        raise ArithmeticError("Invalid initial bracket")
    seq = [Bracket(p, q)]
    while seq[-1].gap > tol:
        r = evaluate(game, (p.rho + q.rho) / 2)
        if r.slope >= 0:
            p = r
        if r.slope <= 0:
            q = r
        now = Bracket(p, q)
        if now.lower < seq[-1].lower or now.upper > seq[-1].upper:
            raise ArithmeticError("Non-nested global bounds")
        seq.append(now)
    return Solution(game, tuple(seq))


def sqrt_bounds(x, bits=96):
    """Outward rational endpoints, including exact square roots."""
    scale = 1 << bits
    i = isqrt(int(x * scale**2))
    return Q(i, scale), Q(i + (i * i < x * scale**2), scale)


def uniform_bounds(game):
    """Closed form for 1 / optimal unit gain under uniform variance v.

    For the blind problem this is exact at half budget, and at the
    homogeneous endpoints. It also gives an independent check of bisection.
    """
    game.pooled()
    return fixed_score_bounds(game)


def fixed_score_bounds(game):
    """Enclose 1 / gain if only one linear score survives until the flags arrive."""
    v = game.variance()
    return tuple(
        v * (1 + s) ** 2 / game.k**2 for s in sqrt_bounds(1 + game.k / (game.n * v))
    )


def outward(interval, digits=12):
    """Decimal interval rounded away from the enclosed value."""
    m = 10**digits
    a, b = interval
    if not 0 <= a <= b:
        raise ValueError("Expected a nonnegative interval")

    def display(i):
        return f"{i // m}.{i % m:0{digits}d}"

    return display(int(a * m)), display(-((-b * m) // 1))
