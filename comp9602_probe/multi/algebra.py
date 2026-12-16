"""Exact integer coefficients for one common trunk and one disputed segment.

Index laterals by 0,...,d-1. A hypothesis is a bit mask of laterals on
the disputed segment, with mask 0 denoting the contracted tree. A design
unit is a choice of intervention AND one or two remote reporters.
"""
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
import math

import numpy as np


def require(test, message):
    if not test:
        raise ValueError(message)


def mask(indices):
    return sum(1 << int(i) for i in set(indices))


def members(s, d):
    return [j for j in range(d) if s & (1 << j)]


def proper(d):
    return [0] + [s for s in range(1 << d) if 2 <= s.bit_count() < d]


def family(d, lead):
    if d == 3:
        return [0, lead] + [s for s in proper(d) if s not in (0, lead)]
    return [0, lead] + [s for i in range(d) if 2 <= (s := lead ^ (1 << i)).bit_count() < d]


def G(samples=60):
    """KL per transfer on a single inside meter at the 4 milliohm floor."""
    return (.015*.010)**2 / (4*2*(2*1.02**2*.0005)**2 / samples)


@dataclass(frozen=True, order=True)
class Action:
    up: int
    down: int
    read: tuple[int, ...]

    @property
    def single(self):
        return int(self.up >= 0 and self.down < 0)

    @property
    def price(self):
        """Tenths of CNY for exact price checks."""
        return 0 if self.up < 0 else (36 if self.down < 0 else 156)

    def code(self, s):
        if self.up < 0:
            return ()
        sign = int(bool(s & (1 << self.up)))
        if self.down >= 0:
            sign -= int(bool(s & (1 << self.down)))
        return tuple(sign * ((s >> j) & 1) for j in self.read)


IDLE = Action(-1, -1, ())


def interventions(active):
    yield (-1, -1)
    yield from ((i, -1) for i in active)
    yield from combinations(active, 2)


def menu(d, active, max_read=2, transfers=True):
    active = tuple(sorted(set(active)))
    require(max_read in (1, 2) and all(0 <= i < d for i in active), "Invalid menu")
    yield IDLE
    for i, j in interventions(active):
        if i < 0 or (j >= 0 and not transfers):
            continue
        remote = [k for k in range(d) if k not in (i, j)]
        for m in range(1, max_read+1):
            for obs in combinations(remote, m):
                yield Action(i, j, obs)


def precision(m):
    """Three times the precision in units giving G on a scalar reading."""
    return 6*np.eye(m, dtype=np.int64) - np.full((m, m), 6//(m+1), dtype=np.int64)


@dataclass(frozen=True)
class Game:
    groups: tuple
    actions: tuple
    pairs: np.ndarray
    A: np.ndarray
    B: np.ndarray
    C: np.ndarray
    price: np.ndarray
    meters: np.ndarray
    bits: np.ndarray

    def feasible(self, n, b, k):
        require(n.shape == self.price.shape and np.issubdtype(n.dtype, np.integer) and
                np.min(n) >= 0 and 0 < sum(map(int, n)) <= 1 << 42, "Invalid design")
        require(n @ self.price <= b*n.sum() and n @ self.meters <= k*n.sum(), "Budget exceeded")

    def statistics(self, n):
        """Integer totals. All coefficients are scaled by 3."""
        return self.A @ n, self.B @ n, int(self.C @ n)

    def distance(self, n):
        """The closed perspective at C=0 has value A (transfers only)."""
        a, b, c = self.statistics(n)
        if c == 0:
            require(not np.any(b), "Inconsistent zero denominator")
            return a/(3*n.sum()), np.zeros(len(a))
        return np.maximum(0., a + b*(-b.astype(float)/c))/(3*n.sum()), -b/c

    def minimum(self, n):
        """Exact minimum over pairs for any integer vector of numerators."""
        a, b, c = self.statistics(n)
        if c == 0:
            require(not np.any(b), "Inconsistent zero denominator")
        c = max(1, c)
        values = [int(x)*c - int(y)**2 for x, y in zip(a, b)]
        pair = min(range(len(values)), key=values.__getitem__)
        require(values[pair] >= 0, "Negative squared distance")
        return Fraction(values[pair], 3*int(n.sum())*c), pair

    def fit_scores(self, fit):
        """Per-hypothesis (trunk, extra) coefficients in units of the floor."""
        active = np.array([a.single for a in self.actions])
        base = (np.arange(2)[None, :] < self.meters[:, None]) * active[:, None]
        mu = fit[:, 0, None, None]*base + fit[:, 1, None, None]*self.bits
        z = mu[self.pairs[:, 0]] - mu[self.pairs[:, 1]]
        return (6*(z*z).sum(2) - (6//(1+self.meters))*z.sum(2)**2)/3


def construct(groups, actions):
    groups, actions = tuple(groups), tuple(actions)
    require(actions[0] == IDLE and len(groups) >= 2 and len(set(groups)) == len(groups), "Invalid game")
    pairs = np.array(list(combinations(range(len(groups)), 2)), dtype=int)
    bits = np.zeros((len(groups), len(actions), 2), dtype=np.int16)
    prices = np.array([a.price for a in actions], dtype=np.int64)
    meters = np.array([len(a.read) for a in actions], dtype=np.int64)
    active = np.array([a.single for a in actions], dtype=np.int64)
    for j, act in enumerate(actions[1:], 1):
        require(len(set(act.read)) == len(act.read) and 1 <= len(act.read) <= 2 and
                not set(act.read).intersection((act.up, act.down)), "Reporters must be remote")
        bits[:, j, :len(act.read)] = [act.code(s) for s in groups]
    z = bits[pairs[:, 0]] - bits[pairs[:, 1]]
    # The inactive padding coordinate of a one-meter experiment is zero.
    scale = 6//(1+meters)
    A = 6*(z*z).sum(2) - scale*z.sum(2)**2
    B = active*scale*z.sum(2)
    C = active*scale*meters
    require(min(A.ravel()) >= 0 and A.max() <= 48 and
            (abs(B) <= C).all() and C.max() <= 4, "Coefficient range")
    return Game(groups, actions, pairs, A, B, C, prices, meters, bits)


def symmetric_coefficients(d, m, transfer):
    """Full participation, every proper group, d>=5, m=1,2."""
    require(d >= 5 and m in (1, 2), "Outside the dimension condition")
    edges = math.comb(d, 2)
    c = Fraction(2*m, m+1)
    return c * (Fraction(2*m, edges) if transfer else Fraction(m*edges-1, edges**2))


def symmetric_value(d, b, k):
    """Exact normalized optimum for the all-equipped symmetric theorem."""
    require(b >= 0 and 0 <= k <= 2, "Invalid budget")
    duration = min(Fraction(k, 2), Fraction(b, 36))
    transfer = min(duration, (Fraction(b) - 36*duration)/120)
    pulse = duration - transfer
    val = (pulse*symmetric_coefficients(d, 2, False) +
           transfer*symmetric_coefficients(d, 2, True))
    return val, pulse, transfer
