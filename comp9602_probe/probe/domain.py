"""One box/ellipsoid per fitted tree. The solver never sees a simulated line."""
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Domain:
    """lo <= x <= hi and ||A x - c|| <= radius, with a known feasible anchor."""
    lo: np.ndarray
    hi: np.ndarray
    A: np.ndarray
    c: np.ndarray
    radius: float
    anchor: np.ndarray

    def __post_init__(self):
        if (self.A.shape != (len(self.c), len(self.lo)) or self.lo.shape != self.hi.shape
                or self.anchor.shape != self.lo.shape or np.any(self.hi < self.lo)
                or not all(np.isfinite(v).all() for v in (self.lo, self.hi, self.A, self.c,
                                                           self.radius, self.anchor))):
            raise ValueError("Invalid impedance domain")
        if self.violation(self.anchor) > 0:
            raise ValueError("Invalid feasible anchor")

    def violation(self, x):
        return float(max(0., np.max(self.lo - x), np.max(x - self.hi),
                         np.linalg.norm(self.A @ x - self.c) - self.radius))

    def feasible(self, x):
        """Clip then retreat toward the interior anchor, checking the cone again."""
        if not np.all(np.isfinite(x)):
            raise ValueError("Non-finite candidate")
        y = np.clip(x, self.lo, self.hi)
        if self.c.size:
            slack = self.radius - np.linalg.norm(self.A @ self.anchor - self.c)
            margin = 2e-11 * (1 + self.radius)
            if slack < 2 * margin:
                raise ValueError("A strictly feasible score anchor is needed for numerical repair")
            excess = np.linalg.norm(self.A @ y - self.c) - self.radius
            if excess > -margin:
                step = min(1., (excess + 1.25 * margin) / (slack + excess))
                y = np.clip(y + step * (self.anchor - y), self.lo, self.hi)
        if self.violation(y) > 0:
            raise ArithmeticError("Failed cone repair")
        return y

    def linear_lower(self, g, v):
        """For every v, v'(Ax-c)-radius*||v|| <= 0 on this domain.

        Minimize the resulting affine function on the whole box. This keeps
        the full stationarity residual, even for an inaccurate dual vector.
        """
        grad = g + self.A.T @ v
        corner = np.where(grad >= 0, self.lo, self.hi)
        return float(grad @ corner - self.c @ v - self.radius * np.linalg.norm(v))


@dataclass(frozen=True)
class Design:
    """Whitened differences are F[a] @ x + shift[a] at one common x."""
    domains: tuple[Domain, ...]
    F: np.ndarray
    shift: np.ndarray
    costs: np.ndarray
    budget: float
    overlap: np.ndarray | None = None

    def __post_init__(self):
        if (self.F.shape[:2] != self.shift.shape or self.F.shape[0] != len(self.costs)
                or self.F.shape[2] != sum(len(d.lo) for d in self.domains)
                or not all(np.isfinite(v).all() for v in (self.F, self.shift, self.costs, self.budget))
                or self.budget < min(self.costs) or np.min(self.costs) < 0):
            raise ValueError("Malformed or infeasible design")

    @property
    def anchor(self):
        return np.concatenate([d.anchor for d in self.domains])

    @property
    def slices(self):
        ends = np.cumsum([0] + [len(d.lo) for d in self.domains])
        return [slice(i, j) for i, j in zip(ends, ends[1:])]

    def repair(self, x):
        return np.concatenate([d.feasible(x[s]) for d, s in zip(self.domains, self.slices)])

    def q(self, x):
        return .5 * np.sum((self.F @ x + self.shift) ** 2, axis=1)


def toy(coincident=False):
    arr = np.array
    box = Domain(arr([0.]), arr([1.]), np.empty((0, 1)), np.empty(0), 0., arr([.25]))
    F = np.sqrt(2) * arr([[[1.]], [[-1.]]])
    off = np.sqrt(2) * arr([[0.], [0. if coincident else 1.]])
    return Design((box,), F, off, arr([1., 1.]), 1.)
