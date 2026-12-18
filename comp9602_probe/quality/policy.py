"""Recover nonnegative physical inputs and score the whole meter record."""

from dataclasses import dataclass
from math import isfinite, sqrt

import numpy as np

from .model import Game, Solution, required


def probes(k, share):
    """Unit-energy symmetric square root. No time grid or rounding."""
    if k < 2 or not 1 / k - 1e-15 <= share <= 1:
        raise ValueError("Invalid common-mode share")
    q = np.ones((k, k)) / k
    return sqrt(share) * q + sqrt((1 - share) / (k - 1)) * (np.eye(k) - q)


def uniform_share(k, n, variance):
    return 1 - 1 / (1 + sqrt(1 + k / (n * variance)))


def weights(game, flags):
    w = np.asarray(flags, float)
    if w.shape != (game.k,) or not np.isfinite(w).all():
        raise ValueError("Pass one finite precision per inside meter")
    floor = float(game.eta)
    if (w < floor - 1e-14).any() or (w > 1 + 1e-14).any() or (w <= 0).any():
        raise ValueError("Flag outside the precision interval")
    if np.sum(1 - w) > game.bad * (1 - floor) + 1e-13 * game.k:
        raise ValueError("The quality budget is exceeded")
    return w


def residual(u, w, n, rho):
    """Location of the closest pair for exchangeable inputs and the given weights.

    The formula allows interior quality reports. Reference weights are one.
    """
    k = len(w)
    total = n + w.sum()
    denom = total - (1 - rho) * w
    d = n * (1 + (k - 1) * rho) / (1 - rho * np.sum(w / denom)) / denom
    diff = np.vstack((u.sum(axis=0) - d[:, None] * u, np.zeros((n, u.shape[1]))))
    full = np.r_[w, np.ones(n)]
    diff -= (full @ diff) / total
    return d, diff


@dataclass(frozen=True)
class Decoder:
    probe: np.ndarray
    score: np.ndarray
    distance: float
    width: float
    fit: np.ndarray

    @property
    def threshold(self):
        return self.distance / 2

    def probability(self, y):
        """Each column is a trial. Raw local responses cancel in the score."""
        y = np.asarray(y, float)
        if y.shape != self.score.shape or not np.isfinite(y).all():
            raise ValueError("The observed meter record has the wrong shape or entries")
        s = np.sum(self.score * y) - self.threshold
        return float(np.clip(0.5 + s / self.width, 0, 1))

    def decide(self, y, rng):
        """Use a fresh private draw independent of both noise and quality."""
        return bool(rng.uniform() < self.probability(y))


@dataclass(frozen=True)
class Plan:
    game: Game
    share: float
    energy: float
    sigma: float
    blind: bool

    @classmethod
    def tagged(cls, solution: Solution, alpha=0.1, sigma=1.0):
        if not isfinite(sigma) or sigma <= 0:
            raise ValueError("Require a positive noise scale")
        b = float(solution.energy(alpha)[1]) * sigma**2
        return cls(solution.game, float(solution.last.best.share), b, sigma, False)

    @classmethod
    def untagged(cls, game: Game, alpha=0.1, sigma=1.0):
        game.pooled()  # Check that the exact blind guarantee applies.
        return cls.fixed_score(game, alpha, sigma)

    @classmethod
    def fixed_score(cls, game: Game, alpha=0.1, sigma=1.0):
        """Optimal precomputed linear score even with arbitrary late recalibration.

        The completing rule needs no flags. This claim holds for every budget,
        including cases without an exact result for general untagged rules.
        """
        if not isfinite(sigma) or sigma <= 0:
            raise ValueError("Require a positive noise scale")
        v = float(game.variance())
        x = uniform_share(game.k, game.n, v)
        gain = (game.k * (1 - x)) ** 2 / v
        return cls(game, x, float(required(alpha)) * sigma**2 / gain, sigma, True)

    @property
    def inputs(self):
        # Set before any flags are read.
        return sqrt(self.energy) * probes(self.game.k, self.share)

    def decode(self, flags=None):
        g = self.game
        if self.blind:
            if flags is not None:
                raise ValueError("An untagged rule cannot read the flags")
            w = np.full(g.k, 1 / float(g.variance()))
        else:
            if flags is None:
                raise ValueError("Supply the reported precision vector")
            w = weights(g, flags)
        u = self.inputs
        rho = (g.k * self.share - 1) / (g.k - 1)
        d, delta = residual(u, w, g.n, rho)
        v = np.r_[w, np.ones(g.n)][:, None] * delta
        distance = sqrt(np.sum(v * delta))
        v /= distance
        a = distance / 2
        return Decoder(u, v, distance, a + self.sigma**2 / a, d)
