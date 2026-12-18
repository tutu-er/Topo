"""Worst conditional classification risk under projected variance bounds."""

from dataclasses import dataclass
from fractions import Fraction as Q
from math import sqrt

import numpy as np

from .proof import enclose, feasible, rounded, sqrt_up


def risk(distance, sigma=1.0, random=True):
    """Minimax error for two convex mean sets with this separation."""
    if sigma <= 0 or distance < 0:
        raise ValueError("Need positive noise scale and nonnegative separation")
    p = 1 / (1 + (distance / (2 * sigma)) ** 2)
    return p / 2 if random else p


def required(alpha, random):
    """Exact squared gap in noise units for an error budget alpha."""
    a = Q(str(alpha))
    if not 0 < a < Q(1, 2):
        raise ValueError("Require 0 < error budget < 1/2")
    return 4 * (1 / ((2 if random else 1) * a) - 1)


def energy_bounds(widths, n, run, alpha=0.1, random=True):
    """Outward bounds on the minimum B / sigma^2."""
    lo, hi, _ = enclose(widths, n, run)
    target = required(alpha, random)
    if lo <= 0:
        raise ArithmeticError("Need a positive separation certificate")
    return [rounded(target / hi**2, False, 10), rounded(target / lo**2, True, 10)]


def ramp(s, width):
    """Probability of declaring that a shared line exists."""
    if width == 0:
        return (np.asarray(s) > 0).astype(float)
    return np.clip(0.5 + np.asarray(s) / width, 0.0, 1.0)


def least_favorable(a, sigma=1.0):
    """Two endpoint laws. Each uses the common midpoint and one outer point."""
    if a <= 0 or sigma <= 0:
        raise ValueError("Need positive half-distance and noise scale")
    w = a + sigma**2 / a
    p = sigma**2 / (sigma**2 + a**2)
    return np.array([-w, 0.0, w]), np.array([[1 - p, p, 0.0], [0.0, p, 1 - p]])


@dataclass
class Test:
    probe: np.ndarray
    decoder: np.ndarray
    threshold: float
    width: float

    def probability(self, y):
        """Input with known local centers subtracted. Trials are columns."""
        if np.shape(y) != self.decoder.shape:
            raise ValueError("Y must have one row per meter and one column per trial")
        return float(ramp(np.sum(self.decoder * y) - self.threshold, self.width))

    def decide(self, y, rng):
        """The fresh coin must be private, independent of the observations."""
        return bool(rng.uniform() < self.probability(y))


def policy(widths, n, run, alpha=0.1, sigma=1.0, random=True):
    """Floating display of the scaled rational witness, ready for a test."""
    if not np.isfinite(sigma) or sigma <= 0:
        raise ValueError("Require a finite positive noise scale")
    lo, _, threshold = enclose(widths, n, run)
    if lo <= 0:
        raise ArithmeticError("Need a positive separation certificate")
    u, v = feasible(run)
    target = required(alpha, random)
    scale = sqrt_up(target) * Q(str(sigma)) / lo
    a = float(sigma) * sqrt(float(target)) / 2
    return Test(
        np.asarray(u * scale, float),
        np.asarray(v, float),
        float(threshold * scale),
        a + sigma**2 / a if random else 0.0,
    )


def one_trial(k, n):
    """Optimal disjoint support in the wide regime. s meters only listen."""
    s = np.arange(1, k)
    values = n * s * (k - s) / (n + s)
    i = int(np.argmax(values))
    return int(s[i]), float(np.sqrt(values[i]))
