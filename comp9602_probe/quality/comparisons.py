"""Strong input controls, all of which may read exactly the same quality flags."""

from fractions import Fraction as Q

import numpy as np

from .model import evaluate
from .policy import probes, uniform_share


def balanced(game, x):
    """Gain and derivative for one sum column plus one balanced sign contrast.

    The two signs have total precisions s1,s2. The gain increases with s1*s2
    at fixed s1+s2, so concentrating all degradation on one sign is worst.
    """
    k, n = game.k, game.n
    if 2 * game.bad != k or not 0 <= x <= 1:
        raise ValueError("Use half budget and a share in [0,1]")
    s = k * (1 + game.eta) / 2
    mass = k**2 * game.eta
    t = x * (1 - x)
    dt = 1 - 2 * x
    num = k * n * t * (n * s + mass * x)
    den = n * (n + s) + mass * t
    slope = (
        k * n * (dt * (n * s + mass * x) + t * mass) * den - num * mass * dt
    ) / den**2
    return num / den, slope


def best_balanced(game, tol=Q(1, 10**12)):
    """Optimize only the energy split of this particular pair, not all rank-two inputs."""
    if tol <= 0:
        raise ValueError("Require a positive tolerance")
    lo, hi = Q(0), Q(1)
    while True:
        x = (lo + hi) / 2
        value, slope = balanced(game, x)
        # A supporting affine upper bound over the surviving interval.
        upper = value + max((lo - x) * slope, (hi - x) * slope)
        if upper - value <= tol:
            return x, value, upper
        if slope > 0:
            lo = x
        else:
            hi = x


def controls(game, tol=Q(1, 10**12)):
    """Plan and evaluate all controls at unit energy for even k and half budget."""
    k = game.k
    one, p = game.single()
    x = uniform_share(k, game.n, 1)
    blind_share = uniform_share(k, game.n, float(game.variance()))
    pair, gain, upper = best_balanced(game, tol)
    signs = (-1.0) ** np.arange(k)

    def experiment(y):
        return np.c_[np.sqrt(y) * np.ones(k), np.sqrt(1 - y) * signs] / np.sqrt(k)

    def record(u, f):
        return dict(probe=u, gain=float(f))

    base = {
        "single": record(np.r_[np.ones(p), np.zeros(k - p)][:, None] / np.sqrt(p), one),
        "diagonal": record(np.eye(k) / np.sqrt(k), evaluate(game, 0).gain),
        "old_pair": record(experiment(x), balanced(game, x)[0]),
        "retuned_pair": record(experiment(float(pair)), gain),
        "old_dense": record(
            probes(k, x), evaluate(game, str((k * x - 1) / (k - 1))).gain
        ),
        "same_input": record(
            probes(k, blind_share),
            evaluate(game, str((k * blind_share - 1) / (k - 1))).gain,
        ),
        "equal": record(np.ones((k, 1)) / np.sqrt(k), 0),
    }
    base["same_input"]["share"] = blind_share
    base["single"]["senders"] = p
    base["retuned_pair"].update(share=float(pair), upper=float(upper))
    for name in ("old_pair", "old_dense"):
        base[name]["share"] = x
    return base
