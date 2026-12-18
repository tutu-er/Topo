"""Check the probability claim independently of the matrix optimization."""

from math import sqrt

import numpy as np
from scipy.optimize import linprog
from scipy.special import ndtr
from scipy.integrate import quad

from .risk import least_favorable, ramp


def discrete_adversary(mean, score, width):
    """Maximize conditional error on a finite grid by a distribution LP."""
    err = ramp(score, width)
    if mean > 0:
        err = 1 - err
    lp = linprog(
        -err,
        A_eq=np.vstack((np.ones_like(score), score)),
        b_eq=[1, mean],
        A_ub=[(score - mean) ** 2],
        b_ub=[1],
        method="highs",
    )
    if not lp.success:
        raise ArithmeticError(lp.message)
    return dict(
        error=float(-lp.fun),
        atoms=[(float(x), float(p)) for x, p in zip(score, lp.x) if p > 1e-10],
    )


def check_rules():
    support = np.arange(-240, 241) / 20
    q = {
        name: [discrete_adversary(s * 2, support, width) for s in (-1, 1)]
        for name, width in [("hard", 0), ("private", 2.5)]
    }
    np.testing.assert_allclose(
        [max(row["error"] for row in q[k]) for k in ("hard", "private")],
        [0.2, 0.1],
        rtol=0,
        atol=1e-10,
    )
    # The same tests with a known Gaussian law. No adversarial refitting here.
    q["gaussian"] = dict(
        hard=float(ndtr(-2)),
        private=quad(lambda t: ndtr(t - 2), -1.25, 1.25)[0] / 2.5,
    )
    return q


def adversarial_pair(test, d, common_local):
    """Realize the two worst laws in the complete meter-by-trial space."""
    k, m = len(d), len(test.decoder)
    u = test.probe
    base = np.zeros_like(test.decoder)
    base[:k] = common_local[:, None] * u
    y0, y1 = base.copy(), base.copy()
    y0[:k] += d[:, None] * u / 2
    y1[:k] += u.sum(axis=0) - d[:, None] * u / 2
    # Pick the two allowed common offsets so their difference is centered.
    y1 -= (y1 - y0).mean(axis=0)
    mid = (y0 + y1) / 2
    a = np.linalg.norm(y1 - y0) / 2
    axis = (y1 - y0) / (2 * a)
    s, p = least_favorable(a)
    atoms = mid + s[:, None, None] * axis
    labels = np.array([test.probability(y) for y in atoms])
    errors = [p[0] @ labels, p[1] @ (1 - labels)]
    noise_check = []
    for y, prob in zip((y0, y1), p):
        noise = (atoms - y).reshape(3, m * u.shape[1])
        np.testing.assert_allclose(prob @ noise, 0, atol=2e-12)
        covariance = (noise.T * prob) @ noise
        eigen = np.linalg.eigvalsh(covariance)
        np.testing.assert_allclose(eigen[-1], 1, atol=2e-12, rtol=0)
        np.testing.assert_allclose(eigen[:-1], 0, atol=2e-12)
        noise_check.append(float(eigen[-1]))
    if max(abs(x - 0.10) for x in errors) > 5e-9:
        raise ArithmeticError("Bad conditional error under a least-favorable pair")
    return dict(
        half_distance=a,
        support=s,
        laws=p,
        decision_probabilities=labels,
        conditional_errors=errors,
        max_variances=noise_check,
    )


def benchmarks(k, n):
    """Bare-history analytic comparison, in units of sigma squared."""
    a = sqrt(n / (k + n))
    t = a * k / (1 + a)
    s = max(range(1, k), key=lambda j: n * j * (k - j) / (n + j))
    return dict(
        listen=s,
        distance=t,
        one_energy=16 * (n + s) / (n * s * (k - s)),
        optimal_energy=16 / t**2,
        deterministic_energy=36 / t**2,
        silent_share=a / (1 + a),
    )
