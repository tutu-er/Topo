"""Two pre-set readout patterns and bounds for anonymous variance lists.

Use variances here (robust.design instead accepts standard deviations).
Rows always return in the caller's original order. No solver is required.
"""

import numpy as np

from robust import _finish, _transverse

BETA = np.sqrt(2) - 1


def directions(price, cosine, length=None, name="pattern"):
    """Make a unit-budget plan, or return None if the transverse lengths cannot close."""
    a, price = np.asarray(cosine, float), np.asarray(price, float)
    length = np.ones_like(a) if length is None else np.asarray(length, float)
    transverse = _transverse(length * np.sqrt(np.maximum(0, 1 - a * a)))
    if transverse is None:
        return None
    return _finish(np.column_stack((length * a, transverse)), price, name, 0.0)


def patterns(price, mean_cap, n=1):
    """B uses the equal-price direction. C protects a cheaper half of the inputs.

    mean_cap is the total worst variance of equally weighted rows divided by k.
    For k=2,3 only B is used. For odd k>=5, ceil(k/2) costly rows only read.
    """
    price = np.asarray(price, float)
    k = len(price)
    a = 1 / np.sqrt(1 + np.sqrt(1 + k / (n * mean_cap)))
    yield directions(price, np.full(k, a), name="B")
    if k >= 4:
        angle = np.ones(k)
        angle[np.argsort(price, kind="stable")[: k // 2]] = BETA
        yield directions(price, angle, name="C")


def two_group_bound(v, n=1):
    """Exact maximum of 1-R*/min(B,C) over r>=1, when the sufficient tests pass.

    The groups have equal sizes m>=2. Return None if the certificate is unavailable.
    This is not a test for whether individual inputs can be optimized.
    """
    v = np.asarray(v, float)
    k = v.size
    if v.ndim != 1 or k < 4 or k % 2 or not np.all(np.isfinite(v) & (v > 0)) or n < 1:
        raise ValueError("Use two groups of size m>=2, positive variances and n>=1.")
    chi = k / (n * v.mean())
    B0 = (1 + np.sqrt(1 + chi)) ** 2
    C = 2 * (chi + 2) / (1 - BETA**2)
    if not B0 < C < 2 * B0:
        return None
    rc = C / (2 * B0 - C)
    if rc > 2 or np.sort(v)[k // 2 :].mean() < 2 * v.mean() * rc / (rc + 1):
        return None
    z = 4 * rc / (rc + 1) ** 2
    ratio = ((np.sqrt(z) + np.sqrt(z + chi)) / (1 + np.sqrt(1 + chi))) ** 2
    return rc, 1 - ratio


def two_trial_witness(*, refined=False):
    """Feasible, not asserted best, for prices (2,2,2,1) and caps (1,1,9,9)."""
    b = np.array([0.7, 0.7, -0.48, -0.92] if refined else [0.7, 0.7, -0.5, -0.9])
    return _finish(np.c_[np.sqrt(1 - b**2), b], np.array([2.0, 2.0, 2.0, 1.0]), "witness", 0.0)


def fold(plan, price):
    """Try two trials. Preserve row lengths before rescaling, then refit the inputs.

    Greedy signs need not balance exactly. The final projection uses the NEW
    sum of the rows, so the gain and budget are still exactly normalized.
    """
    if plan.W.shape[1] <= 2:
        return plan
    s = plan.W.sum(axis=0)
    e = s / np.linalg.norm(s)
    x = plan.W @ e
    y = np.linalg.norm(plan.W - np.outer(x, e), axis=1)
    total = 0.0
    for i in np.argsort(-y, kind="stable"):
        if total > 0:
            y[i] = -y[i]
        total += y[i]
    return _finish(np.column_stack((x, y)), np.asarray(price), "fold", plan.lower)
