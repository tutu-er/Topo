"""Closed design and the best projected diagonal comparator, with exact checks."""

from fractions import Fraction as Q

import numpy as np

from .design import prefix
from .proof import charges, qarray, require


def diagonal(c):
    """Project orthogonal columns off their sum. Only two prices are used."""
    c = qarray(c)
    m = len(c)
    i, j = sorted(range(m), key=lambda u: -c[u])[:2]
    r = max(Q(1, 2), c[j] / c[i])
    t = np.full(m, 1 + 1 / r, dtype=object)
    t[i] = 1 + r
    x = np.diag(t) - np.outer(t, t) / sum(t)
    d, scale = charges(c, x[:-1, :-1])
    require(scale == 1, "The diagonal design must have unit separation")
    return x, d


def leaves(n, x):
    """Energy of each of the n other players at energy x of the costliest."""
    return (x + (n - 1) ** 2 * x / (x - 1)) / n**2


def tuned(data, steps=60):
    """Bracket the best projected diagonal rule by scalar convex bisection.

    Use the exact upper benchmark envelope for the lower bound, and the
    certified benchmark lower bounds to assess the returned design.
    """
    c = data.c
    n = len(c) - 1
    i = max(range(n + 1), key=lambda j: c[j])
    if n == 1:
        return Q(1), c.copy(), Q(1)

    # For fixed x, the top k either includes the distinguished player
    # plus k-1 others or the k largest of the others.
    tail = [Q(0), *prefix(np.delete(c, i))]
    terms = []
    for k, b in enumerate(data.high, 1):
        terms.append((c[i] / b, tail[k - 1] / b))
        if k <= n:
            terms.append((Q(0), tail[k] / b))
    left, right = Q(1), Q(2 * n, n + 1)
    for _ in range(steps):
        x = (left + right) / 2
        y = leaves(n, x)
        a, b = max(terms, key=lambda ab: ab[0] * x + ab[1] * y)
        slope = a + b * (1 - (n - 1) ** 2 / (x - 1) ** 2) / n**2
        if slope < 0:
            left = x
        else:
            right = x
    # x increases, y decreases. This gives a lower bound on the whole
    # remaining interval and handles a minimizer right at equal energy.
    y = leaves(n, right)
    lower = max(a * left + b * y for a, b in terms)
    d = c * y
    d[i] = right * c[i]
    return lower, d, right


def comparisons(data):
    """Each row reports performance relative to all clairvoyant benchmarks."""
    c = data.c
    n = len(c) - 1
    _, algebra = diagonal(c)
    lb, trial, x = tuned(data)
    loads = {
        "equal": c * Q(2 * n, n + 1),
        "peak": data.ranks[0].charge,
        "total": data.ranks[-1].charge,
        "formula": algebra,
        "tuned": trial,
        "ends": data.ends.charge,
        "joint": data.joint.charge,
    }
    rows = {}
    for name, d in loads.items():
        s = prefix(d)
        rows[name] = dict(
            loads=d,
            low=s / data.high,
            high=s / data.low,
            lo=max(s / data.high),
            hi=max(s / data.low),
        )
    rows["tuned"]["lo"] = lb
    rows["tuned"]["x"] = x
    rows["joint"]["lo"] = data.joint.lower
    for row in rows.values():
        require(1 - Q(1, 10**6) <= row["lo"] <= row["hi"], "Ratio outside range")
        require(row["hi"] / row["lo"] <= 1 + Q(1, 10**6), "Imprecise comparison")
        require(data.joint.lower <= row["hi"], "Baseline violates optimum")
    return rows
