"""Price-aware comparison policies. Every candidate pays the same unit budget."""

import numpy as np

from robust import _finish, sorted_bound
from strategies import directions, patterns


def fixed_lengths(case, length, name):
    """Best angles for prescribed relative row lengths if the polygon closes."""
    p, row = 1 / case.price, np.asarray(length, float)
    P, M = p.sum(), case.support(row * row)
    lo, hi = 0.0, max(p / row)
    for _ in range(55):
        t = (lo + hi) / 2
        a = np.minimum(1.0, t * row / p)
        F = a @ row
        if P - p @ (a * a) > t * F * (1 + case.g * F * F / M):
            lo = t
        else:
            hi = t
    return directions(case.price, a, row, name)


def prefixes(case):
    """Sort by mean variance / price. Optimize weights for EVERY prefix of readers.

    The adversary for a fixed reader set minimizes sum_i 1/q_i on those rows.
    The level q_i/sqrt(extra_i) is common on all unsaturated rows. Bisection
    below evaluates all prefixes together; this benchmark uses O(k^2) memory.
    """
    idx = np.argsort(case.mean / case.price, kind="stable")
    tail = (1 / case.price[idx])[::-1].cumsum()[::-1][1:]
    prec = (1 / case.mean[idx]).cumsum()[:-1]
    nominal = (case.g + 1 / prec) / tail
    if case.extra is None:
        j = np.arange(1, case.k)
        risks = (case.g + np.sort(case.base)[::-1].cumsum()[:-1] / (j * j)) / tail
    else:
        v, d = case.base[idx], case.extra[idx]
        mask = np.tri(case.k - 1, case.k, dtype=bool)
        lo, hi = np.zeros(case.k - 1), np.full(case.k - 1, np.max((v + d) / np.sqrt(d)))
        for _ in range(55):
            mid = (lo + hi) / 2
            shock = np.clip((mid[:, None] * np.sqrt(d) - v) / d, 0.0, 1.0)
            short = (shock * mask).sum(axis=1) < case.count
            lo, hi = np.where(short, mid, lo), np.where(short, hi, mid)
        q = v + d * shock
        risks = (case.g + 1 / (mask / q).sum(axis=1)) / tail
    read = np.zeros(case.k, dtype=bool)
    read[idx[: np.argmin(risks) + 1]] = True
    w = case.reader_weights(read)
    robust = _finish(w[:, None], case.price, "prefix", 0.0)
    if not np.isclose(case.risk(robust.W), min(risks), rtol=1e-9, atol=1e-13):
        raise ArithmeticError("Check the single-trial saddle point")
    read[:] = False
    read[idx[: np.argmin(nominal) + 1]] = True
    mean = _finish((read / case.mean)[:, None], case.price, "mean-prefix", 0.0)
    return robust, mean


def screen(case):
    """Return feasible plans for two fixed patterns, an enhanced menu and mean design.

    The last plan comes with a bound on minimum mean risk. If the sorted
    known-cap bound cannot be realized, the best mean prefix gives an upper bound.
    """
    mu = case.support(np.ones(case.k)) / case.k

    def value(q):
        return case.risk(q.W)

    pair = min(patterns(case.price, mu, case.n), key=value)
    single, nominal = prefixes(case)
    lengths = {"equal": np.ones(case.k)}
    if case.extra is not None:
        lengths.update(
            base=1 / case.base,
            rms=1 / np.sqrt(case.base),
            exposure=1 / np.sqrt(case.extra),
            average=1 / case.mean,
            average_root=1 / np.sqrt(case.mean),
            upper=1 / (case.base + case.extra),
        )
    candidates = [pair, single, nominal]
    for name, length in lengths.items():
        plan = fixed_lengths(case, length, name)
        if plan is not None:
            candidates.append(plan)
    lb, fixed = sorted_bound(case.mean, case.price, case.g)
    if fixed is not None:
        nominal = fixed
        candidates.append(fixed)
    return pair, single, min(candidates, key=value), nominal._replace(lower=lb)
