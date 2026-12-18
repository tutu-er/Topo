"""Two probability updates for robust probing before the score is known.

The core needs only NumPy. Use solve(c, k) for a single top-k benchmark
or solve(c, beta) for given increasing concave prefix budgets. The caller
must also price the uncertainty in these budgets. See proof.game().
"""

from dataclasses import dataclass
from numbers import Integral

import numpy as np


@dataclass
class Answer:
    gram: np.ndarray  # leading block of a feasible centered Gram matrix
    price: np.ndarray  # best dual price, distinct from input costs
    pairs: np.ndarray  # best dual distribution in lexicographic pair order
    witness: np.ndarray  # inverse best response at this dual point
    lower: float
    upper: float
    steps: int
    status: str


def costs(c):
    c = np.asarray(c, dtype=float)
    if c.ndim != 1 or len(c) < 2 or not np.isfinite(c).all() or c.min() <= 0:
        raise ValueError("At least two finite positive prices required")
    return c


def full(g):
    """F g F' for F = [I; -1']."""
    a = g.sum(axis=1)
    return np.block([[g, -a[:, None]], [-a[None, :], np.array([[a.sum()]])]])


def probes(g):
    """At most m-1 rows, reconstructed without a rank relaxation."""
    u = np.linalg.cholesky(g).T
    return np.column_stack((u, -u.sum(axis=1)))


def prefix(load):
    return np.cumsum(np.sort(load)[::-1])


def score(load, rule):
    s = prefix(load)
    return s[rule - 1] if isinstance(rule, Integral) else np.max(s / rule)


def price_step(z, rule):
    """Maximize sum z_i log p_i over the support set of a score.

    z must be positive and sum to one. For a top-k norm solve a capped
    simplex. For all ranks, pool adjacent increasing block ratios. The
    budget differences are nonnegative and nonincreasing. Every zero
    denominator merges to the left because the first budget is positive.
    """
    order = np.argsort(-z, kind="stable")
    v = z[order]
    p = np.empty_like(v)
    if isinstance(rule, Integral):
        if rule == len(z):
            return np.ones_like(z)
        suffix = np.cumsum(v[::-1])[::-1]
        for j in range(rule):
            if v[j] * (rule - j) <= suffix[j]:
                p[order[:j]] = 1
                p[order[j:]] = v[j:] * (rule - j) / suffix[j]
                break
        return p

    blocks = []
    for j, (a, b) in enumerate(zip(v, np.diff(np.r_[0.0, rule]), strict=True)):
        while blocks and blocks[-1][1] * b < a * blocks[-1][2]:
            j, x, y = blocks.pop()
            a, b = a + x, b + y
        blocks.append((j, a, b))
    end = len(z)
    for start, a, b in reversed(blocks):
        p[order[start:end]] = a / b
        end = start
    return p


def symmetric(y):
    return (y + y.T) * 0.5


def root(y):
    val, q = np.linalg.eigh(symmetric(y))
    if not (np.isfinite(val).all() and val.min() > 0):
        raise ArithmeticError("Lost positive definiteness in spectral response")
    return val, q


def response(q, w, ij):
    """Return Y, its inverse and s, where Y C Y = L and s = tr(C Y)."""
    m = len(q)
    a = np.linalg.cholesky(np.diag(q[:-1]) + q[-1])
    lap = np.zeros((m, m))
    lap[ij] = -w
    lap += lap.T
    np.fill_diagonal(lap, -lap.sum(axis=1))
    lam, v = root(a.T @ lap[:-1, :-1] @ a)
    t = np.sqrt(lam)
    left = np.linalg.solve(a.T, v)
    right = a @ v
    y = symmetric((left * t) @ left.T)
    inv = symmetric((right / t) @ right.T)
    return y, inv, t.sum()


def geometric(old, y, t):
    """old #_t y, with a triangular factor in place of a symmetric root."""
    a = np.linalg.cholesky(old)
    b = np.linalg.solve(a, y)
    lam, v = root(np.linalg.solve(a, b.T).T)
    q = a @ v
    return symmetric((q * lam**t) @ q.T)


def evaluate(y, inv, c, ij):
    """Column charges and pair distances in the inverse metric."""
    d = c * np.r_[np.diag(y), y.sum()]
    a = np.pad(inv, (0, 1))
    u = a.diagonal()
    r = u[ij[0]] + u[ij[1]] - 2 * a[ij]
    if min(r.min(), d.min()) <= 0 or not np.isfinite(d.sum() + r.sum()):
        raise ArithmeticError("Invalid response")
    return d, r


def solve(c, rule, *, tol=1e-8, limit=50000, record=None, target=None):
    """Minimize one top-k sum or the maximum normalized top-k sum.

    The reported interval is floating point. proof.py independently checks
    the final matrices in exact arithmetic. Keep the best primal and dual
    iterates separately. A target can request a partial interval for screening.
    Neither a limit nor a target exit is labeled converged.
    """
    c = costs(c)
    m = len(c)
    if not (0 < tol < 1 and isinstance(limit, Integral) and limit > 0):
        raise ValueError("Invalid tolerance or step limit")
    if isinstance(rule, Integral):
        if isinstance(rule, bool) or not 1 <= rule <= m:
            raise ValueError("Invalid rank")
        initial = rule / m
    else:
        rule = np.asarray(rule, dtype=float)
        if rule.shape != (m,) or not np.isfinite(rule).all():
            raise ValueError("Expected one finite budget per rank")
        gaps = np.diff(np.r_[0.0, rule])
        if gaps[0] <= 0 or gaps.min() < 0 or np.diff(gaps).max() > 1e-13 * rule[-1]:
            raise ValueError(
                "Prefix budgets must be positive, nondecreasing and concave"
            )
        initial = 1 / rule[-1]

    ij = np.triu_indices(m, 1)
    count = len(ij[0])
    p = np.full(m, initial, dtype=float)
    w = np.full(count, 1 / count)
    lower, upper = 0.0, np.inf
    status = "limit"
    mean = None
    for step in range(1, limit + 1):
        y, inv, _ = response(c * p, w, ij)
        d, r = evaluate(y, inv, c, ij)
        # Testing G >= b b' with Y^{-1} b gives tr(CG) >= E_w[r^2].
        # This strengthens E_w[r]^2 and matches the rational check.
        price_bound = w @ (r * r)
        if price_bound > lower:
            lower = price_bound
            dual = p.copy(), w.copy(), inv
        if (value := r.max() * score(d, rule)) < upper:
            upper, gram = value, y * r.max()

        mean = y if mean is None else geometric(mean, y, 1 / step)
        a, b = evaluate(mean, np.linalg.inv(mean), c, ij)
        if (value := b.max() * score(a, rule)) < upper:
            upper, gram = value, mean * b.max()
        if record is not None:
            record(step, lower, upper)
        if not 0 < lower <= upper * (1 + 1e-10) < np.inf:
            raise ArithmeticError("Invalid gap")
        if upper <= (1 + tol) * lower:
            status = "tolerance"
            break
        if target is not None and target(lower, upper):
            status = "target"
            break
        # Summable mixing keeps inactive weights from underflowing.
        eta = (step + 1.0) ** -4
        z = p * d
        p = (1 - eta) * price_step(z / z.sum(), rule) + eta * initial
        v = w * r
        w = (1 - eta) * v / v.sum() + eta / count

    return Answer(gram, *dual, lower, upper, step, status)
