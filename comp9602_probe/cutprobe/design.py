"""A robust probe allocation. The main loop needs only SciPy/HiGHS and a global cut.

x[a] is a fraction of the total squared kW budget. The squared amplitude
equals x[a] for a solo, x[a]/2 at each end for an exchange. The LP floats
are proposals. Reprice the returned simplexes exactly, separately from
the solver's stopping tolerances.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from time import perf_counter

import numpy as np
from scipy.optimize import linprog


@dataclass(frozen=True)
class Menu:
    n: int
    solos: tuple
    edges: tuple

    def __post_init__(self):
        if not (
            isinstance(self.n, int)
            and self.n >= 2
            and self.size > 0
            and len(set(self.solos)) == len(self.solos)
            and set(self.solos) <= set(range(self.n))
            and all(0 <= i < j < self.n for i, j in self.edges)
            and len(set(self.edges)) == len(self.edges)
        ):
            raise ValueError("Use at least two controls and distinct valid actions")

    @property
    def size(self):
        return len(self.solos) + len(self.edges)

    @property
    def labels(self):
        return [str(i + 1) for i in self.solos] + [
            f"{i + 1}-{j + 1}" for i, j in self.edges
        ]

    def profiles(self):
        eye = np.eye(self.n)
        return np.array(
            [eye[i] for i in self.solos]
            + [(eye[i] - eye[j]) / np.sqrt(2) for i, j in self.edges]
        )


def path(n, *, close=False, solos=None):
    return Menu(
        n,
        tuple(range(n)) if solos is None else tuple(solos),
        tuple((i, i + 1) for i in range(n - 1))
        + (((0, n - 1),) if close and n > 2 else ()),
    )


def simplex(x):
    """Encode a feasible continuous allocation in rational arithmetic."""
    if not np.isfinite(x).all():
        raise ValueError("Nonfinite proposal")
    a = tuple(max(0, int(round(float(v) * (1 << 42)))) for v in x)
    total = sum(a)
    if total == 0:
        raise ValueError("No positive mass")
    return tuple(Q(v, total) for v in a)


def global_cut(matrix):
    """Dense Stoer-Wagner contraction. Integer capacities allow exact zero cuts."""
    a = [row[:] for row in matrix]
    v = list(range(len(a)))
    bag = [1 << i for i in v]
    best = None
    while len(v) > 1:
        score = {i: 0 for i in v}
        last = None
        for _ in range(len(v)):
            j = max(score, key=score.get)
            weight = score.pop(j)
            if not score:
                if best is None or weight < best[0]:
                    best = (weight, bag[j])
                v.remove(j)
                bag[last] |= bag[j]
                for i in v:
                    if i != last:
                        a[i][last] = a[last][i] = a[i][last] + a[i][j]
                break
            last = j
            for i in score:
                score[i] += a[j][i]
    return best


@dataclass(frozen=True)
class Cut:
    mask: int
    b: Q

    def row(self, menu):
        if not (0 < self.mask < (1 << menu.n) - 1 and 0 <= self.b <= 1):
            raise ValueError("Invalid separating instance")
        bit = [(self.mask >> i) & 1 for i in range(menu.n)]
        return tuple(
            [(bit[i] - self.b) ** 2 for i in menu.solos]
            + [Q(bit[i] ^ bit[j], 2) for i, j in menu.edges]
        )

    def value(self, menu, x):
        return sum(v * w for v, w in zip(self.row(menu), x, strict=True))


def worst(menu, x, width=Q(1, 2)):
    """Exact most confusable pair for any common trunk interval.

    For widths below half a line unit the formula changes. The optional
    small-case diagnostic enumerates subsets there, never pairs or impedances.
    """
    from math import lcm

    if len(x) != menu.size or min(x) < 0 or sum(x) != 1 or width < 0:
        raise ValueError("Invalid normalized effort or width")
    if not all(isinstance(v, (int, Q)) for v in x):
        raise ValueError("Use simplex() to normalize a floating-point proposal")
    if width < Q(1, 2):
        return narrow(menu, x, Q(width))
    den = lcm(*(v.denominator for v in x))
    effort = [int(v * den) for v in x]
    p = [0] * menu.n
    for i, v in zip(menu.solos, effort):
        p[i] = v
    P = sum(p)
    # Common denominator 2*den*max(P,1).
    a = [[2 * u * v for v in p] for u in p]
    for i in range(menu.n):
        a[i][i] = 0
    for (i, j), v in zip(menu.edges, effort[len(menu.solos) :], strict=True):
        a[i][j] += v * max(P, 1)
        a[j][i] = a[i][j]
    weight, mask = global_cut(a)
    u = sum(v for i, v in enumerate(p) if (mask >> i) & 1)
    if u * 2 > P:
        mask = ((1 << menu.n) - 1) ^ mask
        u = P - u
    cut = Cut(mask, Q(u, max(P, 1)))
    value = Q(weight, 2 * den * max(P, 1))
    if value != cut.value(menu, x):
        raise ArithmeticError("Wrong orientation or capacity")
    return value, cut


def narrow(menu, x, width):
    P = sum(x[: len(menu.solos)])

    def at(mask):
        u = sum(v for i, v in zip(menu.solos, x) if (mask >> i) & 1)
        h = Cut(mask, min(u / P, width) if P else Q(0))
        return h.value(menu, x), h

    return min((at(j) for j in range(1, (1 << menu.n) - 1)), key=lambda r: r[0])


def upper(menu, certificate):
    """Weighted cuts bound every allocation, including unqueried ones."""
    if (
        not certificate
        or any(q < 0 for _, q in certificate)
        or sum(q for _, q in certificate) != 1
    ):
        raise ValueError("A probability mixture of affine bounds is required")
    coeff = [Q(0)] * menu.size
    for h, q in certificate:
        coeff = [a + q * r for a, r in zip(coeff, h.row(menu), strict=True)]
    return max(coeff)


@dataclass
class Solution:
    x: tuple
    lower: Q
    upper: Q
    active: tuple
    trace: list
    seconds: float
    elapsed: list


def solve(menu, tol=1.0e-7, limit=2000, width=Q(1, 2)):
    """Constraint generation with a global-cut oracle and a certified bracket."""
    if tol <= 0 or limit < 1 or width < 0:
        raise ValueError("Bad solve settings")
    start = perf_counter()
    width = min(Q(width), Q(1, 2))
    cuts = [Cut(1 << i, width) for i in range(menu.n)]
    rows = [tuple(map(float, h.row(menu))) for h in cuts]
    a = menu.size
    lo, hi, history, elapsed = -1, 2, [], []
    for k in range(1, limit + 1):
        lp = linprog(
            np.r_[np.zeros(a), -1.0],
            np.column_stack((-np.array(rows), np.ones(len(rows)))),
            np.zeros(len(rows)),
            [np.r_[np.ones(a), 0.0]],
            [1.0],
            bounds=[(0, None)] * a + [(None, None)],
            method="highs-ds",
            options={
                "primal_feasibility_tolerance": 1.0e-9,
                "dual_feasibility_tolerance": 1.0e-9,
            },
        )
        if not lp.success:
            raise ArithmeticError(lp.message)
        mix = simplex(-lp.ineqlin.marginals)
        cert = tuple((c, q) for c, q in zip(cuts, mix, strict=True) if q)
        bound = upper(menu, cert)
        x = simplex(lp.x[:a])
        value, cut = worst(menu, x, width)
        if bound < hi:
            hi, proof = bound, cert
        if value > lo:
            lo, incumbent = value, x
        if hi < lo:
            raise ArithmeticError("Invalid LP or cut certificate")
        history.append(
            dict(
                step=k,
                rows=len(rows),
                pivots=lp.nit,
                lp=float(-lp.fun),
                lower=float(lo),
                upper=float(hi),
                value=float(value),
                side=cut.mask,
                b=float(cut.b),
            )
        )
        elapsed.append(perf_counter() - start)
        if hi - lo <= tol:
            return Solution(incumbent, lo, hi, proof, history, elapsed[-1], elapsed)
        if cut in cuts:
            raise ArithmeticError(f"Stall with gap {float(hi - lo)}")
        cuts.append(cut)
        rows.append(tuple(map(float, cut.row(menu))))
    raise ArithmeticError(f"Round limit {limit}, gap {float(hi - lo)}")
