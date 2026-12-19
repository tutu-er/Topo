"""Reproduce the 32-meter proofs using rational outward bounds and no optimization solver.

All sums, inequalities and endpoints below are rational. A provisional float
chooses a bounding interval or a tangent. The code checks inclusion of each
grid value raised to power 31. Any tangent parameter in [0,1] is valid.
"""

from fractions import Fraction as F
from math import isqrt, sqrt
from pathlib import Path

from many import instance, write

SCALE = 10**18


class Interval:
    """Small outward-rounded intervals on a fixed grid of rational endpoints."""

    def __init__(self, lo, hi=None):
        if isinstance(lo, Interval):
            self.lo, self.hi = lo.lo, lo.hi
            return
        hi = lo if hi is None else hi
        self.lo = F((F(lo) * SCALE) // 1, SCALE)
        self.hi = F(-((-F(hi) * SCALE) // 1), SCALE)
        assert self.lo <= self.hi

    def __add__(self, other):
        o = Interval(other)
        return Interval(self.lo + o.lo, self.hi + o.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        o = Interval(other)
        vals = [x * y for x in (self.lo, self.hi) for y in (o.lo, o.hi)]
        return Interval(min(vals), max(vals))

    __rmul__ = __mul__

    def __truediv__(self, other):
        o = Interval(other)
        assert o.lo > 0
        return self * Interval(1 / o.hi, 1 / o.lo)

    def __rtruediv__(self, other):
        return Interval(other) / self

    def sqrt(self):
        assert self.lo >= 0
        a = isqrt((self.lo * SCALE**2) // 1)
        b = isqrt((self.hi * SCALE**2) // 1)
        return Interval(F(a, SCALE), F(b + 1, SCALE))

    def square(self):
        assert self.lo >= 0
        return self * self

    def inside(self, lo, hi):
        assert F(lo) < self.lo <= self.hi < F(hi), (lo, hi, float(self.lo), float(self.hi))


def grid(items, factor=1):
    result = {}
    for rank, i in enumerate(sorted(range(32), key=items.__getitem__)):
        mid = F.from_float(float(items[i]))
        u = Interval(mid - F(1, 10**13), mid + F(1, 10**13))
        assert u.lo > 0 and u.lo**31 <= factor**31 * 9**rank <= u.hi**31
        result[i + 1] = u
    return result


case = instance(32, 8, 96020, "shuffled")
k, b, d = grid(case.price), grid(case.base), grid(case.extra, 2)
p = {i: 1 / k[i] for i in k}
G = F(1, 8)
MIX = {5, 6, 7, 12, 13, 14, 16, 17, 18}
READ = {15, 20, *range(23, 32)}
MOVE = set(k) - MIX - READ - {32}
WIN = {5, *range(12, 19), 20, *range(23, 33)}


def joint():
    # The budget identity is A*rho + B*sigma = C. Verify a root by
    # signs at both ends, then check every inequality for the proposed roles.
    A = sum(k[i] / d[i] for i in MIX)
    B = sum(1 / d[i].sqrt() for i in READ)
    C = 8 + sum(b[i] / d[i] for i in MIX | READ)
    H0 = sum(p[i] for i in MOVE | MIX)

    def terms(s):
        r = (C - B * s) / A
        D = C / s.square() + 1 / b[32]
        H = H0 - A * (r / s).square()
        return r, D, H, H - r * D * (1 + G * D)

    s = Interval("2.12292628204", "2.12292628207")
    assert terms(Interval(s.lo))[-1].hi < 0 < terms(Interval(s.hi))[-1].lo
    r, D, H, _ = terms(s)
    risk = (G + 1 / D) / H
    risk.inside("0.0460616128", "0.0460616129")
    cut = 1 / (H * (D * s).square())
    for i in MOVE:
        assert (r * k[i]).hi < b[i].lo
    assert (s * d[32].sqrt()).hi < b[32].lo and b[32].hi < (r * k[32]).lo
    for i in MIX | READ:
        a, v = r * k[i], s * d[i].sqrt()
        if i in MIX:
            assert a.hi < v.lo
            q = a
        else:
            assert v.hi < a.lo
            q = v
        ((q - b[i]) / d[i]).inside("0.134", "0.913")

    # Distinct optimal moments are impossible: strict convexity fixes D,
    # strict role inequalities fix the pure rows, and the 20 fractional
    # multipliers force a common exposure fixed by any pure reader in READ.
    lengths = {}
    for i in sorted(MIX):
        c = (r * k[i] / (s * d[i].sqrt())).square()
        lengths[i] = (cut * (1 - c) / d[i]).sqrt()
    assert 2 * max(u.hi for u in lengths.values()) < sum(lengths.values()).lo
    residuals = [(Interval(0), ())]
    for i, u in lengths.items():
        residuals = [
            (x + sign * u, neg + ((i,) if sign < 0 else ()))
            for x, neg in residuals
            for sign in ((1,) if i == 5 else (1, -1))
        ]
    assert len(residuals) == 256
    assert all(x.hi < -F("0.0001137") or x.lo > F("0.0001137") for x, _ in residuals)
    delta, negative = min(residuals, key=lambda row: abs(row[0].lo))
    assert negative == (6, 7, 14, 18)
    delta.inside("0.00011376", "0.00011377")
    # Reproject about (sqrt(t),delta). Normalization divides variance by 1+B2*delta^2.
    B2 = sum(p[i] for i in MOVE) + sum(p.values()) - H - 2 * r * D
    folded = (risk + G * delta.square()) / (1 + B2 * delta.square())
    loss = 100 * (1 - risk / folded)
    loss.inside("0.0000046", "0.0000048")
    return dict(
        rho=r,
        sigma=s,
        D=D,
        H=H,
        cutoff=cut,
        joint=risk,
        delta=delta,
        two=folded,
        two_residual_pct=loss,
        **{f"length_{i}": u for i, u in lengths.items()},
    )


def fixed_risk(read):
    # Every reader except 32 is interior. Check this before using the formula.
    active = read - {32}
    B = sum(1 / d[i].sqrt() for i in active)
    C = 8 + sum(b[i] / d[i] for i in active)
    s = C / B
    for i in active:
        ((s * d[i].sqrt() - b[i]) / d[i]).inside(0, 1)
    assert (s * d[32].sqrt()).hi < b[32].lo
    D = B.square() / C + 1 / b[32]
    H = sum(p[i] for i in set(k) - read)
    return (G + 1 / D) / H


def competitor_bound(small, N=200):
    """Bound H+rho*D for all reader sets other than WIN, including the continuum of y.

    For <=18 readers, take the 18 largest positive scores or fewer. For >=19,
    any different set must include a row outside WIN. If WIN wins the sort,
    add the strongest outsider, optionally dropping the weakest insider.
    """
    r = F("1.527285") if small else F("1.368077")
    P = sum(x.hi for x in p.values())
    worst = F(0)

    def evaluate(y, theta, inv):
        scores = {i: r * (inv[i] + y * theta[i]) - p[i].hi for i in p}
        ids = sorted(scores, key=scores.get, reverse=True)
        if small:
            total = sum(max(0, scores[i]) for i in ids[:18])
        else:
            chosen = {i for j, i in enumerate(ids) if j < 19 or scores[i] > 0}
            total = sum(scores[i] for i in chosen)
            if chosen == WIN:
                total += scores[ids[19]] - min(0, scores[ids[18]])
        return P + total - 8 * r * y

    for j in range(2 * N + 1):
        # A feasible v gives the affine majorant f_i(y) <= 1/(b_i+d_i*v)+y*v.
        # The sum after maximization over subsets is convex. Check both ends.
        # The final interval y>=4 uses v=0, and the bound decreases there.
        tail = j == 2 * N
        theta, inv = {}, {}
        for i in p:
            v = (
                0
                if tail
                else (sqrt(float(d[i].lo)) * N / (j + 0.5) - float(b[i].lo)) / float(d[i].lo)
            )
            theta[i] = F(round(max(0, min(1, v)) * 10**9), 10**9)
            assert 0 <= theta[i] <= 1
            inv[i] = 1 / (b[i].lo + d[i].lo * theta[i])
        for end in (j,) if tail else (j, j + 1):
            worst = max(worst, evaluate(F(end**2, N**2), theta, inv))
    bound = Interval(worst)
    return r * ((1 + (1 + G * bound / r).sqrt()) / bound).square()


def certificate():
    result = joint()
    one = fixed_risk(WIN)
    one.inside("0.0483282216", "0.0483282217")
    other = [competitor_bound(small) for small in (True, False)]
    assert min(x.lo for x in other) > one.hi
    result.update(
        one=one,
        other_at_most_18=other[0],
        other_at_least_19=other[1],
        joint_saving_pct=100 * (1 - result["joint"] / one),
    )
    return result


if __name__ == "__main__":
    result = certificate()
    print("Certified all one-trial competitors, 20 ties and 256 transverse sign choices.")
    for name, u in result.items():
        print(name, float(u.lo), float(u.hi))
    write(
        Path(__file__).with_suffix(".csv"),
        [dict(quantity=n, lower=str(u.lo), upper=str(u.hi)) for n, u in result.items()],
    )
