"""Exact signs for the heterogeneous junction in procedure.tex.

Run with Python 3.10 or later: python -B check_correlation_limit.py
Standard library only. All conclusions use integer or rational arithmetic.
The decimal printout is for orientation only. Group sizes are also checked
against the archived inputs in check_power_balance.py.
"""

from fractions import Fraction as Q
from itertools import product
from math import comb, prod
from collections import Counter
from functools import lru_cache

class Poly(tuple):
    """Ascending integer coefficients, with trailing zeros removed."""

    def __new__(cls, t):
        u = list(t)
        while len(u) > 1 and not u[-1]:
            u.pop()
        return tuple.__new__(cls, u)

    def __add__(self, b):
        if type(b) is int:
            return Poly([self[0]+b, *self[1:]])
        a, b = (self, b) if len(self) >= len(b) else (b, self)
        c = list(a)
        for j in range(len(b)):
            c[j] += b[j]
        return Poly(c)

    __radd__ = __add__

    def __neg__(self):
        return Poly(-a for a in self)

    def __sub__(self, b):
        return self+(-b)

    def __rsub__(self, b):
        return (-self)+b

    def __mul__(self, b):
        if type(b) is int:
            return Poly(a*b for a in self)
        c = [0]*(len(self)+len(b)-1)
        for j, u in enumerate(self):
            for k, v in enumerate(b):
                c[j+k] += u*v
        return Poly(c)

    __rmul__ = __mul__

    def d(self):
        return Poly([j*self[j] for j in range(1,len(self))] or [0])

    def at(self, x):
        y = self[-1]
        for j in range(len(self)-2,-1,-1):
            y = y*x+self[j]
        return y

    def map(self, l, r=None):
        # (q+t z)^n P((p+s z)/(q+t z)), z >= 0
        m = mapping(len(self)-1, l, r)
        return Poly(sum(a*b for a,b in zip(row,self)) for row in m)

@lru_cache(None)
def mapping(n, l, r):
    u = Poly([l.numerator, r.numerator if r is not None else 1])
    v = Poly([l.denominator, r.denominator if r is not None else 0])
    powers = [prod([u]*j+[v]*(n-j), start=Poly([1])) for j in range(n+1)]
    return tuple(tuple(x[j] if j<len(x) else 0 for x in powers) for j in range(n+1))


SIZES = ((1,3,3,3,3,4,5),(1,3,4,4,4,5,5,5),(4,4,4,4,5))
UNIQUE = tuple(sorted(set(sum(SIZES,()))))
W = sum(sum(g) for g in SIZES)

@lru_cache(None)
def ell(w):
    return Poly([1,w])


D = prod(ell(w) for w in UNIQUE)
TERMS = {w:w*w*prod(ell(a) for a in UNIQUE if a != w) for w in UNIQUE}

@lru_cache(None)
def mass(s, c):
    return D*(s*s)-ell(s)*c


def stem(group):
    return sum(TERMS[w] for w in group) if group else Poly([0])


def num(group):
    return mass(sum(group),stem(group))


A, B, O = SIZES
ta, tb, tx, tv = map(num,(A,B,A+B,A+B+O))
la, lb, lx, lv = map(ell,(sum(A),sum(B),sum(A+B),W))
base = ta+tb
shift = base*lv
joint = (la*ta+lb*tb)*tv-base*shift


def single(t, l):
    a = l*tv-shift
    return a, t*a*a, l*tv-t*lv


sa, na, da = single(ta, la)
sb, nb, db = single(tb, lb)
nx = base*base*(lx*tv-tx*lv)
dx = tx
left = Q(-1, 74)
transition = nx*db-nb*dx


def slopes(a, b):
    return a.d()*b-a*b.d()

def check_endpoints():
    # Common divisor for all raw gains after suppressing 2 theta^T Lambda theta / variance.
    # For A and B the untruncated numerator must be positive.
    assert W == 74 and sum(A) == 22 and sum(B) == 31
    for p in (D, tv, ta, tb, sa, sb, da, db, dx, joint, nx, nb*da-na*db):
        assert min(p.map(left)) > 0
    assert max(slopes(nb, db*joint).map(left)) < 0
    assert min(slopes(nx, dx*joint).map(left)) > 0
    # Monotonicity proves uniqueness. The coefficient pattern is a separate check.
    assert list(x > 0 for x in transition) == [False]*5+[True]*10
    low, high = Q(14142802883409, 10**14), Q(14142802883410, 10**14)
    assert transition.at(low) < 0 < transition.at(high)
    lower = nb.at(high)/(db.at(high)*joint.at(high))
    upper = nb.at(low)/(db.at(low)*joint.at(low))
    assert Q(57802927157773, 10**14) < lower < upper < Q(57802927157775, 10**14)
    print("Transition in", float(low), float(high), "minimum in", float(lower), float(upper))


def classes(g):
    keys = sorted(Counter(g).items())
    for z in product(*(range(k+1) for _, k in keys)):
        selected = tuple(w for x, (w, _) in zip(z, keys) for _ in range(x))
        count = prod(comb(k, x) for x, (_, k) in zip(z, keys))
        yield len(selected), sum(selected), stem(selected), count


def all_types():
    for (i, x, u, m1), (j, y, b, m2), (k, z, o, m3) in product(*(classes(g) for g in SIZES)):
        if i+j+k < 2 or i+j+k == 20:
            continue
        s = x+y+z
        t = mass(s, u+b+o)
        h = Poly([x*x+y*y, s*(x*22+y*31)])
        r = h*D-ell(s)*(la*u+lb*b)
        zeta = r*tv-t*shift
        other = ell(s)*tv-t*lv
        assert min(t.map(left)) > 0 and min(other.map(left)) > 0
        yield zeta, t*other, (x, y, z), m1*m2*m3


def dominates(p, a, low, high):
    # A nonpositive linear product gives zero gain. Otherwise the
    # difference after squaring and clearing denominators must be positive.
    return max(a.map(low, high)) <= 0 or min(p.map(low, high)) > 0


def check_all():
    excluded = n = total = 0
    for a, b, t, m in all_types():
        n += 1
        total += m
        if t in [(0, 31, 0), (22, 31, 0)]:
            assert m == 1 and min(a.map(left)) > 0
            if t[0] == 0:
                assert a*a*db == b*nb
            else:
                assert a*a*dx == b*nx
            continue
        assert dominates(nb*b-db*a*a, a, left, Q(14143, 100000))
        assert dominates(nx*b-dx*a*a, a, Q(14142, 100000), None)
        excluded += 1
    assert n == 25588 and total == 2**20-22 and excluded == n-2
    print(n, "composition classes;", total, "unions;", excluded, "strictly excluded classes")


def unequal_example():
    # Each cabinet has children of sizes 1 and 3. A fifth child lies outside both.
    sizes = (1, 3, 1, 3, 1)
    gamma = 10
    v = frozenset(range(5))
    g1, g2 = frozenset([0, 1]), frozenset([2, 3])

    def size(s):
        return sum(sizes[i] for i in s)

    def l(s):
        return 1+gamma*size(s)

    def c(s):
        return sum(Q(sizes[i]**2, 1+gamma*sizes[i]) for i in s)

    def t(s):
        return Q(size(s)**2, l(s))-c(s)

    def g(s, h):
        k = size(s & h)
        r = Q(k*(k+gamma*size(s)*size(h)), l(s)*l(h))-c(s & h)
        return (r-t(s)*t(h)/t(v))*l(h)

    def value(s):
        return max(g(s, g1)+g(s, g2), 0)**2/(t(s)*(1-t(s)/t(v)))

    candidates = {}
    for mask in product((0, 1), repeat=5):
        s = frozenset(i for i, x in enumerate(mask) if x)
        if 2 <= len(s) < 5:
            candidates[s] = value(s)
    best = max(candidates.values())
    whole = max(candidates[h] for h in (g1, g2, g1|g2))
    assert {s for s, x in candidates.items() if x == best} == {g1|{2}, g2|{0}}
    assert len(candidates) == 25 and best > whole
    print("Unequal example", best, whole, float(best), float(whole))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_endpoints()
    check_all()
    unequal_example()
