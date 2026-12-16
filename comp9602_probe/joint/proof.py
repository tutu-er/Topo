"""Reconstruct certificates over the reals from approximate solver output.

Only quantized witnesses, integer action sums and a rational error target
are trusted by verify(). Normal tails use the integrated Taylor bounds of
the earlier experiment. Density bounds use a short alternating series
followed by repeated squaring. No solver dual value enters a certificate.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, lcm
from statistics import NormalDist

import numpy as np

from multi.algebra import require
from multi.reliability_check import Q, S, LOW, HIGH, UNIT, cdf
from multi.solve import WEIGHT, as_lower, as_upper
from .balance import Decisions
from .design import Cut


D = 1 << 36    # shift and reference lengths
W = 1 << 46    # upper LP prices, row masses, rate coefficients
L = 10**28     # relative per-tree weights
E = 96*UNIT    # 2 N G(1)


def divup(a, b):
    require(b > 0, "Denominator")
    return -((-a)//b)


def integers(a):
    return list(map(int, a))


@lru_cache(maxsize=64)
def quantile(eps):
    """Two proven endpoints for the positive normal-tail quantile."""
    goal = F(str(eps))
    a = int(-NormalDist().inv_cdf(float(goal))*Q)
    require(cdf(-a+3)[0] >= goal*S >= cdf(-a-3)[1], "Quantile outside enclosure")
    return F(a-3, Q), F(a+3, Q)


@lru_cache(maxsize=50000)
def normal(z):
    """Q(z/Q) and phi(z/Q) in multiples of 1/S. z is a nonnegative integer."""
    require(z >= 0 and type(z) is int, "Invalid tangent")
    if z >= 8*Q:
        return 0, cdf(-8*Q)[1], 0, normal(8*Q-1)[3]
    # e^(-z^2/(2Q^2)) = (e^(-z^2/(128 Q^2)))^64.
    # Each odd partial sum is below the exponential and the preceding
    # even sum is above it, by Taylor's theorem.
    lo = hi = a = b = S
    for k in range(1, 30):
        a = a*z*z//(128*Q*Q*k)
        b = divup(b*z*z, 128*Q*Q*k)
        if k % 2:
            lo -= b
            if k < 29:
                hi -= a
        else:
            lo += a
            hi += b
    for _ in range(6):
        lo, hi = lo**2//S, divup(hi**2, S)
    return (*cdf(-z), lo*LOW//S, divup(hi*HIGH, S))


def exact_values(p, n):
    """Compute all F with no floating point, for masses n/sum(n)."""
    n = integers(n)
    m = lcm(*map(int, p.mult))
    v = np.array([x*(m//int(d)) for x, d in zip(n, p.mult, strict=True)], dtype=object)
    c = int(p.sc @ np.array(n, dtype=object))*m
    a, b = p.sa @ v, p.sb @ v
    require(c >= 0 and (c or all(x == 0 for x in b)), "Missing trunk denominator")
    c = max(c, 1)
    den = 3*m*c*sum(n)
    return [F(int(x)*c-int(y)**2, den) for x, y in zip(a, b, strict=True)]


def margins_witness(t):
    """Increase margins slightly to leave tail slack. Reduce the rate accordingly."""
    return [ceil(float(z)*(1+2e-8)*Q) for z in t.margin]


def primal(p, n, eps, mode, margins=None, b=None, k=None):
    """A lower rate and hence an upper sample count for this program."""
    n = list(n)
    require(len(n) == p.m and min(n) >= 0 and sum(n) > 0 and all(type(t) is int for t in n),
            "Invalid counts")
    if b is not None:
        require(sum(x*int(c) for x, c in zip(n, p.price)) <= b*sum(n) and
                sum(x*int(r) for x, r in zip(n, p.meters)) <= k*sum(n), "Resource violation")
    f = exact_values(p, n)
    require(min(f) >= 0, "Violates nonnegativity")
    if mode == "distance":
        return min(f)
    require(mode in ("plain", "stars", "joint") and len(margins) == 2*p.graph.p and min(f) > 0,
            "Unknown criterion or blind pair")
    u, upper = quantile(eps)
    cap = F(str(eps))*S
    risks = [0]*p.graph.n
    sq = []
    for e, (i, j, count) in enumerate(zip(p.graph.left, p.graph.right, p.graph.count)):
        t, a = margins[e], margins[e+p.graph.p]
        require(min(t, a) > 0 and (mode == "joint" or t == a), "Invalid margin")
        risks[i] += normal(t)[1]*int(count)
        risks[j] += normal(a)[1]*int(count)
        needed = F(t+a, Q) if mode != "stars" else F(t, Q)+upper
        sq.append(f[e]/needed**2)
    require(all(x <= int(size)*cap for x, size in zip(risks, p.graph.size)), "Excess tail risk")
    return 4*u**2*min(sq)


def quantized_cut(cut):
    if cut.index >= 0:
        p = int(cut.index)
        return {"pair": p, "shift": round(float(cut.shift[p])*D)}
    t = cut.test
    return dict(shift=[round(float(d)*D) for d in cut.shift],
                root=[max(1, round(float(r)*D)) for r in cut.length],
                z=[round(float(x)*Q) for x in t.margin],
                masses=[round(float(x)*L) for x in t.mass])


def exact_row(p, record, eps, mode):
    """Upward-round each supporting row of the normalized sampling rate."""
    g = p.graph

    def binary(j, d):
        require(type(d) is int and abs(d) <= D, "Shift outside historical interval")
        return [D**2*int(a)+2*D*d*int(b)+int(c)*int(m)*d*d for a, b, c, m
                in zip(p.sa[j], p.sb[j], p.sc, p.mult)]
    if "pair" in record:
        j, d = record["pair"], record["shift"]
        require(0 <= j < g.p, "Invalid binary cut")
        return [divup(x*W, 3*int(m)*D**2) for x, m in zip(binary(j, d), p.mult)]
    require(mode in ("plain", "stars", "joint"), "Non-binary cut for pair criterion")
    u = quantile(eps)[0]
    center = u if mode == "stars" else F(0)
    length, z, mass = record["root"], record["z"], record["masses"]
    require(len(z) == 2*g.p and len(mass) == g.n and min(mass) >= 0 and
            len(length) == len(record["shift"]) == g.p and min(length) > 0 and
            all(type(x) is int for x in mass+length), "Malformed witness")
    # Treat mass as an arbitrary integer weight. Normal values have the
    # same scale S throughout. All common factors cancel in the cut.
    lhs = -F(str(eps))*S*sum(int(m)*a for m, a in zip(g.size, mass))
    upper = []
    for e, (i, j, copies) in enumerate(zip(g.left, g.right, g.count)):
        marg = []
        for node, t in [(i, z[e]), (j, z[g.p+e])]:
            qlo, _, plo, phi = normal(t)
            lhs += int(copies)*mass[node]*(qlo+plo*(F(t, Q)+center))
            marg.append(mass[node]*phi)
        # For nonnegative margins it is safe to increase the coefficient
        # of each distance. Using the larger directed slope enforces this.
        slope = max(marg) if mode == "joint" else sum(marg)
        if mode == "plain":
            slope = divup(slope, 2)
        upper.append(int(copies)*slope)
    require(lhs > 0, "Nonpositive support intercept")
    sum_r = sum(x*r for x, r in zip(upper, length))
    # The reference lengths can be ANY positive integers. Use integer
    # ceilings to avoid enormous sums of unlike rational denominators.
    weights = [divup(x*D, r) for x, r in zip(upper, length)]
    totals = [0]*p.m
    for e, d in enumerate(record["shift"]):
        if weights[e]:
            row = binary(e, d)
            totals = [x+weights[e]*y for x, y in zip(totals, row)]
    factor = W*4*u*u*sum_r/(lhs**2*3*D**3)
    require(min(totals) >= 0, "Invalid tangent")
    return [ceil(factor*v/int(m)) for v, m in zip(totals, p.mult)]


def multipliers(weights):
    """Give nonnegative LP support weights an exact unit sum."""
    x = np.maximum(0., np.asarray(weights, dtype=float))
    require(x.sum() > 0., "Missing LP dual weights")
    a = integers(np.floor(x/x.sum()*W))
    a[int(np.argmax(x))] += W-sum(a)
    return a


def dual_record(dual, cuts):
    (lam, nu, alpha) = dual
    weights = multipliers(alpha)
    return dict(prices=[max(0, round(float(x)*W)) for x in [lam, nu]],
                mixture=[[v, quantized_cut(c)] for v, c in zip(weights, cuts, strict=True) if v])


def dual(p, b, k, eps, mode, proof, face=None):
    """Upper rate; optional distance face constraints have a negative RHS term."""
    lam, nu = proof["prices"]
    mix = proof["mixture"]
    require(min(lam, nu) >= 0 and sum(a for a, _ in mix) == W and
            all(type(a) is int and a > 0 for a, _ in mix), "Invalid dual weights")
    prices = [W*(lam*(b-int(c))+nu*(k-int(m))) for c, m in zip(p.price, p.meters)]
    constant = F(0)
    for a, cut in mix:
        row = exact_row(p, cut, eps, mode)
        prices = [x+a*y for x, y in zip(prices, row)]
    if "face" in proof:
        require(face is not None and face > 0, "Missing maximin witness")
        for a, cut in proof["face"]:
            require(a > 0 and type(a) is int and "pair" in cut, "Invalid face multiplier")
            row = exact_row(p, cut, eps, "distance")
            constant += a*W*face
            prices = [x+a*y for x, y in zip(prices, row)]
    return (max(prices)-constant)/W**2


def interval(lo, hi, eps, mode):
    require(0 < lo <= hi, "Empty rate interval")
    s = dict(lower=as_lower(lo), upper=as_upper(hi), relative=as_upper((hi-lo)/lo))
    if mode != "distance":
        factor = 4*quantile(eps)[0]**2/E
        s.update(k_low=as_lower(factor/hi), k_high=as_upper(factor/lo))
    return s


def witness(result):
    n = integers(np.rint(result["w"]*WEIGHT))
    trial = result["decision"]
    proof = dual_record(*result["proof"])
    return dict(n=n, z=margins_witness(trial) if trial else None, dual=proof)


def verify(p, b, k, eps, mode, record):
    require(sum(record["n"]) == WEIGHT and "face" not in record["dual"], "Continuous witness")
    lo = primal(p, record["n"], eps, mode, record["z"], b, k)
    hi = dual(p, b, k, eps, mode, record["dual"])
    return interval(lo, hi, eps, mode)


def fixed(p, n, eps=.05, mode="joint"):
    """Enclose the optimal required K for a fixed, possibly integer design."""
    w = np.asarray(n, dtype=float)/sum(map(int, n))
    f, rows, shift = p.project(w)
    require(min(f) > 0, "A fixed plan does not separate all pairs")
    v = Decisions(p.graph, eps).optimize(f, mode)
    t = margins_witness(v)
    record = quantized_cut(Cut(v.support @ rows, shift, v, -1, np.sqrt(f)))
    lo = primal(p, integers(n), eps, mode, t)
    hi = F(sum(x*y for x, y in zip(exact_row(p, record, eps, mode), map(int, n))),
           W*sum(map(int, n)))
    return interval(lo, hi, eps, mode), v
