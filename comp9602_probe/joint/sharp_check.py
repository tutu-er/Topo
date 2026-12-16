"""Independent numerical checks of the two exact-integer certificates.

Use masks, a block decomposition by pulse and a direct normal integral.
These calculations check the signs and the combinatorics. All rigorous
rounding is separately implemented in converse.py and sharp.py.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import exp, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import ndtri, owens_t

from multi.algebra import proper, G, require
from .balance import Q, phi


def alternative(orders):
    """Compute int32 numerator for 2G(K)/(48*4*3) using binary crosses."""
    require(len(orders) == 48 and all(op.single and len(op.read) == 2 for op in orders),
            "Not the 96-slot plan")
    groups = np.asarray(proper(12))
    pairs = [(1 << op.up) | (1 << j) for op in orders for j in op.read]
    mask = np.asarray(pairs)
    codes = ((groups[:, None] & mask) == mask).astype(np.int32)
    counts = codes.sum(1, dtype=np.int32)
    singles = sorted(e for e, n in Counter(pairs).items() if n == 1)
    s = set(singles)
    require(len(singles) == 36 and len(set(pairs)) == 66 and
            all((a | b).bit_count() != 3 or a ^ b not in s for a in s for b in s),
            "Single hits must form a triangle-free graph")
    joint = codes.reshape(len(codes), -1, 2).sum(axis=2, dtype=np.int32)
    squares = (joint*joint).sum(1, dtype=np.int32)
    # W has diagonal 4/3 and off-diagonal -2/3. Separately center
    # the total number of hits across 96 positions.
    u = np.zeros((len(codes), len(codes)), np.int32)
    for start in range(0, len(codes), 160):
        sl = slice(start, start+160)
        hamming = counts[sl, None]+counts-2*(codes[sl]@codes.T)
        both = squares[sl, None]+squares-2*(joint[sl]@joint.T)
        u[sl] = 192*(6*hamming-2*both)-4*(counts[sl, None]-counts)**2
    require(np.all(np.diag(u) == 0) and np.all((u == 0).sum(1) == 1), "Colliding signatures")
    cls = np.array([0 if i == 0 else 1 if i in s else 2 if int(i).bit_count() == 2 else 3
                    for i in groups])
    return u, cls


@lru_cache(maxsize=1000)
def anchor(a, b, r):
    """Direct integral of the probability that the flat competitor loses."""
    if r >= 1:
        return max(0., Q(a)-Q(b))
    if r <= -1:
        return Q(max(a, -b))
    return quad(lambda z: phi(z)*Q((r*z-b)/sqrt(1-r*r)), a, np.inf,
                epsabs=1.e-16, epsrel=1e-11)[0]


def all_rows(u, cls, k, log, adjusted):
    idx = np.arange(len(u))
    denom = 192*3
    diag = u[0].copy()
    base = 2*G(k)/denom
    offset = np.asarray(log, dtype=float)[cls]
    scores = np.zeros(len(u))
    for l in range(0, len(u), 152):
        ids = idx[l:l+152]
        t = np.sqrt(u[ids]*base)
        t[np.arange(len(ids)), ids] = np.inf
        a = t/2+(offset[ids, None]-offset)/t
        scores[ids] = np.sum(Q(a), axis=1)
    raw = scores.copy()
    if adjusted:
        for i in np.flatnonzero((cls == 1) | (cls == 2)):
            rows = Counter(zip(u[i], diag, cls))
            di = sqrt(base*diag[i])
            b = di/2+log[cls[i]]/di
            prob = Q(b)
            for (d, dj, v), count in rows.items():
                if d == 0 or v == 0:
                    continue
                a = sqrt(base*d)/2+(log[cls[i]]-log[v])/sqrt(base*d)
                r = (int(d)+int(diag[i])-int(dj))/(2*sqrt(int(d)*int(diag[i])))
                y = Q(a) if a > 8 or r <= 0 else anchor(a, b, r)
                prob += count*y
            scores[i] = prob
    # Numerical Bonferroni calculation at flat. For a mixed comparison
    # omit same-pulse pairs just as in the rational certificate.
    single = np.flatnonzero(cls == 1)
    double = np.flatnonzero(cls == 2)
    a = sqrt(base*diag[single[0]])/2-log[1]/sqrt(base*diag[single[0]])
    b = sqrt(base*diag[double[0]])/2-log[2]/sqrt(base*diag[double[0]])
    excess = 0.
    for i in single:
        for j in single:
            if i > j and u[i, j] == 1536:
                excess += anchor(a, -a, 1/191)
        if not adjusted:
            for j in double:
                if u[i, j] == 2300:
                    excess += anchor(a, -b, 1/sqrt(191*95))
    score = np.array([1., 0., 0., 0.])
    for v in [a]*36+([] if adjusted else [b]*30):
        score[1:] += Q(v)*score[:-1]
    scores[0] -= excess-score[-1]
    return raw, scores


def audit_upper(orders, proof):
    u, cls = alternative(orders)
    from .sharp import gram
    original = gram(orders)[0]
    np.fill_diagonal(original, 0)
    require(np.array_equal(u, original), "All pair distances")
    del original
    require(np.array_equal(proof["classes"], cls) and
            Fraction(int(np.min(u[u > 0])), 48*192*3) == Fraction(proof["minimum"]),
            "Independent distances")
    offsets = list(map(lambda x: float(Fraction(x)), proof["penalty"]))
    raw, improved = all_rows(u, cls, proof["k"], offsets, True)
    upper = np.array(proof["corrected"])/proof["scale"]
    vs = np.array(proof["raw"])/proof["scale"]
    require(min(vs-raw) >= -1e-14 and max(abs(vs-raw)) < 5e-11,
            "Independent tail sums")
    require(min(upper-improved) >= -1e-13 and max(upper-improved) < .0001 and max(upper) < .05,
            "Independent conditional integrals")
    summary = dict(raw=max(abs(raw-vs)), maximum=max(improved), slack=max(upper-improved),
                   entries=len(cls)*(len(cls)-1))
    if "equal" in proof:
        raw, improved = all_rows(u, cls, 5176, [0.]*4, False)
        other = proof["equal"]
        require(0 < other["flat"]-improved[0] < 1e-5 and
                max(improved[1:]) <= other["other"] < .05, "Independent equal-offset result")
        summary["equal"] = improved[0]
    return summary


def audit_lower(proof):
    """Recompute the likelihood bound with a different integral."""
    k = proof["excluded_K"]
    u = -ndtri(.05)
    d = sqrt(2*G(k)*191/144)
    a = float(Fraction(proof["exactly36"]["log_price"]))
    h = d/2+a/d
    out = []
    for exactly in [True, False]:
        p = 48 if exactly else 18
        rho = 1/(4*p-1)
        d0 = sqrt(2*G(k)*(4/3-1/(3*p)))
        reserve = 30*Q(sqrt(2*G(k)*95/36)-u) if exactly else Q(d-u)

        def integrand(x):
            z = d/2+x/d0
            v = d0/2+x/d
            pair = Q(z)-2*owens_t(z, sqrt((1+rho)/(1-rho)))
            triple = Q(v)*Q(v*(1+1/191))*Q(v*(1+2/191))
            return exp(x)*(612*pair-7140*triple)
        overlap = quad(integrand, a, a+11, epsabs=1.e-12)[0]/36
        val = Q(d-h)+exp(a)*(Q(h)-(.05-reserve)/36)+overlap
        prev = proof["exactly36" if exactly else "more36"]["error"]
        require(.05 < prev <= val < prev+.000002, "Independent likelihood bound")
        out.append(val)
    return out
