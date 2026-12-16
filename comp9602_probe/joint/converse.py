"""A converse for the fixed 48-trial, 96-slot, CNY 172.8 experiment.

This is a bound on *any* decision on these data, including randomized
ones. It uses a dual weight on the flat decision and 36 disjoint correct
declarations. The integral of the overlap correction is bounded with
Jensen and secants, not floating-point quadrature.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, floor, comb

from multi.algebra import require
from multi.reliability_check import Q, S, UNIT, cdf, floor_sqrt
from multi.solve import as_lower
from .proof import normal, quantile

ERROR = F(1, 20)
K = 3135
X = F(307, 100)       # log dual weight on a flat error
C = 36
DISTANCE = F(191, 144)
TWICE = F(95, 36)
R = F(1, 191)


def root(t):
    u = floor_sqrt(t, Q)
    return F(u, Q), F(u+1, Q)


def tails(x):
    return F(cdf(-ceil(x*Q))[0], S), F(cdf(-floor(x*Q))[1], S)


@lru_cache(maxsize=1024)
def exp_bounds(x):
    """Bound exp(x/32) by a series and a geometric remainder, then power."""
    require(0 <= x <= 16, "Exponential range")
    t = a = F(1)
    for i in range(1, 32):
        t *= x/(32*i)
        a += t
    # From the first omitted term each ratio is at most 1/2.
    lo, hi = floor(a*S), ceil((a+2*t*x/1024)*S)
    for _ in range(5):
        lo, hi = lo*lo//S, (hi*hi+S-1)//S
    return F(lo, S), F(hi, S)


def pair_lower(z, r, second=None):
    """Both coordinates exceed z with correlation -r. Condition on one.

    Jensen applies because Q is convex for positive arguments and the
    conditional mean of a unit normal above z is phi(z)/Q(z).
    """
    require(z > 0 and 0 < r < 1, "Pair parameters")
    z = ceil(z*Q)
    if second is None:
        second = F(z, Q)
    require(second > 0, "Positive tail")
    low, _, _, dens = normal(z)
    require(low > 0, "Normal-tail precision")
    a = (second+r*F(dens, low))/root(1-r*r)[0]
    return F(low, S)*tails(a)[0]


def triple_upper(z):
    """Three standardized variables, pair correlations <= -1/191.

    After the first two exceed z, the regression mean of the third
    is <= -2 R z and its conditional variance is <= 1.
    """
    require(z > 0, "Positive threshold needed")
    return tails(z)[1]*tails((1+R)*z)[1]*tails((1+2*R)*z)[1]


def configurations():
    """Count hits of the 66 two-lateral alternatives, allowing idle trials."""
    values = []
    for t in range(49):
        for p in range(49-t):
            if 3*p+13*t > 144 or 2*p+4*t < 66:
                continue
            # Every pair needs at least one hit. Each singleton not hit
            # by a pulse needs a transfer observation of that pair.
            at_least = 132-2*p-4*t-4*t
            require(at_least >= C and (at_least > C or (p, t) == (48, 0)), "Counts")
            values.append([p, t, at_least])
    require(values and min(x[2] for x in values) == C, "No feasible aggregate")
    return values


def correction(exact, steps=220):
    """Lower-bound the integral of sum of tails minus union of tails.

    For exact=True, exactly 36 singleton pulses imply 48 two-meter
    pulses. Otherwise just use the 18 double pulses needed to hold
    any selected 36 two-meter singleton measurements.
    """
    cmin = 4*(48 if exact else 18)
    a = 2*UNIT*K
    d0 = root(a*F(4, 3)*(1-F(1, cmin)))[0]
    d1 = root(a*DISTANCE)[1]
    r = F(1, cmin-1)
    pieces, total = [], 0
    # Exactly 220 intervals of width .05 by default. The omitted
    # complement is nonnegative because the sum dominates the union.
    endpoints = [X+F(11*h, steps) for h in range(steps+1)]
    triple = [triple_upper(d0/2+x/d1) for x in endpoints]
    m, n = comb(C, 2)-18, comb(C, 3)
    for j, (lo, hi) in enumerate(zip(endpoints, endpoints[1:])):
        al, au = exp_bounds(lo)
        bl, bu = exp_bounds(hi)
        # Probability of a joint exceedance is convex decreasing in
        # a positive common threshold. Apply Jensen under exp(x) dx.
        mean = ((hi-1)*bu-(lo-1)*al)/(bl-au)
        require(lo <= mean <= hi, "Weighted mean enclosure")
        pair = pair_lower(d1/2+mean/d0, r)
        # The triple bound is a product of positive decreasing convex
        # tails, hence convex. Its secant average is no larger under
        # exp(x) than under the uniform law.
        tri = (triple[j]+triple[j+1])/2
        piece = (bl-au)*m*pair-(bu-al)*n*tri
        total += floor(S*max(0, piece))
        pieces.append(as_lower(max(0, piece)))
    return F(total, S), pieces


def lower_case(exact):
    s = 2*UNIT*K
    dl, dh = root(s*DISTANCE)
    u = quantile(.05)[0]
    # Other decisions also consume null probability by the binary ROC.
    reserve = (30*tails(root(s*TWICE)[1]-u)[0] if exact else tails(dh-u)[0])
    zmin = dl/2+X/dh
    zmax = dh/2+X/dl
    # Integral for each individual likelihood ratio uses its largest
    # possible d. This is the Gaussian hockey-stick divergence.
    first = tails(dh-zmin)[0]
    surplus = tails(zmax)[0]-(ERROR-reserve)/C
    require(surplus > 0, "Exponential direction")
    base = first+exp_bounds(X)[0]*surplus
    integral, pieces = correction(exact)
    total = base+integral/C
    require(total > ERROR, "Converse not established")
    return dict(reserve=as_lower(reserve), base=as_lower(base), overlap=as_lower(integral/C),
                error=as_lower(total), exact=str(total), log_price=str(X), pieces=pieces)


def zero_converse():
    """No equal-offset nearest-representative rule can attain 95% at 5175.

    Each of 36 singleton pairs has a standardized event against flat.
    Restrict the events to common thresholds computed at the largest
    possible distance. Correlations are nonpositive. Apply Bonferroni.
    """
    low, high = root(2*UNIT*5175*DISTANCE)
    q, q1 = tails(high/2)[0], tails(low/2)[1]
    p, p1 = tails(root(2*UNIT*5175*TWICE)[1]/2)[0], tails(root(2*UNIT*5175*TWICE)[0]/2)[1]
    v, v1 = tails(root(2*UNIT*5175)[1]/2)[0], tails(root(2*UNIT*5175)[0]/2)[1]
    many = 37*q-comb(37, 2)*q1*q1
    short = 35*q+v-comb(35, 2)*q1*q1-35*q1*v1
    # Corr <= -1/191. Condition on one Z>=z for a pair upper bound.
    pair = q1*tails(low/2*root((1+R)/(1-R))[0])[1]
    balanced = 36*q+30*p-comb(36, 2)*pair-36*30*q1*p1-comb(30, 2)*p1*p1
    require(min(short, many, balanced) > ERROR, "Zero-offset converse")
    return dict(at=5175, short=as_lower(short), many=as_lower(many), exact36=as_lower(balanced))


def converse():
    counts = configurations()
    u = quantile(.05)[0]
    def np_term(k, f):
        return tails(root(2*UNIT*k*f)[1]-u)[0]
    simple = C*np_term(3118, DISTANCE)
    short = (C-1)*np_term(K, DISTANCE)+np_term(K, F(1))
    require(min(simple, short) > ERROR, "Star test")
    return dict(excluded_K=K, guaranteed_minimum=K+1, configurations=counts,
                star_at_3118=as_lower(simple), one_meter=as_lower(short),
                exactly36=lower_case(True), more36=lower_case(False), equal=zero_converse())
