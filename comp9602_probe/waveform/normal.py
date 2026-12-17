"""Outward normal-tail arithmetic for the verifier.

This small standalone variant of the earlier Topo course check evaluates
the density and its integral together. No power-system imports are needed.
Arguments are on a 10^-10 grid. Positive series terms are propagated with
integer lower and upper endpoints on a 10^-40 probability grid.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

Q = 10**10
S = 10**40


def floor_sqrt(x, scale):
    return isqrt((x.numerator*scale**2)//x.denominator)


def norm_constant():
    """Machin's formula, using adjacent partial sums for arctan."""
    def arc(k):
        end = sum(F((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(39))
        return end-F(1,79*k**79),end
    a,b = arc(5)
    c,d = arc(239)
    return floor_sqrt(1/(32*b-8*c),S),floor_sqrt(1/(32*a-8*d),S)+1


LOW,HIGH = norm_constant()


@lru_cache(maxsize=16384)
def evaluate(v):
    """Bounds on Q(x) and phi(x) for x = v / Q in [0,8]."""
    if not 0<=v<=8*Q:
        raise ValueError('Outside checked normal range')
    a = b = left = right = S
    lo = hi = v*(S//Q)
    # exp(-x^2/2) lies between its odd and even Taylor polynomials
    # in x^2/2. The same pointwise inequalities can be integrated.
    for n in range(1,193):
        den = 2*n*Q*Q
        a,b = a*v*v//den,(b*v*v+den-1)//den
        d = (2*n+1)*Q
        l,r = a*v//d,(b*v+d-1)//d
        if n%2:
            left,right = left-b,right-a
            lo,hi = lo-r,hi-l
        else:
            right += b
            hi += r
            if n<192:
                left += a
                lo += l
    lower = S//2-(hi*HIGH+S-1)//S
    upper = S//2-lo*LOW//S
    if not (0<=lower<=upper<=S//2 and upper-lower<10**18
            and 0<=left<=right and right-left<10**18):
        raise ArithmeticError('Normal enclosure')
    return lower,upper,left*LOW,right*HIGH


def gaussian(v):
    lo,_,a,b = evaluate(v)
    return F(lo,S),F(a,S*S),F(b,S*S)


def tail_upper(v):
    return F(evaluate(min(v,8*Q))[1],S)
