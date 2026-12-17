"""Exact integer distances and conservative Gaussian error calculations."""
from fractions import Fraction as F

import numpy as np
from scipy.special import ndtr, ndtri

from multi.algebra import require
from multi.reliability_check import Q, S, cdf, floor_sqrt

DELTA = F(3, 20000)
SIGMA = F(2601, 2500000)
GAMMA = DELTA**2/(16*SIGMA**2)
FAST, SLOW = 7200, 1800


def tail(m, hits=1):
    """Bracket Q(sqrt(m*gamma*hits)). The checker handles CDF arguments <= 8."""
    t = floor_sqrt(GAMMA*m*hits, Q)
    require(0 < t < 8*Q, "Outside CDF check range")
    a, b = F(cdf(-t-1)[0], S), F(cdf(-t)[1], S)
    require(a <= b and abs(float(b)-ndtr(-np.sqrt(float(GAMMA*m*hits)))) < 1.e-9,
            "Tail enclosure")
    return a, b


def neighbours(g):
    """Maximum number of one-coordinate rivals after a common single erasure.

    Pack positive and negative positions separately. A ternary mismatch
    counts once regardless of its sign. Only pairs at Hamming distance
    two with a mismatch at the erased coordinate can become neighbours.
    """
    n, length = g.shape
    require(1 <= length <= 64 and np.isin(g, [-1, 0, 1]).all(), "Expected <=64 ternary rows")
    bit = np.left_shift(np.uint64(1), np.arange(length, dtype=np.uint64))
    pos, neg = (g == 1)@bit, (g == -1)@bit
    hist = np.zeros((n, length), dtype=np.int32)
    for start in range(0, n, 192):
        sl = slice(start, start+192)
        diff = (pos[sl, None] ^ pos) | (neg[sl, None] ^ neg)
        hits = np.bitwise_count(diff)
        require(np.count_nonzero(hits < 2) == len(hits), "Hamming distance less than two")
        i, j = np.nonzero(hits == 2)
        np.add.at(hist, start+i, g[start+i] != g[j])
    return hist


def bound(groups, near, samples):
    """One worst-case error upper bound, including all remote competitors."""
    a = tail(samples)[1]
    b = tail(samples, 2)[1]
    require(0 <= near < groups and b < a, "Invalid neighbour bound")
    return near*a+(groups-1-near)*b


def assess(g):
    """A finite-sample guarantee. No independence assumption between tests."""
    n = len(g)
    h = neighbours(g)
    near = int(h.max())
    val = bound(n, near, FAST)
    require(val < F(1, 20), "Uncertified accuracy")
    # The first integer where this specific *bound* passes, not a claim
    # that smaller sample sizes are infeasible.
    lo, hi = SLOW, FAST
    while hi-lo > 1:
        mid = (lo+hi)//2
        if bound(n, near, mid) <= F(1, 20):
            hi = mid
        else:
            lo = mid
    previous_lower = near*tail(lo)[0]+(n-1-near)*tail(lo, 2)[0]
    require(previous_lower > F(1, 20) >= bound(n, near, hi), "Union test")
    return dict(max_near=near, max_by_erasure=h.max(0), flat_by_erasure=h[0],
                samples=FAST, upper_rational=str(val), upper=float(val), first_pass=hi,
                previous=float(bound(n, near, lo)), first=float(bound(n, near, hi)))


def no_loss(g):
    """Exact numbers of rivals at squared distance one or two, without loss."""
    n, length = g.shape
    require(length < 1024 and np.isin(g, [-1, 0, 1]).all(), "Distance range")
    # A mismatch with opposite signs contributes four. Use an integer
    # Gram calculation to avoid floating-point decisions at one and two.
    y = g.astype(np.int16)
    norm = np.sum(y*y, axis=1, dtype=np.int16)
    hist = np.empty((n, 2), dtype=int)
    for start in range(0, n, 192):
        sl = slice(start, start+192)
        d = norm[sl, None]+norm-2*(y[sl]@y.T)
        require(np.count_nonzero(d == 0) == len(d), "Duplicate codeword")
        hist[sl] = np.stack([(d == r).sum(1) for r in (1, 2)], axis=1)
    a, b = map(int, hist.max(0))
    require(a+b < n, "Use row-wise bounds on this design")
    terms = [tail(FAST, i)[1] for i in (1, 2, 3)]
    err = a*terms[0]+b*terms[1]+(n-1-a-b)*terms[2]
    require(err < F(1, 20), "No-loss guarantee inconclusive")
    return dict(samples=FAST, max_one=a, max_two=b, flat=hist[0],
                upper_rational=str(err), upper=float(err))


def scales():
    two = int(np.ceil(ndtri(.95)**2/float(GAMMA)))
    require(tail(two)[1] < F(1, 20) < tail(two-1)[0] < tail(SLOW)[0], "Pair threshold")
    return dict(signal=float(DELTA), sigma=float(SIGMA), gamma=float(GAMMA),
                one=float(tail(FAST)[1]), two=float(tail(FAST, 2)[1]),
                binary_floor=two, slow_error=float(tail(SLOW)[0]))
