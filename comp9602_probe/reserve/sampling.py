"""Certify the minimum sampling rates for the equal-meter example.

A fixed assignment prebooks s_i retransmissions per target. Its loss at
ell is F(x - (ell - s)_+). It is convex in ell, so testing L*e_i suffices.
The resulting rows are convex in (x, s). Permutation averaging makes the
best real quotas equal with U/n recoveries on a hit. A pool gives U.
"""
from dataclasses import replace
from math import ceil

import numpy as np
from scipy.special import log_ndtr, ndtri_exp

from multi.algebra import require
from multi.solve import as_lower, as_upper
from .model import B, bisect
from .proof import F, GOAL, S, probability, rates


def interval(problem, quota, recovered):
    """Equal counts. Bound success at a vertex using both CDF endpoints."""
    c = rates(problem)[0]
    a = probability(c, quota)
    b = probability(c, quota-problem.loss+recovered)
    return tuple(F(y*x**(problem.n-1), S**problem.n) for x, y in zip(a, b, strict=True))


def sampling_check(p, trials=48, slots=1200):
    """Check discrete capacity boundaries without optimizing a second model.

    The scalar solver estimates the required rate. For each reported boundary
    we require a failing real relaxation at one fewer slot and a passing whole
    plan at the proposed rate. If either is inconclusive, make no claim.
    """
    n = p.n
    require(len(set(p.noise)) == 1 and p.cap % n == 0, "Equal shares must be integral")
    require(trials > 0 and slots > 0 and (slots*trials) % n == 0, "Use equal whole quotas")
    q = slots*trials//n
    require(q >= p.loss, "Short sampling window")
    limits = {}
    for label, effective in (("none", 0), ("fixed", p.cap//n), ("pool", p.cap)):
        trial = bisect(replace(p, loss=p.loss-effective, cap=0))
        k = ceil(trial["plan"][0]*n/trials)
        smaller = F((k-1)*trials, n)
        larger = k*trials//n
        require(smaller >= p.loss, "Vertex outside the domain of this check")
        high = interval(p, smaller, effective)[1]
        low = interval(p, F(larger), effective)[0]
        require(high < GOAL <= low, "Inconclusive rate boundary")
        limits[label] = dict(min_slots=k, recoveries_on_hit=effective,
                             previous_real_quota=str(smaller), previous_upper=as_upper(high),
                             whole_quota=larger, whole_lower=as_lower(low),
                             at_slots_upper=as_upper(interval(p, F(q), effective)[1]))
    # For q records per site the remaining risk allowance of the hit is a.
    a = B+(n-1)*log_ndtr(np.sqrt(p.c[0]*q))
    require(a > 0, "Insufficient per-site quota")
    needed = ceil(p.loss-q+ndtri_exp(-a)**2/p.c[0])
    require(0 < needed <= p.cap, "Expected an interior recovery threshold")
    fail = interval(p, F(q), needed-1)[1]
    ok = interval(p, F(q), needed)[0]
    require(fail < GOAL <= ok, "Credits at the sampling limit")
    return dict(limits=limits, trials=trials, slots=slots, quota=q, min_pool=needed,
                previous_upper=as_upper(fail), whole_lower=as_lower(ok))
