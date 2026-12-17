"""Reprice the supporting inequalities with rational arithmetic.

No nonlinear solver objective, tail evaluation in floating point or
declaration of optimality enters these bounds. A proposed center, even
a rounded or infeasible center, supplies valid tangents at positive times.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, floor, gcd, prod

import numpy as np
from scipy.special import log_ndtr

from multi.algebra import require
from multi.reliability_check import Q, S, UNIT, cdf, floor_sqrt
from multi.solve import as_lower, as_upper
from joint.proof import normal


GOAL = F(19, 20)
GRID = 10**24
RECORD = 10**6  # reporting weights in millionths of one record


def dec(x):
    return F(str(x))


def down(x):
    return F(floor(x*GRID), GRID)


def up(x):
    return F(ceil(x*GRID), GRID)


def minuslog(q, upper=False):
    """Enclose -log(1-q) by positive terms with a geometric remainder."""
    require(0 <= q <= F(1, 2), "Invalid tail")
    m = 40 if q < F(1, 4) else 88
    series = sum(q**j/j for j in range(1, m+1))
    if upper:
        return up(series+q**(m+1)/((m+1)*(1-q)))
    return down(series)


BMAX = minuslog(1-GOAL, True)


def rates(p):
    # eta = 3/20000 and sigma = 2601/2500000 in the feeder design.
    return [UNIT/(1+dec(u)**2) for u in p.noise]


@lru_cache(maxsize=8192)
def probability(c, t):
    z = floor_sqrt(c*t, Q)
    return cdf(z)[0], cdf(z+1)[1]


@lru_cache(maxsize=8192)
def tangent(c, t):
    """Lower intercept and upper |slope| of f's supporting line for u >= 0."""
    z = floor_sqrt(c*t, Q)
    require(z > 0, "Invalid tangent")
    qlo, _, denlo, _ = normal(z+1)
    _, qhi, _, denhi = normal(z)
    hmin = c*denlo*Q/(2*(z+1)*(S-qlo))
    hmax = c*denhi*Q/(2*z*(S-qhi))
    return down(minuslog(F(qlo, S))+hmin*t), up(hmax)


def success(p, plan):
    """Direct lower bound at every vertex. No logarithms or shape tests."""
    x, s = list(map(F, plan[:-1])), F(plan[-1])
    require(len(x) == p.n and min(x) >= p.loss and 0 <= s <= p.cap, "Invalid plan")
    c = rates(p)
    require(all(probability(a, p.cap)[1]*20 < 19*S for a in c), "Insufficient cap margin")
    ordinary = [probability(a, t)[0] for a, t in zip(c, x, strict=True)]
    hit = [probability(a, t-p.loss+s)[0] for a, t in zip(c, x, strict=True)]
    return F(min(prod(ordinary)//v*h for v, h in zip(ordinary, hit, strict=True)), S**p.n)


def upper(p, result):
    raw = list(map(dec, result["plan"]))
    s = min(F(p.cap), F(ceil(raw[-1]*RECORD), RECORD))
    x = [F(ceil(t*RECORD)+2, RECORD) for t in raw[:-1]]
    value = sum(x)+dec(p.price)*s
    score = success(p, x+[s])
    require(score >= GOAL, "Continuous upper plan needs more slack")
    return value, x+[s], score


def support(p, result):
    """Nonnegative sum of valid tangents at the nominal and damaged volumes.

    A_j x_j + H s >= b. Scale by the largest A_j and charge any excess
    slope on s at the maximum possible reserve. No LP solver bounds used.
    """
    weights = [dec(t) for t in result["weights"]]
    require(len(weights) == p.n and min(weights) >= 0 and sum(weights) > 0,
            "Missing nonnegative risk weights")
    mass = sum(weights)
    center = list(map(dec, result["plan"]))
    coeff = [F(0)]*p.n
    rhs, reserve = -mass*BMAX, F(0)
    for hit in (0, 1):
        for j, c in enumerate(rates(p)):
            w = weights[j] if hit else mass-weights[j]
            if not w:
                continue
            t = center[j]-hit*(p.loss-center[-1])
            cuts = result["cuts"][hit*p.n+j] if "cuts" in result else []
            terms = [(dec(a), dec(u)) for a, u in cuts] or [(F(1), t)]
            require(all(a > 0 and u > 0 for a, u in terms), "Invalid tangent mixture")
            total = sum(a for a, _ in terms)
            for a, u in terms:
                b, h = tangent(c, u)
                q = w*a/total
                rhs += q*(b+hit*h*p.loss)
                coeff[j] += q*h
                reserve += hit*q*h
    scale = max(coeff)
    require(scale > 0, "Invalid supporting prices")
    rho = reserve/scale
    bound = rhs/scale-p.cap*max(0, rho-dec(p.price))
    return bound, rho


def certify(p, result):
    lower, rho = support(p, result)
    high, plan, score = upper(p, result)
    require(0 < lower <= high, "Reversed cost bounds")
    return dict(lower=as_lower(lower), upper=as_upper(high), gap=as_upper(high/lower-1),
                price=float(rho), success=as_lower(score),
                micro=[int(t*RECORD) for t in plan])


def residual_test(p, result, budget):
    """Exclude all integer plans at budget using just one period of residues.

    The tangent for the least-read target includes a positive imbalance
    term. Extra ordinary reads can always fill a smaller integer budget.
    """
    r, L, price = p.n, p.loss, int(p.price)
    require(len(set(p.noise)) == 1 and p.price == price, "Matched integral prices required")
    c = rates(p)[0]
    x, s = dec(result["plan"][0]), dec(result["plan"][-1])
    b, h = tangent(c, x)
    a, H = tangent(c, x-L+s)
    require(H >= h > 0, "Unexpected slope order")
    den = H+(r-1)*h
    rho, alpha = r*H/den, (H-h)/den
    intercept = r*(a+(r-1)*b+H*L-BMAX)/den
    period = r//gcd(r, price)
    indices = range(min(p.cap+1, period))
    candidates = [k if price >= rho else p.cap-k for k in indices]
    delta, backup = min((intercept+(price-rho)*u+alpha*((budget-price*u) % r)-budget, u)
                        for u in candidates)
    return dict(cost=budget, surplus=as_lower(delta), residues=len(candidates),
                minimizer=backup, rho=float(rho), alpha=float(alpha))


def integer(p, result, certificate):
    """Executable rounding. Prove optimality only when the lower test succeeds."""
    plan = [(u+RECORD-1)//RECORD for u in certificate["micro"]]
    price = int(p.price)
    require(price == p.price, "Use integral prices for whole-record comparisons")
    cost = sum(plan[:-1])+price*plan[-1]
    proof = None
    if len(set(p.noise)) == 1:
        # Construction only. Try one period of reserves on either side
        # of the real optimum, balancing the ordinary counts at each cost.
        # The subsequent lower bound covers *all* reserves.
        n = p.n
        near = round(result["plan"][-1])
        s = np.arange(max(0, near-n), min(p.cap, near+n)+1)
        for value in range(ceil(certificate["lower"]), cost+1):
            q, rem = divmod(value-price*s, n)
            f = lambda a: log_ndtr(np.sqrt(p.c[0]*np.maximum(a, 0)))
            logp = f(q-p.loss+s)+(n-1-rem)*f(q)+rem*f(q+1)
            k = int(np.argmax(np.where(q >= p.loss, logp, -np.inf)))
            if q[k] >= p.loss and logp[k] >= np.log(.95)-1.e-9:
                x, m = int(q[k]), int(rem[k])
                trial = [x]*(n-m)+[x+1]*m+[int(s[k])]
                if success(p, trial) >= GOAL:
                    plan, cost = trial, value
                    break
        proof = residual_test(p, result, cost-1)
    ok = success(p, plan)
    require(ok >= GOAL and cost == sum(plan[:-1])+price*plan[-1], "Whole-record plan")
    return dict(plan=plan, cost=cost, success=as_lower(ok), test=proof,
                optimal=cost == ceil(certificate["lower"]) or
                bool(proof and proof["surplus"] > 0))
