"""Independent checks for the LP approximation. No solver status is a bound.

All comparisons below are rational, including the endpoints enclosing Q and
phi from joint.proof.normal. Any nonnegative weights on any valid tangents
give a lower bound. An optimum is allowed the whole original decision domain.
"""
from fractions import Fraction as F
from math import isqrt, ceil

from multi.algebra import require
from multi.solve import WEIGHT, as_lower, as_upper
from joint.proof import E, Q, S, D, W, exact_values, normal, quantile


def feasible(task, plan, eps, midpoint):
    p, r = task.panel, task.resources
    n, a = plan["counts"], plan["margins"]
    g = p.graph
    require(len(n) == p.m and len(a) == 2*g.p and sum(n) == WEIGHT and
            all(type(x) is int and x >= 0 for x in n+a), "Malformed primal")
    require(all(sum(int(v)*x for v, x in zip(row, n)) <= 0 for row in r), "Exceeded budget")
    score = exact_values(p, n)
    require(min(score) > 0, "Unseparated plan")
    totals = [0]*g.n
    k = F(0)
    for e, (i, j, m) in enumerate(zip(g.left, g.right, g.count)):
        x, y = a[e], a[e+g.p]
        require(x == y or (not midpoint and i != j), "Margin symmetry")
        totals[i] += int(m)*normal(x)[1]
        totals[j] += int(m)*normal(y)[1]
        k = max(k, F(x+y, Q)**2/(E*score[e]))
    risk = max(F(v, S*int(t)) for v, t in zip(totals, g.size))
    require(risk <= F(str(eps)), "Excess Gaussian risk")
    return k, risk


def lower(task, record, eps, midpoint, high):
    """Bound the optimum by adding LP rows, then maximizing each residual."""
    p, R = task.panel, task.resources
    g = p.graph
    lam = record["resources"]
    require(len(lam) == len(R) and all(type(v) is int and v >= 0 for v in lam),
            "Resource weights")
    # The objective is in units E*K. First combine physical rows and budgets.
    action = [-sum(int(t)*w for t, w in zip(row, lam)) for row in R.T]
    slope = [0]*g.p
    constant = F(0)
    for e, d, t, weight in record["pairs"]:
        require(all(type(v) is int for v in (e, d, t, weight)) and 0 <= e < g.p
                and abs(d) <= D and min(t, weight) >= 0, "Physical cut")
        constant -= weight*F(t, Q)**2
        slope[e] += 2*weight*t
        for j, (a, b, c, m) in enumerate(zip(p.sa[e], p.sb[e], p.sc, p.mult)):
            m = int(m)
            v = int(a)*D**2+2*int(b)*d*D+int(c)*m*d*d
            action[j] += F(v*weight, 3*m*D**2)
    # Q'(a)=-phi(a). Round every intercept down and margin coefficient up.
    coeff = [-F(v, Q) for v in slope]*2
    payment = [0]*(2*g.p)
    for d, a, weight in record["tails"]:
        require(all(type(z) is int for z in (d, a, weight)) and 0 <= d < 2*g.p
                and min(a, weight) >= 0, "Tail cut")
        q, _, phi, phi_ub = normal(a)
        constant += weight*F(q*Q+a*phi, S*Q)
        coeff[d] += weight*F(phi_ub, S)
        payment[d] += weight
    # Each tree can allocate at most eps to its directed comparisons.
    prices = [F(0)]*g.n
    for d, node in enumerate(g.arcs()[0]):
        mult = F(int(g.count[d % g.p]), int(g.size[node]))
        prices[node] = max(prices[node], F(payment[d])/mult)
    constant -= F(str(eps))*sum(prices)
    # At the optimum, each margin lies in [u, sqrt(E*high*max A)].
    # Bound any dual stationarity error even for an inaccurate LP solution.
    lo = quantile(eps)[0]
    upper = 1+isqrt(ceil(E*high*max(F(int(a), 3*int(m)) for row in p.sa
                                    for a, m in zip(row, p.mult))))
    for e, (i, j) in enumerate(zip(g.left, g.right)):
        x, y = coeff[e], coeff[e+g.p]
        for v in ([x+y] if midpoint or i == j else [x, y]):
            constant -= max(lo*v, upper*v)
    require(max(action) > 0, "No exposure price")
    return constant/(E*max(action))


def verify(task, record, eps=.05, midpoint=False):
    hi, risk = feasible(task, record["plan"], eps, midpoint)
    low = lower(task, record["weights"], eps, midpoint, hi)
    require(0 < low <= hi, "Empty sample interval")
    return dict(lower=as_lower(low), upper=as_upper(hi),
                gap=as_upper((hi-low)/low), risk=as_upper(risk))


def witness(res, scale, blocks, z, eps):
    """Keep only nonzero multipliers. The verifier rebuilds the inequalities."""
    lam = -res.ineqlin.marginals
    def number(x):
        return max(0, round(W*float(x)))
    out = dict(resources=[number(v) for v in lam[:len(scale)]/scale], pairs=[], tails=[])
    for start, point, shift in blocks:
        values = lam[start:start+len(point)]
        for i in values.nonzero()[0]:
            if shift is not None:
                w = number(values[i])
                if w:
                    out["pairs"].append([int(i), round(D*float(shift[i])), round(Q*float(point[i])), w])
            else:
                w = number(values[i]*z/eps)
                if w:
                    out["tails"].append([int(i), round(Q*float(point[i])), w])
    return out
