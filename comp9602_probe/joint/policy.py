"""Solve the entire six-home continuous resource problem with two scalar roots.

Only two one-dimensional optimizations depend on the requested error.
The switch between increasing and decreasing transfers, k=29/17,
does not. Rational witnesses check the two reported 5% optima.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from math import ceil
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from multi.algebra import require
from multi.records import save
from multi.reliability_check import Q
from multi.solve import as_lower, as_upper
from .balance import Decisions, units
from .design import Cut
from .example import PANEL as p
from .proof import W, exact_row, primal, quantized_cut

# D averages the two two-meter pulses. T transfers C to A and reads B.
# B averages the pulses read at B. U reads one actuator from the other.
IDLE, D, T, B, U = ([1, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, F(1, 2), 0, 0, F(1, 2), 0],
                    [0, 0, 0, 0, 0, 0, 0, 1], [0, F(1, 2), 0, 0, 0, F(1, 2), 0, 0],
                    [0, 0, F(1, 2), 0, F(1, 2), 0, 0, 0])


def mix(h, t):
    return [(1-h-t)*i+h*j+t*l for i, j, l in zip(IDLE, D, T, strict=True)]


def action_prices():
    """Values at the common shifts of a symmetric mixture of D, T and idle."""
    center = [F(0), F(1, 4), F(1, 2), F(1, 4)]
    values = []
    for a in D, T, B, U:
        row = []
        for q, (i, j) in enumerate(zip(p.graph.left, p.graph.right, strict=True)):
            z = center[j]-center[i]
            row.append(sum(t*(int(p.sa[q, l])+2*z*int(p.sb[q, l])+z*z*int(p.sc[l]))/3
                           for l, t in enumerate(a)))
        values.append(row)
    d, t, base, act = values
    require(d == [F(7, 12), 1, F(7, 12), F(31, 12), F(4, 3), F(31, 12)] and
            t == [1, 0, 1, 1, 4, 1], "Compressed action coefficients")
    require(base == [a/4+b/6 for a, b in zip(d, t, strict=True)] and
            act == [a/4-b/12 for a, b in zip(d, t, strict=True)], "Replacement identity")
    require(all(a*13 > b*3 for a, b in zip(d, t, strict=True)), "Cost domination")
    return [[str(x) for x in r] for r in values]


def balance(h, tau, eps=.05):
    x = np.array(mix(h, 1-tau*h), dtype=float)
    f, rows, shift = p.project(x)
    sol = Decisions(p.graph, eps).optimize(f)
    price = (sol.support@rows)/(sol.support@f)
    direction = np.asarray(mix(1, -tau), dtype=float)-np.asarray(IDLE)
    derivative = float(price@direction)
    return derivative, sol, price, Cut(sol.support@rows, shift, sol, -1, np.sqrt(f))


def stationary(tau, eps=.05):
    """Derivative of log V on the normalized time (1) or slot (2) face."""
    require(tau in (1, 2) and 0 < eps < .5, "Invalid resource or risk")
    old = F(12, 12*tau+5)
    predicted = (F(13, 6)-2*tau)/(3*old)
    a = float(old)
    require(abs(balance(a, tau, eps)[0]-float(predicted)) < 1.e-7, "Sign theorem")
    if tau == 2:
        lo, hi = a/2, a
        while balance(lo, tau, eps)[0] < 0:
            lo /= 2
    else:
        lo, hi = a, 1.
        if balance(hi, tau, eps)[0] >= 0:
            return hi
    return brentq(lambda h: balance(h, tau, eps)[0], lo, hi, xtol=1.e-13)


def counts(h, t):
    from math import lcm
    w = mix(h, t)
    den = lcm(*(v.denominator for v in w))
    return [int(v*den) for v in w]


def bracket(tau, h):
    """Exclude both outer subintervals by global supports at their endpoints."""
    witness = F(round(h*10**10), 10**10)
    n = counts(witness, 1-tau*witness)
    r = balance(float(witness), tau)[1]
    margin = [ceil(float(t)*(1+5.e-11)*Q) for t in r.margin]
    lower = primal(p, n, .05, "joint", margin)
    center = F(round(h*10**4), 10**4)
    checks = []
    for side in (-1, 1):
        x = center+side*F(1, 20000)
        cut = balance(float(x), tau)[-1]
        row = exact_row(p, quantized_cut(cut), .05, "joint")

        def bound(y):
            return sum(a*v for a, v in zip(row, mix(y, 1-tau*y), strict=True))/W
        end = F(0) if side == -1 else F(1, tau)
        top = max(bound(x), bound(end))
        require(top < lower, "Need a narrower witness for this optimum")
        checks.append(dict(boundary=str(x), upper_rate=as_upper(top), lower_rate=as_lower(lower)))
    return checks


def policy(b, k, slot, time):
    """Averages per trial. Return double-pulse and transfer fractions."""
    require(b > 0 and 0 < k <= 2 and 0 < slot < .5 and 0 < time <= 1, "Invalid resources")
    if b <= 1.8*k:
        return b/3.6, 0.
    target = min(time, max(k*slot, k-1))
    cheapest = min((15.6-b)/12, (15.6*k-b)/27.6)
    h = max(target, cheapest)
    return h, max(0., min(1-h, k-2*h))


def results():
    columns = action_prices()
    slot, time = stationary(2), stationary(1)
    faces, points = [], []
    for tau, x in ((2, slot), (1, time)):
        old = 12/(12*tau+5)
        slope = (13/6-2*tau)/(3*old)
        _, v, price, _ = balance(x, tau)
        faces.append(dict(tau=tau, old=old, derivative=slope, root=x, price=price,
                          switch_cost=15.6-(15.6*tau-3.6)*x, K=units(.05)/v.rate,
                          bracket=bracket(tau, x)))
    for b, k in [(3.6, 2), (8, 1), (8, 2), (8, 49/48)]:
        h, t = policy(b, k, slot, time)
        w = np.asarray(mix(h, t), dtype=float)
        require(abs(sum(w)-1.) <= 1.e-9 and min(w) > -1.e-12 and
                w@p.price <= 10*b+1.e-9 and w@p.meters <= k+1.e-9, "Policy violates resources")
        f = p.project(w)[0]
        points.append(dict(b=b, k=k, h=h, t=t, K=units(.05)/Decisions(p.graph).optimize(f).rate))
    return dict(columns=columns, faces=faces, slot_switch=1/(1-slot), slack_cash_crossing=29/17,
                time_switch=1+time, points=points)


if __name__ == "__main__":
    cmd = ArgumentParser(description=__doc__)
    cmd.add_argument("out", type=Path)
    r = results()
    save(cmd.parse_args().out, r)
    print(r["faces"], r["points"])
