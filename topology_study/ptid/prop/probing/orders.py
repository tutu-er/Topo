"""The order of one hour: which offers the operator buys.

    max over the offers x (binary):  sum over the open questions R of psi w_R [E_R(u) - E_R(0)] - cost(u),      psi = VALUE / M
E_R(u) the evidence expected of the order u on question R, counted up to what R still needs (prediction.expected_evidence of
its separation q_R(u), a quadratic in x). Limits: one offer per customer, the hour's power cap, the voltage band under the
leader and every open rival, the transformer, and the operator's budget if there is one.

The MIQP bounds each concave E_R by tangents, adding some where the answer lies until none is missing; a question with less
than half a unit to go is not concave and is bounded piecewise. It stops within ORDER_GAP of its bound or after ORDER_SECONDS."""
from __future__ import annotations

from dataclasses import dataclass, field
import math
import time

import gurobipy as gp
import numpy as np
from scipy.special import ndtr

from .. import config
from ..identification.model import env
from .prediction import expected_evidence, separation, size_range, stacked, within_limits

BATCH = 8192                    # combinations scored at a time by `enumerate_orders`
CONCAVE_FROM = .5               # expected_evidence(delta, q) is concave in q when delta >= max_q (sqrt(q) - q / 2) = 1/2


@dataclass
class Hour:
    """What an order is chosen on. lead, rivals: their predictions; gaps: each rival's H less the leader's, a load's place
    shifted so that its own target lies at M; offers: {meter: [(pu, CNY)]}, up positive; cap: pu; budget: CNY."""
    model: object
    lead: dict
    rivals: dict
    forecast: dict
    offers: dict
    cap: float
    budget: float
    gaps: dict = field(default_factory=dict)
    weights: dict = field(default_factory=dict)

    @property
    def views(self):
        return [self.lead, *self.rivals.values()]

    def needs(self, k):
        """The evidence question k still needs."""
        return config.M-self.gaps[k]


def psi():
    return config.VALUE_CNY/config.M


def cap_kw(n):
    """The most power an hour's orders move on a feeder of n customers, in whole kW: a limit known before the day, and the same
    for PROP and for every spending rule."""
    return max(1, round(config.CAP_KW_PER_CUSTOMER*n))


def menu(hour):
    """{meter: [(0, 0), (pu, CNY), ...]}: the offers that are affordable and alone keep the band and the transformer."""
    out = {}
    for i, offers in hour.offers.items():
        ranges = {}
        for a, c in offers:
            sign = 1. if a > 0 else -1.
            if sign not in ranges:
                low, high = size_range(hour.views, i, sign, hour.forecast, hour.model.sigma2)
                ranges[sign] = low, min(high, config.TRANSFORMER_PU-hour.forecast["pcc"] if sign > 0 else math.inf)
            low, high = ranges[sign]
            if low <= abs(a) <= high and c <= hour.budget:
                out.setdefault(i, [(0., 0.)]).append((a, c))
    return out


def worth(hour, u):
    """psi sum_R w_R [E_R(u) - E_R(0)] in CNY."""
    gain = 0.
    for k, rival in hour.rivals.items():
        d, G, W = separation(hour.lead, rival, hour.model.sigma2)
        z = d+G@u
        gain += hour.weights[k]*(expected_evidence(hour.needs(k), float(z@W@z))
                                 -expected_evidence(hour.needs(k), float(d@W@d)))
    return psi()*gain


# ------------------------------------------------------------------ a start: the best order among a few customers
def _expected(delta, q):
    """expected_evidence of an array of separations."""
    q = np.maximum(q, 0.)
    s = np.sqrt(q)
    a = np.divide(q/2-delta, s, out=np.zeros_like(q), where=s > 0.)
    value = q/2-(q/2-delta)*ndtr(a)-s*np.exp(-a*a/2)/math.sqrt(2*math.pi)
    return np.where(s > 0., value, min(delta, 0.))


def enumerate_orders(hour, groups):
    """(net worth, order) of the best combination of the offers in `groups`, every one of them scored."""
    meters, options = list(groups), [np.asarray(g) for g in groups.values()]
    best = 0., np.zeros(hour.model.n)
    if not meters:
        return best
    dims = [len(a) for a in options]
    low, high, y, dy = stacked(hour.views, hour.forecast, hour.model.sigma2)
    terms = [(hour.weights[k], hour.needs(k), *separation(hour.lead, rival, hour.model.sigma2))
             for k, rival in hour.rivals.items()]
    for start in range(1, math.prod(dims), BATCH):
        keys = np.unravel_index(np.arange(start, min(start+BATCH, math.prod(dims))), dims)
        u = np.column_stack([a[key, 0] for a, key in zip(options, keys)])
        c = sum(a[key, 1] for a, key in zip(options, keys))
        allowed = ((c <= hour.budget+config.COST_TOL) & (np.abs(u).sum(1) <= hour.cap+config.POWER_TOL)
                   & (hour.forecast["pcc"]+u.sum(1) <= config.TRANSFORMER_PU))
        u, c = u[allowed], c[allowed]
        v = y+u@dy[:, meters].T
        allowed = np.all((v >= low) & (v <= high), axis=1)
        u, c = u[allowed], c[allowed]
        if not len(u):
            continue
        value = -c
        for w, delta, d, G, W in terms:
            diff = d+u@G[:, meters].T
            q = np.sum((diff@W)*diff, axis=1)
            value += psi()*w*(_expected(delta, q)-expected_evidence(delta, float(d@W@d)))
        i = int(np.argmax(value))
        if value[i] > best[0]:
            full = np.zeros(hour.model.n)
            full[meters] = u[i]
            best = float(value[i]), full
    return best


def shortlist(hour, groups):
    """The best order among the SHORTLIST customers whose single offers are worth most."""
    if len(groups) > config.SHORTLIST:
        best = {}
        for i, offers in groups.items():
            for a, _ in offers[1:]:
                u = np.zeros(hour.model.n)
                u[i] = a
                if within_limits(hour.views, u, hour.forecast, hour.model.sigma2):
                    best[i] = max(best.get(i, -math.inf), worth(hour, u))
        keep = sorted(best, key=best.get, reverse=True)[:config.SHORTLIST]
        groups = {i: g for i, g in groups.items() if i in keep}
    return enumerate_orders(hour, groups)


# ------------------------------------------------------------------ the MIQP
def _slope(delta, q):
    """d expected_evidence / d q."""
    b = (delta-q/2)/math.sqrt(q)
    return .5*ndtr(b)-math.exp(-b*b/2)/math.sqrt(2*math.pi)/(2*math.sqrt(q))


def _upper_bound(delta, touch, top):
    """Points of a piecewise linear function above expected_evidence(delta, .) on [0, top] for delta < 1/2, where it is
    concave, then convex, then concave: tangents at `touch` on the concave parts, chords on the convex one."""
    r = math.sqrt(1-2*delta)
    lo, hi = max(1-r, 0.)**2, (1+r)**2
    top = max(top, *touch)
    f = lambda q: expected_evidence(delta, q)
    g = lambda q: _slope(delta, q) if q > 0 else .5

    def tangents(ps):
        pts = [(ps[0], f(ps[0]))]
        for a, b in zip(ps, ps[1:]):
            if g(a)-g(b) > 1e-12:
                z = min(max((f(b)-g(b)*b-f(a)+g(a)*a)/(g(a)-g(b)), a), b)
                pts.append((z, f(a)+g(a)*(z-a)))
            pts.append((b, f(b)))
        return pts
    left = sorted({0., lo, *[t for t in touch if 0. < t < lo]})
    mid = sorted({lo, hi, *[t for t in touch if lo < t < hi]})
    right = sorted({hi, top, *[t for t in touch if hi < t < top]})
    pts = tangents(left)+[(t, f(t)) for t in mid[1:]]+tangents(right)[1:]
    return [a for a, _ in pts], [b for _, b in pts]


def order_miqp(hour, groups, start):
    """The MIQP from the order `start`. Returns (net worth, order, its bound, Gurobi's status: 2 within the gap, 9 time)."""
    offers = [(i, a, c) for i, g in groups.items() for a, c in g[1:]]
    n, N, zero = hour.model.n, len(offers), np.zeros(hour.model.n)
    if not N:
        return 0., zero, 0., gp.GRB.OPTIMAL
    P = np.zeros((n, N))
    for k, (i, a, _) in enumerate(offers):
        P[i, k] = a
    cost = np.array([c for _, _, c in offers])
    with gp.Model(env=env()) as m:
        m.Params.OutputFlag, m.Params.TimeLimit, m.Params.NonConvex, m.Params.Threads = 0, config.ORDER_SECONDS, 2, 1
        m.Params.MIPGap = config.ORDER_GAP
        x = m.addMVar(N, vtype=gp.GRB.BINARY)
        buy = m.addMVar(1, vtype=gp.GRB.BINARY)
        for i in groups:
            m.addConstr(gp.quicksum(x[k] for k, o in enumerate(offers) if o[0] == i) <= 1)
        m.addConstr(x.sum() <= N*buy[0])
        m.addConstr(cost@x <= hour.budget)
        m.addConstr(np.abs(P).sum(0)@x <= hour.cap)
        m.addConstr(P.sum(0)@x <= config.TRANSFORMER_PU-hour.forecast["pcc"])
        low, high, y, dy = stacked(hour.views, hour.forecast, hour.model.sigma2)
        D = dy@P
        big = np.abs(D).sum(1)+np.abs(y)+abs(low)+abs(high)+1.
        m.addConstr(D@x-big[:, None]@buy >= low-y-big)         # the band binds only when something is bought
        m.addConstr(D@x+big[:, None]@buy <= high-y+big)
        objective, base, parts = -cost@x, 0., []
        for name, rival in hour.rivals.items():
            d, G, W = separation(hour.lead, rival, hour.model.sigma2)
            delta, A = hour.needs(name), G@P
            H, lin, c0 = A.T@W@A, 2*(d@W@A), float(d@W@d)
            q = m.addVar(lb=0.)
            t = m.addVar(lb=-gp.GRB.INFINITY)
            m.addConstr(t <= delta)
            top = 40.+20*max(delta, CONCAVE_FROM)
            grid = list(np.geomspace(1e-3, top, config.ORDER_CUTS))
            if delta >= CONCAVE_FROM:
                m.addConstr(q <= c0+lin@x+x@H@x)
                for qk in grid:
                    m.addConstr(t <= expected_evidence(delta, qk)+_slope(delta, qk)*(q-qk))
                pieces = None
            else:
                m.addConstr(q == c0+lin@x+x@H@x)
                upper = m.addVar(lb=-gp.GRB.INFINITY)
                m.addConstr(t <= upper)
                pieces = [grid, upper, top, m.addGenConstrPWL(q, upper, *_upper_bound(delta, grid, top))]
            parts.append((q, t, delta, c0, lin, H, pieces))
            objective = objective+psi()*hour.weights[name]*t
            base += psi()*hour.weights[name]*expected_evidence(delta, c0)
        m.setObjective(objective-base, gp.GRB.MAXIMIZE)
        if np.any(start):
            x0 = np.zeros(N)
            for k, (i, a, _) in enumerate(offers):
                if abs(start[i]-a) < 1e-12:
                    x0[k] = 1.
            x.Start, buy.Start = x0, np.ones(1)
        t0 = time.perf_counter()
        for _ in range(config.ORDER_ROUNDS):
            m.Params.TimeLimit = max(1., config.ORDER_SECONDS-(time.perf_counter()-t0))
            m.optimize()
            if m.SolCount == 0 or m.Status != gp.GRB.OPTIMAL:
                break
            xs, added = x.X, 0
            for q, t, delta, c0, lin, H, pieces in parts:       # a tangent where the bound is not yet tight
                qs = max(float(c0+lin@xs+xs@H@xs), 1e-6)
                if t.X <= expected_evidence(delta, qs)+1e-6:
                    continue
                if pieces is None:
                    m.addConstr(t <= expected_evidence(delta, qs)+_slope(delta, qs)*(q-qs))
                else:
                    pieces[0].append(qs)
                    m.remove(pieces[3])
                    pieces[3] = m.addGenConstrPWL(q, pieces[1], *_upper_bound(delta, pieces[0], pieces[2]))
                added += 1
            if not added:
                break
            x.Start = xs
        status = int(m.Status)
        if m.SolCount == 0:
            return 0., zero, math.inf, status
        chosen = x.X > .5
        u, bound = P@chosen, float(m.ObjBound)
        J = worth(hour, u)-float(cost@chosen) if chosen.any() else 0.
    if J < 0:
        u, J = zero, 0.
    return J, u, max(bound, J), status


def best_order(hour):
    """PROP's order: (pu per meter or None when none is worth its price, dict(offered, kept, J, bound, status, seconds)).
    J and bound in CNY."""
    t0 = time.perf_counter()
    groups = menu(hour)
    J0, u0 = shortlist(hour, groups)
    J, u, bound, status = order_miqp(hour, groups, u0)
    if J0 >= J:
        J, u = J0, u0
    info = dict(offered=sum(map(len, hour.offers.values())), kept=sum(len(g)-1 for g in groups.values()), J=float(J),
                bound=float(bound), status=status, seconds=time.perf_counter()-t0)
    return (u if J > 0 and np.any(u) else None), info
