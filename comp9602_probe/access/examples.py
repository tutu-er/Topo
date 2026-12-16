"""Low-dimensional checks for the course report, separate from the LP solver."""
from fractions import Fraction as F
from itertools import combinations
from math import ceil, sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr, ndtri

from joint.converse import root, tails
from joint.policy import mix, stationary
from joint.proof import E, exact_values, fixed
from multi.algebra import Action, mask, members, menu, proper, require
from multi.experiment import direct
from multi.feeders import FLOOR, endpoints, subset
from multi.solve import as_upper
from probe.model import fit_tree
from .problem import aliases, design

EPS = .05


def factors():
    """K times the restricted fraction in the small-access limit."""
    u, v = -ndtri(EPS), -ndtri(EPS/2)
    # Closest margins share distance d between the center and each arm.
    d = brentq(lambda x: ndtr(v-x)+ndtr(-sqrt(3)*x/2)-EPS, 2*u, 2*v)
    return dict(u=u, v=v, d=d, single=3*u*u/float(E),
                double=1.5*d*d/float(E), double_mid=6*v*v/float(E),
                reduction=1-(d/(2*v))**2)


def six():
    """Compute both columns at three fixed plans, independently of the LP iterates."""
    task = design(3, 3, [0, 2], compress=False)
    # At fixed K minimize 2Q(a)+Q(c) on 2h+t=1. Derivative zero:
    # phi(c)/c = (17/6)phi(a)/a, a^2/c^2 = (1-17h/12)/h.
    def outer(c):
        return brentq(lambda a: np.log(17*c/(6*a))-(a*a-c*c)/2, c, 6.)
    c = brentq(lambda c: 2*ndtr(-outer(c))+ndtr(-c)-EPS, 1.64, 2.13)
    h_mid = c*c/(outer(c)**2+17*c*c/12)
    out = {}
    for label, h in (("distance", 12/29), ("midpoint", h_mid), ("joint", stationary(2))):
        # Use integer weights exactly on the slot boundary.
        m = 10**11
        z = round(h*m/2)
        n = [2*z, 0, 0, z, 0, 0, z, m-4*z]
        np.testing.assert_allclose(np.asarray(n)/m, mix(h, 1-2*h), atol=2.e-11)
        require(max(task.resources@np.asarray(n, dtype=np.int64)) <= 0, "Six-home resources")
        vals, rule = fixed(task.panel, n, EPS)
        neutral, _ = fixed(task.panel, n, EPS, "plain")
        out[label] = dict(h=h, t=1-2*h, k=vals, mid=neutral,
                          flat=ndtr(-rule.margin[:3]), counts=n)
    d = sqrt(float(E)*out["distance"]["k"]["k_high"]*12/29)
    out["risks"] = dict(d=d, flat=3*ndtr(-d/2), other=ndtr(-d/2)+2*ndtr(-sqrt(3)*d/2),
                        flat_lower=3*(ndtr(-d/2)-ndtr(-d)))
    return out


def visible_checks(net):
    """Test the full remote menu separately from the retained list."""
    checks = 0
    for d in range(3, 7):
        for s in range(1 << d):
            classes = aliases(proper(d), menu(d, members(s, d)))
            blind = [t for t in proper(d) if s & t == 0]
            require(classes == ([blind] if len(blind) > 1 else []), "Visibility rule")
            checks += 1
    active = mask(net.flex)
    h = net.h
    r = len(net.reporters)-len(net.flex)
    blind = [s for s in proper(len(net.reporters)) if s & active == 0]
    require(r == 5 and len(blind) == 2**r-r and
            aliases(blind, net.game.actions) == [blind], "N6 hidden groups")
    evidence = {}
    for s in blind[1:]:
        group = subset(h.inputs, s)
        tree = fit_tree(h.model, h.inputs.laterals, group, FLOOR)
        e = endpoints(tree, group, net.cap)
        require(e["status"] == "covered", "A physical witness needs compatible historical fits")
        evidence[str(s)] = e
    np.testing.assert_array_equal(net.game.groups, tuple(net.trees))
    require(net.evidence["trees"][0]["status"] == "covered", "Flat witness")
    return dict(checks=checks, active=sorted(net.flex), flat_class=blind, additional=evidence,
                slack=min(t["slack"] for e in evidence.values() for t in e["points"]))


def schedule(args, limited, continuous_lower):
    """An explicit plan at the first possible integer cap. No integer optimizer.

    Zero-based reporters 4 and 5. The two log offsets were chosen in
    development using linear Gaussian distances only. Recheck them
    at the integer precision with rational upper bounds on all tails.
    """
    r = len(limited)
    require(limited in ((4,), (4, 5)), "Schedule for the specified N6 rights only")
    task = design(*args, limited=limited, cap=r, compress=False)
    p, groups = task.panel, task.groups
    d, lead, _ = args
    free = [j for j in range(d) if j not in limited]
    orders = [Action(0, 2, (4, 5)), Action(0, -1, (6, 9))]
    for rep in range(2):
        for j, first in enumerate(free):
            pair = tuple(sorted((first, free[(j+1) % len(free)])))
            actuators = [i for i in (0, 1, 3, 10) if i not in pair]
            orders.append(Action(actuators[(j+rep) % len(actuators)], -1, pair))
    indices = [p.actions.index(o) for o in orders]
    indices += [0]*(48-len(indices))
    n = np.bincount(indices, minlength=p.m)
    k = ceil(continuous_lower)
    require(sum(n) == 48 and max(task.resources@n) <= 0, "Integer resources")
    close = [lead ^ (1 << j) for j in limited]
    gap = F(8, 100000) if r == 1 else F(554, 1000)
    price = [F(0) if s == lead else -gap if s in close else -F(94, 10) for s in groups]
    risks = [F(0)]*len(groups)
    for (i, j), f in zip(combinations(range(len(groups)), 2), exact_values(p, n), strict=True):
        d2 = E*k*f
        for u, v in [(i, j), (j, i)]:
            numer = d2/2+price[u]-price[v]
            require(d2 > 0 and numer > 0, "Positive decision margins")
            risks[u] += tails(root(numer*numer/d2)[0])[1]
    require(max(risks) <= F(1, 20), "Integer precision needs an extra sample")
    return dict(k=k, minimum_from=continuous_lower, cost=int(n@p.price)/10,
                slots=int(n@p.meters), idle=int(n[0]), order=indices,
                codes=[dict(up=a.up, down=a.down, read=a.read) for a in orders],
                offset=list(map(str, price)), risk_upper=list(map(as_upper, risks)))


def original_sets(net, limited, plan):
    """Run the general historical QCQP without the trunk elimination."""
    g = net.game
    n = np.bincount(plan["order"], minlength=len(g.actions))
    lead = net.evidence["lead"]
    block = [g.groups.index(s) for s in (lead, *(lead ^ (1 << j) for j in limited))]
    out = []
    for i, j in [(0, block[0]), *combinations(block, 2)]:
        pair = int(np.flatnonzero(np.all(g.pairs == [i, j], axis=1))[0])
        rec = direct(net, n, pair, 80)
        rec.pop("seconds")
        require(rec["lo"] <= rec["projected"] <= rec["hi"] and rec["hi"]-rec["lo"] < 1.e-5,
                "The direct historical interval must contain the reduced score")
        out.append(rec)
    return out
