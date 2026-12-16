"""Build the robust design problem from the same locked records as the binary study."""
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
import math

import numpy as np

from box_check import bounds, noon
from probe.model import BASE, CFG, EFF, K, boxfit, build, costs, fit_tree
from probe.certificates import CheckedDomain, fixed
from probe.screen import equipment, voltage_limits

from .algebra import construct, family, interventions, mask, members, menu, require

FLOOR = 4
UNIT = EFF*FLOOR
ENDS = (np.nextafter(14*EFF, -np.inf), np.nextafter(18*EFF, np.inf))


def subset(inputs, s):
    return tuple(sorted(i for j in members(s, len(inputs.laterals)) for i in inputs.laterals[j]))


def lead_group(inputs):
    s = mask(j for j, homes in enumerate(inputs.laterals) if set(homes) <= set(inputs.group))
    require(subset(inputs, s) == inputs.group and 2 <= s.bit_count() < len(inputs.laterals),
            "Not a proper union of laterals")
    return s


def devices(inputs):
    out = {}
    for j, homes in enumerate(inputs.laterals):
        for i in homes:
            if min(inputs.room_up[i], inputs.room_down[i]) >= K/BASE:
                out[j] = i
                break
    return out


def controls(inputs, flex):
    bids = tuple(interventions(tuple(flex)))
    u = np.zeros((len(bids), len(inputs.room_up)))
    for k, (i, j) in enumerate(bids):
        if i >= 0:
            u[k, flex[i]] = K/BASE
        if j >= 0:
            u[k, flex[j]] = -K/BASE
    return bids, u


def envelopes(h, bids, u):
    """Exact box extrema for any one additional group, even outside the shortlist.

    For each terminal, minimize/maximize each of the four corner flows over
    all proper subsets containing its lateral. Sort the other d-1 contributions
    to choose exactly the best p others for p=1,...,d-2. Include the flat tree.
    """
    inp = h.inputs
    p, q, v = noon(inp)
    d = len(inp.laterals)
    np.testing.assert_allclose([*p_to_float(p), *p_to_float(q), float(v)], [*h.p, *h.q, h.v0sq],
                               rtol=1e-12, atol=1e-14)
    band = voltage_limits(h)
    low, high = [Fraction(float(x))**2 for x in band]
    require(low <= v <= high, "Source voltage")
    rows = []
    for j, ((i, l), a, quoted) in enumerate(zip(bids, u, costs(u), strict=True)):
        eq = equipment(h, a)
        after = [x + Fraction(int(np.sign(shift))*3, 200) for x, shift in zip(p, a)]
        require(eq["room"] and eq["capacity"] and sum(after)**2+sum(q)**2 <= 1, "Device limit")
        require(quoted*10 == (0 if i < 0 else 36 if l < 0 else 156), "Tariff")
        flat = bounds(inp, FLOOR, after, q, v, False)
        block = [(sum(after[k] for k in group), sum(q[k] for k in group))
                 for group in inp.laterals]
        corners = [[(r*ap + x*aq)/400 for ap, aq in block]
                   for r in (FLOOR, CFG["segment_r_max_mohm"])
                   for x in (0, CFG["segment_x_max_mohm"])]
        box = [None]*len(p)
        for ix, group in enumerate(inp.laterals):
            least = most = Fraction(0)
            for vals in corners:
                other = sorted(vals[:ix]+vals[ix+1:])
                lo = hi = vals[ix]
                for k in range(d-2):
                    lo += other[k]
                    hi += other[-1-k]
                    least, most = min(least, lo), max(most, hi)
            for k in group:
                x, y = flat[k][0]-most, flat[k][1]-least
                require(low <= x <= y <= high, "Insufficient voltage margin")
                box[k] = (float(x), float(y))
        vmin, vmax = math.sqrt(min(x for x, _ in box)), math.sqrt(max(y for _, y in box))
        rows.append(dict(index=j, bid=[i, l], cost=quoted, **eq, v2=box, vmin=vmin, vmax=vmax,
                         margin=min(vmin-band[0], band[1]-vmax)))
    return dict(source=float(v), band=band, controls=rows)


def p_to_float(x):
    return list(map(float, x))


def endpoints(tree, group, cap):
    """Certify an interval at the floor, including the two desired endpoints.

    Work one floating-point step farther out on either end, to make the
    inclusion exact even if EFF is inexact. All true decisions in the
    normalized response game use the ratio to the same 4*EFF.
    """
    trunk = tree.family.index(tuple(range(tree.Z.shape[1])))
    extra = tree.family.index(group) if group else None
    require(Fraction(ENDS[0]) <= Fraction(UNIT)*7/2 and
            Fraction(ENDS[1]) >= Fraction(UNIT)*9/2, "Insufficient trunk spacing")
    score = tree.score(tree.fit)
    item = dict(fit=tree.fit, score=score, penalty=tree.penalty, gap=tree.fit_gap,
                raw_error=abs(score-tree.check["raw_score"]), trunk=trunk, extra=extra, points=[])
    if score-tree.fit_gap > cap:
        return dict(**item, status="eliminated")
    require(score < cap, "Ambiguous gate")
    check = CheckedDomain(tree.domain(cap))
    check.require(fixed(tree.fit))
    fixed_idx = [trunk]+([extra] if group else [])
    free = np.setdiff1d(np.arange(len(tree.lo)), fixed_idx)
    for t in ENDS:
        x = tree.lo.copy()
        x[trunk] = t
        rhs = tree.c-tree.A[:, fixed_idx]@x[fixed_idx]
        x[free], gap = boxfit(tree.A[:, free], rhs, tree.lo[free], tree.hi[free])
        val = tree.score(x)
        if val > cap:
            return dict(**item, status="missed", endpoint=t, score_at_end=val, gap_at_end=gap)
        check.require(fixed(x))
        item["points"].append(dict(x=x, gap=gap, score=val, slack=cap-val))
    return dict(**item, status="covered")


@dataclass
class Network:
    h: object
    cap: float
    flex: dict
    reporters: list
    bids: tuple
    u: np.ndarray
    trees: dict
    fit: np.ndarray
    game: object
    evidence: dict

    def control(self, act):
        return self.bids.index((act.up, act.down))


def network(inputs):
    """Pass only design data to this function. No generator label or simulator."""
    h = build(inputs, FLOOR)
    cap, pair = h.gate("broad")
    require(pair is not None, "Missing initial pair")
    lead = lead_group(inputs)
    d = len(inputs.laterals)
    flex = devices(inputs)
    reporters = [homes[0] for homes in inputs.laterals]
    bids, u = controls(inputs, flex)
    screen = envelopes(h, bids, u)
    trees, data, fit = {}, {}, []
    for s in family(d, lead):
        group = subset(inputs, s)
        t = (h.trees[0] if s == 0 else h.trees[1] if s == lead else
             fit_tree(h.model, inputs.laterals, group, FLOOR))
        e = data[s] = endpoints(t, group, cap)
        if e["status"] == "eliminated":
            continue
        require(e["status"] == "covered", f"Find alternate interval for {s}")
        trees[s] = t
        fit.append([t.fit[e["trunk"]]/UNIT, t.fit[e["extra"]]/UNIT if s else 0.])
    g = construct(trees, menu(d, flex))
    evidence = dict(d=d, hours=len(inputs.history["P"]), n=h.model.n, beta=h.beta,
                    allowance=h.allowance("broad"), cap=cap, lead=lead, group=inputs.group,
                    sigma2=h.model.sigma2, devices=flex, reporters=reporters, screen=screen, trees=data,
                    offers=len(g.actions), candidates=len(g.groups), pairs=len(g.pairs))
    return Network(h, cap, flex, reporters, bids, u, trees, np.asarray(fit), g, evidence)


def universal(net):
    """All flat, two- and three-lateral witnesses needed for the extremal proofs."""
    h = net.h
    d = len(h.inputs.laterals)
    evidence = {0: net.evidence["trees"][0]}
    for size in (2, 3):
        if size >= d:
            continue
        for ids in combinations(range(d), size):
            s = mask(ids)
            if s in net.evidence["trees"]:
                evidence[s] = net.evidence["trees"][s]
                continue
            group = subset(h.inputs, s)
            tree = fit_tree(h.model, h.inputs.laterals, group, FLOOR)
            evidence[s] = endpoints(tree, group, net.cap)
    return evidence
