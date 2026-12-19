"""Compare hourly order selectors on a common, finite menu of Probe offers."""
from collections import defaultdict
import math
import os
import time
from types import SimpleNamespace

for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.special import ndtr

from topo.method import probe
from topo.runs import node_probe
from topo.runs.node_study import BASE_KW, M


HOMES = 12
BATCH = 8192


def expected_gain(delta, q):
    """Vector form of Eq. (15)'s per-rival term (T0), for a batch of orders."""
    q = np.maximum(q, 0.)
    s = np.sqrt(q)
    a = np.divide(q/2-delta, s, out=np.zeros_like(q), where=s > 0.)
    value = q/2-(q/2-delta)*ndtr(a)-s*np.exp(-a*a/2)/math.sqrt(2*math.pi)
    return np.where(s > 0., value, min(delta, 0.))


def menu(case, budget):
    """{meter: [(0, 0), (signed pu, CNY), ...]}: the operator's filter. With case.offers (the participants' own menus,
    topo.runs.households: the A set's homes and, since OF, 2026-12-19, the M set's microgrids, each formed before any
    network limit or budget) the offers that keep every tree's voltages in the band, the PCC within the transformer,
    and cost at most the budget: an offer outside them is dropped, never resized, and every other is kept exactly.
    Without offers (the legacy worlds, households.Flat and Rooms, for replays of their rows; the order benches) the
    room-based blocks (probe.feasible_blocks: the room clipped to the band and the budget, then cut in four sizes)."""
    ps = node_probe.PS
    groups = defaultdict(lambda: [(0., 0.)])
    offers = getattr(case, "offers", None)
    if offers is not None:
        trees = [case.lead, *case.rivals.values()]
        for i, opts in offers.items():
            bands = {}
            for a, c in opts:
                sign = 1. if a > 0 else -1.
                if sign not in bands:
                    low, high = probe.band_interval(trees, i, sign, case.forecast, case.model.sigma2, ps)
                    bands[sign] = (low, min(high, ps.transformer-case.forecast["pcc"] if sign > 0 else math.inf))
                low, high = bands[sign]
                if low <= abs(a) <= high and c <= budget:
                    groups[i].append((a, c))
        return groups
    for i, a, c in probe.feasible_blocks(case.model, case.lead, case.rivals, case.forecast,
                                         case.up, case.down, budget, BASE_KW, ps):
        groups[i].append((a, c))
    return groups


def predictions(case):
    ps = node_probe.PS
    sv = math.sqrt(case.model.sigma2)/2
    root = case.forecast["v0sq"]
    low, high = root-(ps.band[1]-ps.z*sv)**2, root-(ps.band[0]+ps.z*sv)**2
    trees = [case.lead, *case.rivals.values()]
    ys = np.concatenate([tree["y"] for tree in trees])
    dy = np.vstack([tree["dy"] for tree in trees])
    return low, high, ys, dy


def weight(case, k):
    """Question k's weight in the objective (probe_cert.question_weights, HG-W's w_R = 2 p_R with STAKES; 1 without)."""
    return getattr(case, "weight", {}).get(k, 1.)


def margin_of(case):
    """The closure margin m that the case's states count against (state "high" = m - delta, so delta = m - high):
    case.margin, which probe_cert.order sets from probe_cert.M when it is called; M
    (node_study's 4.6) without it. Until the P0 review (2026-12-17) every path here used M, so an arm that changed
    probe_cert.M alone (phase R's C arms) was solved with delta + 4.6 - m instead of delta."""
    return getattr(case, "margin", M)


def exact(case, budget, groups=None):
    """Enumerate all complete orders. Include zero even when its voltage is outside the band. groups: `menu(case,
    budget)` when the caller has it (probe_cert.order builds it once per hour)."""
    groups = menu(case, budget) if groups is None else groups
    indices = list(groups)
    options = [np.asarray(groups[i]) for i in indices]
    dims = [len(a) for a in options]
    total = math.prod(dims)
    best, feasible_count = (0., np.zeros(case.model.n), 0.), 1
    if not indices:
        return (*best, total, feasible_count, len(indices))
    low, high, y, dy = predictions(case)
    ps = node_probe.PS
    m = margin_of(case)
    terms = [(weight(case, k), m-case.now[k]["high"], *probe.separation(case.lead, rival, case.model.sigma2))
             for k, rival in case.rivals.items()]
    for start in range(1, total, BATCH):
        keys = np.unravel_index(np.arange(start, min(start+BATCH, total)), dims)
        u = np.column_stack([a[key, 0] for a, key in zip(options, keys)])
        c = sum(a[key, 1] for a, key in zip(options, keys))
        allowed = ((c <= budget+1e-9)
                   & (np.abs(u).sum(1) <= case.max_total+1e-12)
                   & (np.count_nonzero(u, axis=1) <= HOMES)
                   & (case.forecast["pcc"]+u.sum(1) <= ps.transformer))
        u, c = u[allowed], c[allowed]
        v = y+u@dy[:, indices].T
        allowed = np.all((v >= low) & (v <= high), axis=1)
        u, c = u[allowed], c[allowed]
        feasible_count += len(u)
        if not len(u):
            continue
        value = -c
        for w, delta, d, G, W in terms:
            diff = d+u@G[:, indices].T
            q = np.sum((diff@W)*diff, axis=1)
            value += ps.psi*w*(expected_gain(delta, q)-probe.kappa(delta, float(d@W@d)))
        i = int(np.argmax(value))
        if value[i] > best[0]:
            full = np.zeros(case.model.n)
            full[indices] = u[i]
            best = float(value[i]), full, float(c[i])
    return (*best, total, feasible_count, len(indices))


def order_value(case, u):
    """psi [V(u) - V(0)] for one order (the production scalar terms)."""
    gain, m = 0., margin_of(case)
    for k, rival in case.rivals.items():
        d, G, W = probe.separation(case.lead, rival, case.model.sigma2)
        z = d+G@u
        gain += weight(case, k)*(probe.term(case.now[k], float(z@W@z), m, node_probe.PS.variant)
                                 -probe.term(case.now[k], float(d@W@d), m, node_probe.PS.variant))
    return node_probe.PS.psi*gain


def shortlist_exact(case, budget, K=6, groups=None):
    """Exact enumeration over the K customers whose best single offer carries the most evidence value (before its
    price, so that customers worth buying only together are kept). With at most K eligible customers it is the exact
    optimum of the menu. groups: `menu(case, budget)` when the caller has it. Returns (J, u, cost)."""
    whole = groups = menu(case, budget) if groups is None else groups
    if len(groups) > K:
        preds = [case.lead, *case.rivals.values()]
        best = {}
        for i, opts in groups.items():
            for a, _ in opts[1:]:
                u = np.zeros(case.model.n)
                u[i] = a
                if node_probe.band_ok(preds, u, case.forecast, case.model.sigma2):
                    best[i] = max(best.get(i, -math.inf), order_value(case, u))
        keep = sorted(best, key=best.get, reverse=True)[:K]
        mask = np.zeros(case.model.n)
        mask[keep] = 1.
        offers = getattr(case, "offers", None)
        case = SimpleNamespace(**{**vars(case), "up": case.up*mask, "down": case.down*mask,
                                  "offers": None if offers is None else {i: o for i, o in offers.items() if i in keep}})
        whole = None                                    # the shortlist's own menu
    j, u, c, *_ = exact(case, budget, whole)
    return j, u, c


KAPPA_CONCAVE = .5    # kappa(delta, .) is concave on (0, inf) iff delta >= 1/2: kappa'' = phi(b)/(4 sqrt q) [1/q -
                      # (delta/q + 1/2)^2], which is <= 0 for every q iff delta >= max_q (sqrt q - q/2) = 1/2


def kappa_slope(delta, q):
    """d kappa / d q for Z ~ N(q/2, q): Phi(b)/2 - phi(b)/(2 sqrt q), b = (delta - q/2)/sqrt q."""
    b = (delta-q/2)/math.sqrt(q)
    return .5*ndtr(b)-math.exp(-b*b/2)/math.sqrt(2*math.pi)/(2*math.sqrt(q))


def kappa_bends(delta):
    """For delta < 1/2, kappa(delta, .) is convex on [q-, q+] and concave outside it, q+- = (1 +- sqrt(1 - 2 delta))^2.
    Multiplying the bracket of kappa'' by q and taking the root, its sign is that of sqrt q - q/2 - delta, whose roots in
    s = sqrt q are 1 +- sqrt(1 - 2 delta). (delta <= 0: convex on (0, q+].)"""
    r = math.sqrt(1-2*delta)
    return max(1-r, 0.)**2, (1+r)**2


def kappa_upper(delta, touch, top):
    """Breakpoints (xs, ys) of a piecewise-linear U >= kappa(delta, .) for delta < 1/2, equal to kappa at every touch
    point: on the concave pieces [0, q-] and [q+, top] the least of the tangents at the touch points (consecutive
    tangents meet at their intersection), on the convex piece [q-, q+] the chords between them. Gurobi extends the last
    piece, the tangent at top, beyond top. At q = 0, kappa = 0 with slope 1/2."""
    lo, hi = kappa_bends(delta)
    top = max(top, *touch)

    def f(q):
        return probe.kappa(delta, q)

    def g(q):
        return kappa_slope(delta, q) if q > 0 else .5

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


def order_miqp(case, budget, seconds=20., cuts=40, start=None, rounds=12, gap=None, groups=None):
    """The hour's order as a binary quadratic program solved by Gurobi with a certificate.

    x_k in {0, 1} buys offer k (at most one per customer); u = P x. Each rival's separation q_j(x) = (d + G P x)' W
    (d + G P x) is a quadratic in binaries. The evidence term t_j <= kappa(delta_j, q_j) is replaced by a valid upper
    bound that is exact at chosen touch points, and t <= delta:
    - delta >= 1/2 (kappa concave): tangents at geometrically spaced q, with q <= q_j(x) (kappa nondecreasing);
    - delta < 1/2 (concave-convex-concave, kappa_bends): the piecewise-linear kappa_upper, with q = q_j(x).
    The solver maximises psi sum_j t_j - cost over the full menu, so its bound UB is an upper bound on the true optimum
    and the true J of its order (rescored with kappa) a lower bound. Refinement rounds add each rival's q at the
    solution as a touch point and solve again: the bound then equals the truth at that order, so the rounds stop at a
    proven optimum (finitely many orders) or at the time limit. groups: `menu(case, budget)` when the caller has it
    (probe_cert.order builds it once per hour). Returns (J, u, cost, UB, status)."""
    import gurobipy as gp
    from topo.method.model import env
    groups = menu(case, budget) if groups is None else groups
    offers = [(i, a, c) for i, opts in groups.items() for a, c in opts[1:]]
    n, N = case.model.n, len(offers)
    zero = np.zeros(n)
    if not N:
        return 0., zero, 0., 0., "empty"
    ps = node_probe.PS
    P = np.zeros((n, N))
    for k, (i, a, _) in enumerate(offers):
        P[i, k] = a
    cost = np.array([c for _, _, c in offers])
    m = gp.Model(env=env())
    m.Params.OutputFlag, m.Params.TimeLimit, m.Params.NonConvex, m.Params.Threads = 0, seconds, 2, 1
    if gap is not None:                 # stop each solve within this relative gap (probe_cert: 1%)
        m.Params.MIPGap = gap
    x = m.addMVar(N, vtype=gp.GRB.BINARY)
    buy = m.addMVar(1, vtype=gp.GRB.BINARY)
    for i in groups:
        m.addConstr(gp.quicksum(x[k] for k, o in enumerate(offers) if o[0] == i) <= 1)
    m.addConstr(x.sum() <= HOMES*buy[0])
    m.addConstr(cost@x <= budget)
    m.addConstr(np.abs(P).sum(0)@x <= case.max_total)
    m.addConstr(P.sum(0)@x <= ps.transformer-case.forecast["pcc"])
    low, high, y, dy = predictions(case)
    D = dy@P
    big = np.abs(D).sum(1)+np.abs(y)+abs(low)+abs(high)+1.
    B = big[:, None]
    m.addConstr(D@x-B@buy >= low-y-big)        # the band binds only when something is bought
    m.addConstr(D@x+B@buy <= high-y+big)
    obj = -cost@x
    base = 0.
    rivals = []
    for k_name, rival in case.rivals.items():
        d, G, W = probe.separation(case.lead, rival, case.model.sigma2)
        delta = margin_of(case)-case.now[k_name]["high"]
        A = G@P
        H = A.T@W@A
        lin = 2*(d@W@A)
        c0 = float(d@W@d)
        q = m.addVar(lb=0.)
        t = m.addVar(lb=-gp.GRB.INFINITY)
        m.addConstr(t <= delta)
        top = 40.+20*max(delta, KAPPA_CONCAVE)
        grid = list(np.geomspace(1e-3, top, cuts))
        if delta >= KAPPA_CONCAVE:
            m.addConstr(q <= c0+lin@x+x@H@x)
            for qk in grid:
                m.addConstr(t <= probe.kappa(delta, qk)+kappa_slope(delta, qk)*(q-qk))
            pwl = None
        else:
            m.addConstr(q == c0+lin@x+x@H@x)
            up = m.addVar(lb=-gp.GRB.INFINITY)
            m.addConstr(t <= up)
            pwl = [grid, up, top, m.addGenConstrPWL(q, up, *kappa_upper(delta, grid, top))]
        rivals.append((q, t, delta, c0, lin, H, pwl))
        obj = obj+ps.psi*weight(case, k_name)*t
        base += ps.psi*weight(case, k_name)*probe.kappa(delta, c0)
    m.setObjective(obj-base, gp.GRB.MAXIMIZE)
    if start is not None and np.any(start):
        x0 = np.zeros(N)
        for k, (i, a, _) in enumerate(offers):
            if abs(start[i]-a) < 1e-12:
                x0[k] = 1.
        x.Start = x0
        buy.Start = np.ones(1)
    t0 = time.perf_counter()
    for _ in range(rounds):
        m.Params.TimeLimit = max(1., seconds-(time.perf_counter()-t0))
        m.optimize()
        if m.SolCount == 0 or m.Status != 2:
            break
        xs = x.X
        added = 0
        for q, t, delta, c0, lin, H, pwl in rivals:
            qs = max(float(c0+lin@xs+xs@H@xs), 1e-6)
            if t.X <= probe.kappa(delta, qs)+1e-6:
                continue
            if pwl is None:
                m.addConstr(t <= probe.kappa(delta, qs)+kappa_slope(delta, qs)*(q-qs))
            else:
                pwl[0].append(qs)
                m.remove(pwl[3])
                pwl[3] = m.addGenConstrPWL(q, pwl[1], *kappa_upper(delta, pwl[0], pwl[2]))
            added += 1
        if not added:
            break
        x.Start = xs
    status = {2: "optimal", 9: "time limit"}.get(m.Status, str(m.Status))
    if m.SolCount == 0:
        return 0., zero, 0., float("inf"), status
    sel = x.X > .5
    u = P@sel
    c = float(cost@sel)
    J = order_value(case, u)-c if sel.any() else 0.
    if J < 0:
        u, c, J = zero, 0., 0.
    return J, u, c, max(float(m.ObjBound), J), status
