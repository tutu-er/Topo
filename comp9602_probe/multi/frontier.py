"""Exact 0..96 reading frontier for 12 laterals, 48 trials and 172.8 CNY.

The compatible flat, two-, three- and four-lateral trees must admit the
common interval. See the derivations accompanying this release. Fractions
here are TOTAL distance in units of G until explicitly divided by N.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations

from .algebra import Action, IDLE, require

N, D, L, COST = 48, 12, 66, 1728
TWO = F(4, 3)


@dataclass(frozen=True, order=True)
class Bound:
    total: F
    reason: str
    slots: int
    transfers: int          # Number of transfer readings t, not trials
    free: int
    pulses: int             # Number of pulse trials P
    moves: int              # Number of transfer trials Q

    def record(self):
        return {**vars(self), "total": str(self.total)}


def witness(s, t, f, P, Q):
    """Upper bound for designs with prescribed counts, even if counts are unrealizable.

    Delete the reference and its edges. A component with no pulse anchor
    is free, all others are anchored. The number of redundant comparisons
    R is the sum of transfer cycles and the excess anchors over one per
    anchored component. A free component needs at least three vertices.
    """
    p = s-t                  # pulse readings
    H = 2*P-p                # one-meter pulse trials
    R = s-L+f
    c = F(p+2*P, 3)          # total precision on the common pulse shift
    u = 2*L-s-2*t            # lower bound on vertices read by one pulse only
    require(f >= 0 and t >= 2*f and R >= 0 and c > 0 and u > 0, "Invalid relaxation")

    def give(v, reason):
        return Bound(v, reason, s, t, f, P, Q)

    # A small component (one or two vertices) with a single pulse anchor
    # can be isolated by a feasible rival. Extra anchors cover at most 2R
    # singleton slots. Larger anchored components use >=2 transfers each.
    if H > 2*R+(t-2*f)//2:
        return give(1-1/c, "single pulse")

    # A lone transfer cut exposing one or two vertices with no anchor
    # admits a one-reading rival of total score 1. In the following cases
    # it is either unavoidable or the components require an impossible
    # partition of two double transfers into two disjoint three-edge paths.
    if t == 2*f+1 and H == 2*R and (R == 0 or f == 2):
        return give(F(1), "odd transfer count")
    if t == 4 and (f == 2 or (f == 1 and R == 0 and H == 1)):
        return give(F(1), "two paths")
    if t == 1:
        # Otherwise both endpoints of the only transfer must be anchored,
        # adding at least one to u.
        u += 1

    # Two private edges in one double pulse share a lateral. A triple
    # against the pair of other endpoints changes just those two labels.
    # If the transfer in the preceding case is unprotected, its score is
    # 1, also bounded by these expressions.
    if u > p-P:
        return give(TWO-TWO**2/c, "two edges in one pulse")
    return give(TWO-F(4, 9)/c, "one edge in a double pulse")


def candidates(s):
    """Scan aggregate integer counts only. No scan of action sequences."""
    for t in range(s+1):
        p = s-t
        for Q in range((t+1)//2, min(t, COST//156)+1):
            for P in range((p+1)//2, min(p, N-Q, (COST-156*Q)//36)+1):
                for f in range(max(0, L-s), t//2+1):
                    yield witness(s, t, f, P, Q)


@lru_cache(maxsize=1)
def upper_curve():
    """Monotone envelope for a cap, allowing an unused reading budget."""
    out = []
    best = Bound(F(0), "insufficient budget", 0, 0, 0, 0, 0)
    for s in range(2*N+1):
        trials = list(candidates(s))
        best = max(best, max(trials, default=best))
        out.append((best, len(trials)))
    return tuple(out)


def pulse(i, *j):
    return Action(i, -1, tuple(sorted(j)))


def cycle_plan(s):
    """A cycle of length 3, 4 or 5. Reserve one hub to fix all outdegree parities."""
    r = {61: 5, 62: 4, 63: 4, 64: 3, 65: 3}[s]
    moves, used = [], set()
    for i in range(r):
        ends = tuple(sorted(((i-1) % r, (i+1) % r)))
        moves.append(Action(i, i+r, ends))
        for a in (i, i+r):
            used.update(tuple(sorted((a, b))) for b in ends)
    require(len(used) == 3*r, "Bad cycle incidence")
    hub = 10
    edges = [[] for i in range(11)]
    for i, j in combinations(range(D), 2):
        if (i, j) not in used and j != hub:
            edges[i].append(j)
    for i in range(hub):
        if len(edges[i]) % 2:
            edges[i].append(hub)
        else:
            edges[hub].append(i)
    orders = [pulse(i, *z[h:h+2]) for i, z in enumerate(edges) for h in range(0, len(z), 2)]
    if s == 63:
        orders.append(pulse(orders[0].up, orders[0].read[0]))
    if s in (64, 65):
        require(len(orders[-1].read) == 1, "Missing singleton at hub")
        orders.append(orders[-1])
        if s == 65:
            orders.append(pulse(orders[0].up, orders[0].read[0]))
    return orders+moves


def owned(i):
    return [(i+h) % 11 for h in range(1, 6)]+[11]


def extend_singles(orders, count):
    """Extend distinct one-meter pulses to two meters without changing trials."""
    for j, act in enumerate(orders):
        if not count:
            break
        if len(act.read) == 1:
            other = next(k for k in owned(act.up) if k != act.read[0])
            orders[j] = pulse(act.up, act.read[0], other)
            count -= 1
    require(count == 0, "Insufficient single-meter pulses")
    return orders


def pulse_plan(s):
    """Ordinary pulse designs before it is possible to avoid paired private edges."""
    r = min(10, s-L)
    out = []
    for i in range(11):
        a, b, c, d, e, f = owned(i)
        if i < r//2:
            out.extend([pulse(i, a), pulse(i, b)]*2)
        else:
            out.append(pulse(i, a, b))
        out.extend([pulse(i, c, d), pulse(i, e, f)])
    if r % 2:
        out.append(pulse(0, owned(0)[2]))
    return extend_singles(out, max(0, s-76))


def separated_plan(s):
    """One transfer at 86/87. From 88 on, every double pulse repeats an edge."""
    out = []
    if s <= 87:
        out += [Action(0, 1, (2, 3)), pulse(0, 4, 5), pulse(0, 4, 11),
                pulse(1, 2, 4), pulse(1, 3, 5), pulse(1, 6, 0), pulse(1, 6, 11)]
        if s == 87:
            out.append(pulse(0, 4))
    for i in range(2 if s <= 87 else 0, 11):
        a, b, c, d, e, f = owned(i)
        if i < min(2, s-88):
            out += [pulse(i, a), pulse(i, c), pulse(i, c)]
        else:
            out.append(pulse(i, a, c))
        out += [pulse(i, b, d), pulse(i, a, e), pulse(i, b, f)]
    return extend_singles(out, max(0, s-90))


def plan(s, active=range(11)):
    """Relabel the first 11 actuators in increasing order. Use idle below 61."""
    active = tuple(sorted(set(active)))
    require(set(active) <= set(range(D)) and 11 <= len(active) <= 12, "Insufficient access")
    require(0 <= s <= 2*N and isinstance(s, int), "Invalid reading limit")
    idx = active[:11]+tuple(set(range(D))-set(active[:11]))
    if s < 61:
        return [IDLE]*N
    source = cycle_plan(s) if s < L else pulse_plan(s) if s < 86 else separated_plan(s)
    orders = [Action(idx[a.up], idx[a.down] if a.down >= 0 else -1,
                     tuple(sorted(idx[v] for v in a.read))) for a in source]
    require(len(orders) <= N and sum(len(a.read) for a in orders) == s
            and sum(a.price for a in orders) <= COST, "Infeasible schedule")
    return orders+[IDLE]*(N-len(orders))
