"""Construct and certify a 4,083-way decision at integer K=3136.

The design gives each cross edge of K(6,6) one pulse reading
and each within-part edge two. The primary assignment never pairs
two cross edges in one pulse. The same assignment achieves both
the unrestricted and zero-offset integer optima. The four offsets are rational numbers
in log likelihood units. The verifier needs no optimizer or simulation.
"""
from collections import Counter
from dataclasses import asdict
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, floor, comb

import numpy as np

from multi.algebra import Action, menu, proper, require
from multi.reliability_check import Q, S, UNIT, cdf, raw
from multi.solve import as_upper
from .converse import root, pair_lower, tails, ERROR
from .proof import normal, divup

LEVEL = 3136
LOG = (F(0), -F(3067, 1000), -F(103, 10), -F(12))
ALT = (F(0), -F(30691, 10000), -F(94, 10), -F(23, 2))
P = 10**15   # probability count unit; all rows fit signed int64


def assignment(active, clustered=False):
    """Relabel a template. The only lateral which need not actuate is 11."""
    core = sorted(set(active))
    require(len(core) in (11, 12) and set(core) <= set(range(12)), "Device access")
    perm = core[:11]+sorted(set(range(12))-set(core[:11]))
    orders = []

    def add(i, pair):
        orders.append(Action(perm[i], -1, tuple(sorted(perm[j] for j in pair))))

    owners = ((0, 4), (1, 4), (2, 5), (3, 5), (0, 1, 2, 3))
    if not clustered:
        for i in range(11):
            if i < 6:
                cross = [j+6 for j, group in enumerate(owners) if i not in group]+[11]
                same = [(i+1) % 6, (i+2) % 6]+([i+3] if i < 3 else [])
            else:
                cross = list(owners[i-6])
                same = [6+(i-6+j) % 5 for j in (1, 2)]+[11]
            # Across-part readings are each paired with a within-part
            # reading. Pair leftover readings without repeating a meter.
            rep = [same[0]]*2+same[1:]*2
            require(len(cross) <= len(rep), "Orientation")
            for x, y in zip(cross, rep):
                add(i, (x, y))
            for j in range(len(cross), len(rep), 2):
                add(i, rep[j:j+2])
        require(len(orders) == 48 and sum(o.price for o in orders) == 1728 and
                set(orders) <= set(menu(12, core)), "Resource or access violation")
        return orders
    for i in range(6):
        right = [j+6 for j, group in enumerate(owners) if i not in group]+[11]
        require(len(right) == 4, "Cross orientation")
        add(i, right[:2])
        add(i, right[2:])
    for j, group in enumerate(owners):
        for a in range(0, len(group), 2):
            add(j+6, group[a:a+2])
    # A cyclic tournament on five vertices and one arc each to the
    # sixth. Reading the three neighbor pairs doubles each arc.
    for start in (0, 6):
        for i in range(5):
            v = [start+(i+j) % 5 for j in (1, 2)]+[start+5]
            for j in range(3):
                add(start+i, (v[j-1], v[j]))
    require(len(orders) == 48 and sum(o.price for o in orders) == 1728 and
            set(orders) <= set(menu(12, core)), "Resource or access violation")
    return orders


def gram(orders):
    """U/(3c) is the unaveraged, centered squared length before 2G(K)."""
    x, y, b, c, diag = raw(orders)
    h, width = x.shape
    require(c == 192 and h == 4083 and width == 96 and np.max(abs(y)) <= 6, "Gram dimensions")
    require(min(diag) == 0 and diag[0] == 0, "Flat reference")
    a = np.zeros((h, h), np.int32)
    for j in range(0, h, 192):
        sl = slice(j, j+192)
        # Products including centering are below 2^22 in magnitude.
        cross = c*(x[sl]@y.T)-np.outer(b[sl], b)
        a[sl] = diag[sl, None]+diag-2*cross
    require(np.array_equal(a, a.T) and np.all(np.diag(a) == 0) and
            np.array_equal(a[0], diag), "Gram identities")
    np.fill_diagonal(a, 2**22)
    require(0 < np.min(a) and max(diag) < 2**22, "Coincident means")
    return a, diag


def margins(delta, code, k=LEVEL):
    """Enclose (D^2/2+delta)/D with D^2=2 G(k) code/(3c)."""
    d = 2*UNIT*k*int(code)/(3*192)
    m = d/2+delta
    require(m > 0, "Negative margin")
    return root(m*m/d)


def cap_norm(x):
    return cdf(ceil(x*Q))[1]


def conditional(a, b, r, step=Q//25):
    """Upper bound Pr[X>=a,Y<=b], unit-variance pair of correlation r.

    For h(t)=Phi((b-rt)/sqrt(1-r^2)), |h''| <= r^2/(4(1-r^2)).
    Integrate a linear interpolant exactly against phi plus its error.
    All scalar arguments have outward rounding. The passed a,r are
    lower endpoints, b is an upper endpoint. Require a>=b so replacing
    r by a smaller nonnegative value increases h on this interval.
    """
    require(0 < b <= a < 8 and 0 < r < 1, "Conditional integral parameters")
    sd, sdhi = root(1-r*r)

    def data(i):
        x = b-r*F(i, Q)
        h = cap_norm(x/(sd if x >= 0 else sdhi))
        return (*normal(i), h)
    l = floor(a*Q)
    left = data(l)
    val = cdf(-8*Q)[1]
    while l < 8*Q:
        j = min(l+step, 8*Q)
        right = data(j)
        p = left[1]-right[0]      # upper mass in units of 1/S
        # A lower bound on the first moment of (t-left)/(right-left).
        w = max(0, ((left[2]-right[3])*Q-l*p)//(j-l))
        err = ceil(S*F((j-l)**2, 32*Q**2)*r*r/(1-r*r))
        h, g = left[4], right[4]
        require(g <= h and 0 <= w <= p, "Conditional monotonicity or moment failed")
        val += divup(p*(h+err)-w*(h-g), S)
        l, left = j, right
    return F(val, S)


@lru_cache(maxsize=10000)
def arc(v, w, d, di, dj, log):
    """Failure mass assigned to one rival when the flat competitor loses."""
    a = margins(log[v]-log[w], d)[0]
    b = margins(log[v], di)[1]
    num = d+di-dj
    if num <= 0 or a >= 6 or a < b or num*num >= 4*d*di:
        return tails(a)[1]
    r = root(F(num*num, 4*d*di))[0]
    return min(tails(a)[1], conditional(a, b, r))


def uniform_rows(a, groups, k, log):
    """Sum all pairwise tails by exact integer lookup, rounded upward."""
    rows = np.zeros(len(groups), np.int64)
    require(P*len(groups) < 2**63, "Tail table range")
    for v in np.unique(groups):
        i = np.flatnonzero(groups == v)
        for w in np.unique(groups):
            j = np.flatnonzero(groups == w)
            block = a[np.ix_(i, j)]
            keys = np.unique(block)
            lookup = np.zeros(max(map(int, keys[keys != 2**22]), default=0)+1, np.int64)
            for key in keys:
                d = int(key)
                if d != 2**22:
                    z = margins(log[v]-log[w], d, k)[0]
                    lookup[key] = ceil(P*tails(z)[1])
            block[block == 2**22] = 0
            rows[i] += lookup[block].sum(axis=1)
    return rows


def zero_upper(a, diag, groups):
    """Same plan as for K=3136, equal offsets, K=5176."""
    k = 5176
    raw = uniform_rows(a, groups, k, (F(0),)*4)
    one, two = np.flatnonzero(groups == 1), np.flatnonzero(groups == 2)
    ids = np.r_[one, two]
    dots = diag[ids, None]+diag[ids]-a[np.ix_(ids, ids)]
    require(dots.max() < 0 and np.all(a[np.ix_(one, one)][~np.eye(36, dtype=bool)] == 1536),
            "Signs of pair correlations")
    d1, d2 = margins(F(0), 764, k), margins(F(0), 1520, k)
    cross = a[np.ix_(one, two)]
    require(np.count_nonzero(cross == 2300) == 1044, "Mixed comparison count")
    # The primary 66 directional errors have negative correlations.
    # Count 630 and 1044 useful intersections, and all triples.
    m = root(F(1, 191*95))[1]
    pair = 630*pair_lower(d1[1], F(1, 191))+1044*pair_lower(d1[1], m, d2[1])
    q, p = tails(d1[0])[1], tails(d2[0])[1]
    triple = sum(comb(36, r)*comb(30, 3-r)*q**r*p**(3-r) for r in range(4))
    flat = F(int(raw[0]), P)-pair+triple
    rest = F(int(max(raw[1:])), P)
    require(max(flat, rest) <= ERROR, "Equal-offset risk too large")
    return dict(k=k, initial=as_upper(F(int(raw[0]), P)), flat=as_upper(flat), other=as_upper(rest))


def upper(orders, clustered=False):
    log = ALT if clustered else LOG
    a, diag = gram(orders)
    groups = np.array([0 if s == 0 else 3 if s.bit_count() > 2 else
                       1 if diag[i] == 764 else 2 for i, s in enumerate(proper(12))])
    require(np.bincount(groups).tolist() == [1, 36, 30, 4016] and
            set(diag[groups == 2]) == {1520}, "Distance classes")
    s = np.flatnonzero(groups == 1)
    z = a[np.ix_(s, s)]
    require(np.all((z == 1536).sum(1) == 35-int(clustered)) and
            np.all((z == 2304).sum(1) == int(clustered)),
            "Cross-pulse correlations")
    union = uniform_rows(a, groups, LEVEL, log)
    corrected = union.copy()
    # For the 36 single-hit declarations against the flat truth, the
    # other-trial correlations are -1/191. All correlations are negative.
    lo, hi = margins(-log[1], 764)
    sub = (612 if clustered else 630)*pair_lower(hi, F(1, 191))-comb(36, 3)*tails(lo)[1]**3
    corrected[0] -= floor(P*sub)
    for i in np.flatnonzero((groups == 1) | (groups == 2)):
        # First charge losing to flat. Then charge each remaining rival
        # only on the event the true decision beat flat.
        v = int(groups[i])
        di = int(diag[i])
        total = ceil(P*tails(margins(log[v], di)[0])[1])
        counts = Counter(zip(groups, a[i], diag))
        for (w, d, dj), count in counts.items():
            if w and d != 2**22:
                rate = arc(v, int(w), int(d), di, int(dj), log)
                total += count*ceil(P*rate)
        corrected[i] = total
    require(min(corrected) >= 0 and max(corrected) <= ERROR*P, "Joint decision risk")
    require(np.all(corrected <= union), "Correction increased risk")

    def maxima(data):
        return [as_upper(F(int(max(data[groups == v])), P)) for v in range(4)]
    i, j = np.unravel_index(np.argmin(a), a.shape)
    extra = {} if clustered else dict(equal=zero_upper(a, diag, groups))
    return dict(**extra, k=LEVEL, penalty=[str(v) for v in log], slots=sum(len(op.read) for op in orders),
                orders=list(map(asdict, orders)), cost10=sum(op.price for op in orders),
                pairs=comb(len(groups), 2), minimum=str(F(int(a.min()), 48*3*192)),
                worst_pair=[proper(12)[q] for q in (i, j)], classes=groups,
                raw=union, corrected=corrected, scale=P, initial=maxima(union), final=maxima(corrected))
