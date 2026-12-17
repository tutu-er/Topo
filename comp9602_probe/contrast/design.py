"""Cost of separating all shared-line maps with two remote reporters.

Only the two price formulas need to be solved for general d. The small
integer schedules below are certificates for d=3 and d=12, not a rounding
algorithm for arbitrary access patterns. All payments are in yuan.
"""
from fractions import Fraction as F
from math import comb

CP, CT = F(18, 5), F(78, 5)
IDLE = -1       # unused second actuator, not a physical lateral


def _solve(horizon, D, rho, minimum_pulses):
    """Minimize CP*p+CT*t over p+rho*t >= D and the slot/pulse bounds."""
    t = max(F(), (D-F(horizon))/(rho-1))
    p = D-rho*t
    return None if p < minimum_pulses else (p, t, CP*p+CT*t)


def price(d, horizon, hits=2):
    """Return (pulse mass, transfer mass, minimum cost), or None.

    Exact for symmetric access with fractional trials. A lower bound if
    offers are removed. Requires the flat, pair and all-but-one witnesses.
    """
    if not isinstance(d, int) or d < 4 or horizon < 0 or hits <= 0:
        raise ValueError("Need d >= 4, nonnegative horizon and positive demand")
    A, D = d*F(hits)/2, comb(d, 2)*F(hits)/2
    return _solve(horizon, D, 2, A)


def separation(d, horizon, budget):
    """Inverse cost curve. The continuous optimum before any losses."""
    if not isinstance(d, int) or d < 4 or horizon < 0 or budget < 0:
        raise ValueError("Invalid dimension, horizon or budget")
    m, n, b = comb(d, 2), F(horizon), F(budget)
    return min(2*b/(m*CP), 2*(b+(CT-2*CP)*n)/(m*(CT-CP)), 4*n/(m+d))


def normalize(row):
    """Conventions for the actual command (smaller index increases)."""
    i, j, k, l = row
    if i < 0 or j < IDLE or min(k, l) < 0 or len(set(row)) != 4:
        raise ValueError("Use distinct actuators and two untouched reporters")
    a = (i, j) if j == IDLE else tuple(sorted((i, j)))
    return a+tuple(sorted((k, l)))


def six(active=(0, 2), losses=1):
    """Two actuated laterals each need two pulses, or use three once."""
    a = tuple(sorted(set(active)))
    if len(a) < 2 or not set(a) <= set(range(3)):
        raise ValueError("A passive pair is invisible")
    if losses not in (0, 1):
        raise ValueError("Use zero losses or one loss")
    if not losses:
        a = a[:2]
    return [(i, IDLE, *sorted(set(range(3))-{i})) for i in a]*(4-len(a) if losses else 1)


def integer_bound(d, horizon, losses):
    """Aggregate LP plus 3P+5T >= 2M for the integral one-hit problem.

    Each action owns at most one singly seen pair. Critical admission now
    includes triples. At two hits the added cut is redundant.
    """
    if not isinstance(d, int) or d < 4 or horizon < 0 or losses not in (0, 1):
        raise ValueError("Use d >= 4 and zero losses or one loss")
    if losses:
        return price(d, horizon, 2)
    # The cut implies the ordinary pair bound. P >= d/2 is independent.
    return _solve(horizon, F(2*comb(d, 2), 3), F(5, 3), F(d, 2))


def lossless(active=range(12)):
    """44 pulses from 22 paths of length three, no erased trial."""
    active = sorted(set(active))
    passive = sorted(set(range(12))-set(active))
    if len(passive) > 1 or len(active)+len(passive) != 12:
        raise ValueError("At most one lateral may be passive")
    labels = active+passive
    rows = []
    for seed in [(11, 0, 1, 3), (0, 3, 7, 1)]:
        for shift in range(11):
            a, b, c, d = [labels[(v+shift) % 11 if v < 11 else 11] for v in seed]
            rows += [normalize((b, IDLE, a, c)), normalize((c, IDLE, b, d))]
    return rows


def template(missing=False):
    """A 39-trial witness. With one passive lateral put its label last."""
    rows = []
    for start, period in [((0, IDLE, 8, 9), 12), ((0, 1, 2, 5), 12),
                          ((0, 1, 6, 11), 12), ((0, 6, 3, 9), 3)]:
        for r in range(period):
            rows.append(tuple((v+r) % 12 if v != IDLE else IDLE for v in start))
    if missing:
        # Swap the roles of 9 and 11 in two records with reporters 7,8.
        rows[rows.index((11, IDLE, 7, 8))] = (9, IDLE, 7, 8)
        rows[rows.index((7, 8, 9, 0))] = (7, 8, 11, 0)
        # Interchange the two pairs in a transfer. Multiplication commutes.
        rows = [a[2:]+a[:2] if 11 in a[:2] else a for a in rows]
    return list(map(normalize, rows))


def twelve(horizon=48, active=range(12)):
    """Cost-optimal integer schedule for two hits, d=12, at most one passive.

    Each split replaces one transfer by its two component *positive*
    pulses with the same reporters in two fresh, disjoint experiments.
    """
    active = sorted(set(active))
    passive = sorted(set(range(12))-set(active))
    if len(passive) > 1 or len(active)+len(passive) != 12:
        raise ValueError("Two passive laterals are indistinguishable from flat")
    if not isinstance(horizon, int) or horizon < 39:
        raise ValueError("Two hits require at least 39 slots")
    labels = active+passive+[IDLE]
    rows = []
    split = min(horizon, 66)-39
    for a in template(bool(passive)):
        i, j, k, l = normalize(tuple(labels[v] for v in a))
        if j != IDLE and split:
            rows.extend([(i, IDLE, k, l), (j, IDLE, k, l)])
            split -= 1
        else:
            rows.append((i, j, k, l))
    return rows


def counts(rows):
    p = sum(int(a[1] == IDLE) for a in rows)
    t = len(rows)-p
    return p, t, CP*p+CT*t
