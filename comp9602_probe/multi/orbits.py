"""An exact symmetry reduction for one-edit families after projecting out the trunk."""
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations_with_replacement
from math import lcm
from time import perf_counter
import warnings

import cvxpy as cp
import numpy as np

from .algebra import Action, IDLE, Game, construct, family, require
from .solve import D, W, EPS, LIMIT, as_lower, as_upper, compact, cut_scores, design_grid, dual_grid, master


def colours(d, lead, active):
    return tuple(2*((lead >> i) & 1)+int(i in active) for i in range(d))


def action_key(act, colour):
    power = tuple(sorted(colour[i] for i in (act.up, act.down) if i >= 0))
    return power, tuple(sorted(colour[j] for j in act.read))


def representatives(colour):
    """At most (2+3)(4+10)+1 = 71 actions, generated without listing the menu."""
    by = [[i for i, c in enumerate(colour) if c == k] for k in range(4)]
    yield IDLE
    for npower in (1, 2):
        for power in combinations_with_replacement([1, 3], npower):
            for m in (1, 2):
                for read in combinations_with_replacement(range(4), m):
                    targets = power+read
                    if any(targets.count(j) > len(by[j]) for j in set(targets)):
                        continue
                    ids = [by[j][targets[:k].count(j)] for k, j in enumerate(targets)]
                    up, down = (ids[0], -1) if npower == 1 else sorted(ids[:npower])
                    yield Action(up, down, tuple(sorted(ids[npower:])))


def pair_key(s, t, blocks):
    """Canonicalize the four-colour contingency tables, allowing S,T interchange."""
    def describe(x, y):
        # Intersection and set differences determine the fourth cell.
        return tuple(((x & y & c).bit_count(), (x & ~y & c).bit_count(), (y & ~x & c).bit_count())
                     for c in blocks)
    a, b = describe(s, t), describe(t, s)
    return min(a, b), int(a < b)-int(b < a)


@dataclass(frozen=True)
class Reduced:
    actions: tuple
    colour: tuple
    row: np.ndarray
    sign: np.ndarray
    size: np.ndarray
    price: np.ndarray
    meters: np.ndarray
    A: np.ndarray
    B: np.ndarray
    C: np.ndarray
    # a,b are sums (three times the coefficients) over each pair orbit.
    a: np.ndarray
    b: np.ndarray

    feasible = Game.feasible

    def lower(self, n):
        """Weights n are TOTAL masses on action orbits, uniform inside each."""
        c = int(self.C@n)
        a, b = self.a@n, self.b@n
        require(c or not any(b), "Zero pulse denominator")
        c0 = max(c, 1)
        scores = [Fraction(int(x)*c0*m-int(y)**2, 3*int(n.sum())*m*m*c0)
                  for x, y, m in zip(a, b, map(int, self.size))]
        idx = min(range(len(a)), key=scores.__getitem__)
        require(scores[idx] >= 0, "Invalid reduced distance")
        shift = -b/(c0*self.size)
        return scores[idx], idx, np.asarray(scores, dtype=float), shift

    def upper(self, b, k, witness):
        """Dual inequality on every orbit using a common integer denominator."""
        lam, mu = witness["prices"]
        step = witness.get("denominator", D)
        require(isinstance(step, int) and step > 0, "Invalid shift denominator")
        mix = witness["mix"]
        require(min(lam, mu) >= 0 and sum(x[2] for x in mix) == W, "Invalid resource dual")
        denominator = lcm(*map(int, self.size))
        values = [(lam*(b-int(c))+mu*(k-int(m)))*3*step*step*denominator
                  for c, m in zip(self.price, self.meters)]
        for p, d, mass in mix:
            require(0 <= p < len(self.a) and abs(d) <= step and mass > 0, "Invalid reduced mixture")
            cnt = int(self.size[p])
            weight = (denominator//cnt)*mass
            for i, (x, y, c) in enumerate(zip(self.a[p], self.b[p], self.C)):
                values[i] += weight*(step*step*int(x)+2*step*d*int(y)+int(c)*cnt*d*d)
        return Fraction(max(values), 3*W*step*step*denominator)

    def verify(self, game):
        """Cross-multiply row means from one representative against ALL pair/column sums."""
        key = {action_key(a, self.colour): j for j, a in enumerate(self.actions)}
        columns = np.array([key[action_key(a, self.colour)] for a in game.actions])
        require(len(set(columns)) == len(self.actions) == len(key), "Orbit map not onto")
        row, sign = self.row, self.sign
        require(np.array_equal(self.C[columns], game.C), "Trunk coefficient")
        for j in range(len(key)):
            ids = np.flatnonzero(columns == j)
            require(np.array_equal(game.A[:, ids].sum(1)*self.size[row],
                                   self.a[row, j]*len(ids)), "A orbit sum")
            require(np.array_equal(game.B[:, ids].sum(1)*self.size[row],
                                   sign*self.b[row, j]*len(ids)), "B orbit sum")
        return columns


def reduce_design(d, lead, active):
    colour = colours(d, lead, active)
    blocks = [sum(1 << i for i, c in enumerate(colour) if c == j) for j in range(4)]
    # The small case uses all three edges. The N6 list is closed under
    # permutations preserving initial membership and flexibility.
    r = construct(family(d, lead), representatives(colour))
    keys, row, sign = {}, [], []
    for s, t in r.pairs:
        key, orientation = pair_key(r.groups[s], r.groups[t], blocks)
        row.append(keys.setdefault(key, len(keys)))
        sign.append(orientation)
    row, sign = np.array(row), np.array(sign)
    counts = np.bincount(row)
    require(len(counts) <= 19 and len(r.actions) <= 71, "Unexpected local dimension")
    require(len(r.pairs) < 2**15, "Use wider arithmetic for larger families")
    a = np.zeros((len(counts), len(r.actions)), dtype=np.int64)
    b = np.zeros_like(a)
    np.add.at(a, row, r.A)
    np.add.at(b, row, sign[:, None]*r.B)
    return Reduced(r.actions, colour, row, sign, counts, r.price, r.meters, a/counts[:, None],
                   b/counts[:, None], r.C, a, b)


def exchange(table, b, k, tol=EPS):
    """Same restricted LP and simultaneous separation, on orbit totals."""
    start = perf_counter()
    pairs, shifts = list(range(len(table.A))), [0]*len(table.A)
    seen = set(zip(pairs, shifts))
    lo, hi = None, None
    trace = []
    for it in range(1, LIMIT+1):
        n, value, dual = master(table, b, k, cut_scores(table, pairs, shifts))
        witness = dual_grid(dual, pairs, shifts)
        v, p, scores, d = table.lower(n)
        u = table.upper(b, k, witness)
        require(v <= u and abs(value-float(u)) < 5e-7, "Reduced LP accuracy")
        if lo is None or v > lo:
            lo, primal = v, compact(n)
        if hi is None or u < hi:
            hi, best = u, witness
        require(lo <= hi, "Empty interval")
        trace.append(dict(it=it, design=compact(n), witness=witness, rows=len(pairs), worst=p,
                          value=value, lower=as_lower(lo), upper=as_upper(hi), gap=as_upper(hi-lo),
                          elapsed_s=perf_counter()-start))
        if hi-lo <= Fraction(str(tol)):
            return dict(lower=as_lower(lo), upper=as_upper(hi), gap=as_upper(hi-lo), design=primal,
                        witness=best, trace=trace, iterations=it, reason="absolute_gap",
                        seconds=perf_counter()-start)
        changed = False
        for i in np.flatnonzero(scores < value-tol/8):
            key = int(i), round(float(d[i])*D)
            if key not in seen:
                seen.add(key)
                pairs.append(key[0])
                shifts.append(key[1])
                changed = True
        require(changed, "Orbit exchange stalled")
    raise ArithmeticError("Orbit iteration cap")


def conic_dual(table, b, k):
    """Rival-mixing perspective dual on compressed coefficients."""
    start = perf_counter()
    P = len(table.A)
    alpha = cp.Variable(P, nonneg=True)
    y, h = cp.Variable(P), cp.Variable(P, nonneg=True)
    lam, mu = cp.Variable(nonneg=True), cp.Variable(nonneg=True)
    nu = cp.Variable()
    # Only the sum of h appears because C is common to all rows.
    rhs = nu+lam*(table.price/36.)+mu*table.meters
    values = (alpha@table.A+2*y@table.B+cp.sum(h)*table.C)/3
    constraints = [cp.sum(alpha) == 1, values <= rhs, y <= alpha, -y <= alpha, h <= alpha,
                   cp.SOC(alpha+h, cp.vstack((2*y, alpha-h)), axis=0)]
    problem = cp.Problem(cp.Minimize(nu+lam*(b/36.)+mu*k), constraints)
    with warnings.catch_warnings(record=True) as messages:
        obj = problem.solve(solver="CLARABEL", max_threads=1, max_iter=250, time_limit=30.,
                            tol_gap_abs=2e-9, tol_gap_rel=2e-9, tol_feas=2e-9)
    require(problem.status in ("optimal", "optimal_inaccurate") and np.isfinite(obj), "Dual SOCP")
    # Recover a genuine upper bound even if solver status is inaccurate.
    a = alpha.value
    d = np.clip(np.divide(y.value, a, out=np.zeros_like(a), where=a > 0), -1., 1.)
    step = 2**40
    dual = dual_grid(np.r_[lam.value/36, mu.value, a], list(range(P)), np.rint(step*d))
    dual["denominator"] = step
    up = table.upper(b, k, dual)
    n = design_grid(table, constraints[1].dual_value, b, k)
    lo = table.lower(n)[0]
    require(lo <= up, "Invalid conic primal or dual witness")
    return dict(value=float(obj), upper=as_upper(up), lower=as_lower(lo), gap=as_upper(up-lo),
                witness=dual, design=compact(n), status=problem.status,
                iterations=problem.solver_stats.num_iters, warnings=[str(x.message) for x in messages],
                seconds=perf_counter()-start)
