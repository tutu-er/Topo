"""Continuous maximin allocation, independent minimax check and integer mapping."""
from dataclasses import dataclass
from functools import lru_cache
import warnings
from time import perf_counter

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

from prepare import CONFIG as CFG
from .certificates import Checker, check_counts, feasible_weights, master_upper
from .domain import Design, toy
from .oracle import Separator


@dataclass
class Result:
    counts: np.ndarray
    lo: float
    hi: float
    reason: str
    trace: list
    seconds: float
    best_iteration: int

    @property
    def w(self):
        return self.counts / self.counts.sum()


def master(d, cuts):
    """Minimize -t. Row 0 sets the cost cap, remaining rows are scenario cuts."""
    m = len(d.costs)
    A = np.vstack([np.r_[d.costs, 0.],
                   np.column_stack([-np.asarray(cuts), np.ones(len(cuts))])])
    r = linprog(np.r_[np.zeros(m), -1.], A_ub=A, b_ub=np.r_[d.budget, np.zeros(len(cuts))],
                A_eq=np.array([np.r_[np.ones(m), 0.]]), b_eq=[1.],
                bounds=[(0., None)] * m + [(None, None)], method="highs-ds",
                options=dict(primal_feasibility_tolerance=CFG["solver_tolerance"],
                             dual_feasibility_tolerance=CFG["solver_tolerance"],
                             time_limit=CFG["solver_seconds"]))
    if not r.success:
        raise ArithmeticError(f"Master LP {r.status} {r.message}")
    counts = feasible_weights(r.x[:-1], d.costs, d.budget)
    upper = master_upper(cuts, d.costs, d.budget, r.ineqlin.marginals)
    if abs(upper + r.fun) > 1e-6 or abs(min(row @ (counts/counts.sum()) for row in cuts) + r.fun) > 1e-6:
        raise ArithmeticError("Master/witness disagreement")
    return counts, upper, r.ineqlin.marginals, r.status


def cutting(d: Design, tol=CFG["absolute_tolerance"], limit=CFG["maximum_iterations"]):
    """The only input scenario is the constrained fit, checked for feasibility."""
    if tol <= 0 or limit < 1:
        raise ValueError("Need a positive tolerance and at least one iteration")
    start = perf_counter()
    sep = Separator(d)
    cuts = [sep.check.values(d.anchor)[0]]
    lo, hi, best, best_k = -np.inf, np.inf, None, None
    trace = []
    reason = "iteration_limit"
    for k in range(1, limit+1):
        t0 = perf_counter()
        counts, u, dual, status = master(d, cuts)
        master_s = perf_counter() - t0
        z = sep(counts)
        if z.lo > lo or (z.lo == lo and d.costs @ counts < d.costs @ best):
            lo, best, best_k = z.lo, counts, k
        hi = min(hi, u)
        if hi < lo:
            raise ArithmeticError(f"Inconsistent game bounds: {hi} < {lo}")
        trace.append(dict(k=k, counts=counts, dual=dual, lp_status=status, lp_upper=u,
                          lower=lo, upper=hi, oracle_lower=z.lo, oracle_upper=z.hi,
                          gap=hi-lo, lp_s=master_s, oracle_s=z.seconds,
                          elapsed_s=perf_counter()-start, oracle_status=z.status,
                          repair=z.repair, x=z.x, cone_duals=z.vectors))
        if hi - lo <= tol:
            reason = "absolute_gap"
            break
        cuts.append(z.cut)
    return Result(best, lo, hi, reason, trace, perf_counter()-start, best_k)


def point(d: Design):
    """LP for one constrained fitted pair. Fixed ties use HiGHS' returned basis."""
    t0 = perf_counter()
    cut = Checker(d).values(d.anchor)[0]
    counts, ub, _, _ = master(d, [cut])
    return counts, ub, perf_counter() - t0


def reference(d: Design):
    """Single finite CVXPY model. No restricted master or generated cuts.

    Its own scenario gives a checkable upper bound after repairing the
    budget intercept. The reported reference value is the direct solve.
    """
    start = perf_counter()
    x = cp.Variable(d.F.shape[2])
    nu = cp.Variable()  # unrestricted multiplier of normalization
    lam = cp.Variable(nonneg=True)
    constraints = []
    for block, s in zip(d.domains, d.slices):
        constraints += [x[s] >= block.lo, x[s] <= block.hi]
        if len(block.c):
            constraints.append(cp.norm(block.A @ x[s] - block.c, 2) <= block.radius)
    for G, a, cost in zip(d.F, d.shift, d.costs):
        constraints.append(.5 * cp.sum_squares(G @ x + a) <= nu + cost * lam)
    prob = cp.Problem(cp.Minimize(nu + d.budget * lam), constraints)
    with warnings.catch_warnings(record=True) as messages:
        warnings.simplefilter("always")
        value = prob.solve(solver="CLARABEL", tol_gap_abs=CFG["solver_tolerance"],
                           tol_gap_rel=CFG["solver_tolerance"], tol_feas=CFG["solver_tolerance"],
                           time_limit=CFG["solver_seconds"], max_iter=250, max_threads=1)
    if prob.status not in ("optimal", "optimal_inaccurate") or not np.isfinite(value):
        raise ArithmeticError(f"Reference status: {prob.status}")
    x_feas = d.repair(x.value)
    cut = Checker(d).values(x_feas)[0]
    # Dual of the one-scenario budget LP with lambda from the reference.
    repaired = master_upper([cut], d.costs, d.budget, [-float(lam.value), -1.])
    return dict(value=float(value), upper=repaired, status=prob.status,
                seconds=perf_counter()-start, iterations=prob.solver_stats.num_iters,
                warnings=[str(m.message) for m in messages], lam=float(lam.value),
                nu=float(nu.value), x=x_feas, repair=float(np.max(abs(x.value - x_feas))))


def compositions(n, m):
    if m == 1:
        yield (n,)
    else:
        for i in range(n+1):
            for tail in compositions(n-i, m-1):
                yield (i, *tail)


@lru_cache(maxsize=24)
def count_menu(cost_cents, n, budget_cents):
    """Order by spend then lexicographic counts for deterministic tie-breaking."""
    a = np.array(list(compositions(n, len(cost_cents))), dtype=np.int64)
    cost = a @ cost_cents
    idx = np.argsort(cost, kind="stable")
    return a[idx[cost[idx] <= budget_cents]]


def round_plan(d, numerators, n):
    prices = tuple(int(round(x * 100)) for x in d.costs)
    cap = int(round(n * d.budget * 100))
    if (np.max(abs(np.array(prices) / 100 - d.costs)) > 1e-10
            or abs(cap / 100 - n * d.budget) > 1e-10):
        raise ValueError("Integer search requires cent-denominated prices and total budget")
    table = count_menu(prices, n, cap)
    # Drop the plan-independent constant. Compare exactly on our 2^40 grid.
    if int(numerators.sum()) * 3*n*n >= 2**63:
        raise OverflowError("Integer distance needs a wider type")
    dist = (table**2).sum(axis=1)*numerators.sum() - 2*n*(table @ numerators)
    nearest = table[np.argmin(dist)].copy()
    check_counts(nearest, d.costs, d.budget)
    return nearest


def toy_check():
    rows = []
    for same in (False, True):
        d = toy(same)
        sol = cutting(d)
        ref = reference(d)
        pure = [Separator(d)(w).hi for w in np.eye(2, dtype=np.int64)]
        expected = 0. if same else .25
        if not (sol.reason == "absolute_gap" and sol.lo-1e-12 <= expected <= sol.hi+1e-12
                and abs(ref["value"] - expected) < 1e-7 and max(pure) < 1e-7):
            raise AssertionError("Toy mismatch")
        rows.append(dict(case="overlap" if same else "quadratic", exact=expected, w=sol.w,
                         pure=pure, lo=sol.lo, hi=sol.hi, reason=sol.reason, seconds=sol.seconds,
                         trace=sol.trace, reference=ref))
    return rows
