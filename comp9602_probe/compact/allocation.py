"""A linear-size cone bound for many meters, with an exact SDP fallback.

All inputs are variances (not standard deviations). Experiment(price, v) hides
the permutation of v. Experiment(price, b, extra=d, count=h) knows each b_i
and d_i, but at most h meters suffer their extra variance. One assignment
persists throughout the experiment. No information is revealed at readout.
"""

from dataclasses import dataclass

import numpy as np

from robust import _finish, _transverse


@dataclass
class Experiment:
    price: np.ndarray
    base: np.ndarray
    n: int = 1
    extra: np.ndarray | None = None
    count: int = 0

    def __post_init__(self):
        self.price = np.asarray(self.price, float)
        self.base = np.asarray(self.base, float)
        self.k = self.price.size
        if self.k < 2 or not isinstance(self.n, (int, np.integer)) or self.n < 1:
            raise ValueError("Need k>=2 inside meters and n>=1 reference meters.")
        arrays = [self.price, self.base]
        if self.extra is not None:
            self.extra = np.asarray(self.extra, float)
            arrays.append(self.extra)
        if any(a.shape != (self.k,) or not np.all(np.isfinite(a) & (a > 0)) for a in arrays):
            raise ValueError("Prices, caps and optional increments must be positive k-vectors.")
        if not isinstance(self.count, (int, np.integer)) or not 0 <= self.count <= self.k:
            raise ValueError("count must be an integer between 0 and k.")
        if self.extra is None and self.count:
            raise ValueError("count is for the meter-specific increment model only.")
        self.g = 1 / self.n
        self.mean = (
            np.full(self.k, self.base.mean())
            if self.extra is None
            else self.base + (self.count / self.k) * self.extra
        )

    def support(self, z):
        """Worst independent meter contribution for readout powers z."""
        if self.extra is None:
            return np.sort(self.base) @ np.sort(z)
        return self.base @ z + np.sort(self.extra * z)[::-1][: self.count].sum()

    def risk(self, W, average=False):
        z = np.sum(W**2, axis=1)
        value = self.mean @ z if average else self.support(z)
        return float(value + self.g * np.sum(W.sum(axis=0) ** 2))

    def reader_weights(self, read):
        """Minimax single-trial weights for a fixed nonempty set of readers."""
        read = np.asarray(read, dtype=bool)
        if read.shape != (self.k,) or not read.any():
            raise ValueError("Give a nonempty k-entry Boolean reader mask.")
        if self.extra is None:
            return read.astype(float)
        base, extra = self.base[read], self.extra[read]
        top = base + extra
        lo, hi = 0.0, max(top / np.sqrt(extra))
        for _ in range(55):
            t = (lo + hi) / 2
            q = np.clip(t * np.sqrt(extra), base, top)
            if np.sum((q - base) / extra) < self.count:
                lo = t
            else:
                hi = t
        if self.count == 0:
            q = base
        elif self.count >= len(q):
            q = top
        w = np.zeros(self.k)
        w[read] = 1 / q
        return w


def _cone(case, tol):
    """Solve the relaxation and compute a lower bound from repaired multipliers."""
    import cvxpy as cp

    k, g = case.k, case.g
    anonymous = case.extra is None
    order = np.argsort(-case.price, kind="stable") if anonymous else np.arange(k)
    p = 1 / case.price[order]
    P, mu = p.sum(), case.mean.mean()
    # Dimensionless versions of T=||sum w||^2, x_i=(sum w)'w_i,
    # z_i=||w_i||^2 and d_i>=x_i^2/z_i. Scales are P,kP,k^2 P,P.
    T = cp.Variable()
    x, z, d = (cp.Variable(k) for _ in range(3))
    budget = T - (p @ d) / P >= 1
    gain = cp.sum(x) >= k * T
    cone = cp.SOC(d + z, cp.vstack((2 * x, d - z)), axis=0)
    constraints = [budget, gain, cone, d <= T]
    if anonymous:
        v = np.sort(case.base)[::-1]
        link = z[1:] <= z[:-1]
        cost = (v / mu) @ z
    else:
        cutoff = cp.Variable(nonneg=True)
        excess = cp.Variable(k, nonneg=True)
        link = excess + cutoff >= cp.multiply(case.extra / mu, z)
        cost = (case.base / mu) @ z + case.count * cutoff + cp.sum(excess)
    obj = cp.Minimize((k * k * g / mu) * T + cost)
    model = cp.Problem(obj, constraints + [link])
    model.solve(solver="CLARABEL", tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    if model.status not in ("optimal", "optimal_inaccurate"):
        raise ArithmeticError(f"Check cone solver status: {model.status}")

    # For a list it suffices that each prefix of q is dominated by that of v.
    # For a budget project the putative shock probabilities into the capped box.
    if anonymous:
        q = v + np.diff(np.r_[0.0, -mu * link.dual_value, 0.0])
        q = np.maximum(q, mu * 1e-14)
        q /= max(1.0, np.max(np.cumsum(q) / np.cumsum(v)))
    else:
        theta = np.clip(link.dual_value, 0.0, 1.0)
        theta *= min(1.0, case.count / max(theta.sum(), 1e-30))
        q = case.base + case.extra * theta
    lam = budget.dual_value * mu / (P * k * k)
    eta = gain.dual_value * mu / (2 * k * np.sqrt(lam))
    D = np.maximum(p, eta**2 / q).sum()
    lower = ((eta + np.sqrt(eta**2 + g * D)) / D) ** 2

    # Recover the longitudinal components and transverse lengths. The certificate
    # below always uses the final physical matrices, including after rounding.
    a = x.value / np.sqrt(T.value)
    b2 = np.maximum(0.0, z.value - a * a)
    a[z.value < 1e-7 * z.value.max()] = 0
    b2[(a == 0) | (b2 < 1e-7 * z.value)] = 0
    b = np.sqrt(b2)
    # Equal-cost interchangeable rows can come back slightly unequal from an
    # interior-point solver. Average identical rows' moments before closing.
    if anonymous or (np.ptp(case.base) == 0 and np.ptp(case.extra) == 0):
        _, group, count = np.unique(p, return_inverse=True, return_counts=True)
        if len(count) < k:
            zbar = (np.bincount(group, weights=a * a + b * b) / count)[group]
            a = (np.bincount(group, weights=a) / count)[group]
            b = np.sqrt(np.maximum(0.0, zbar - a * a))
    residual = max(float(np.max(c.violation())) for c in model.constraints)
    info = dict(
        cone_status=model.status,
        iterations=model.solver_stats.num_iters,
        residual=residual,
        cone_value=model.value * mu / (P * k * k),
        cone_lower=lower,
        polygon_excess=float(2 * b.max() - b.sum()),
        sdp_status="unused",
        sdp_iterations=0,
    )
    return a, b, order, lower, info


def optimize(case, *, tol=2e-10, target=1e-6, exact_fallback=True):
    """Return (Plan, diagnostics). Gap compares a feasible risk to a dual lower bound.

    With exact_fallback=False a non-closing polygon returns a feasible design
    with its actual gap. It is never silently labeled optimal.
    """
    a, b, order, lower, info = _cone(case, tol)
    y = _transverse(b)
    candidates = []
    if y is not None:
        rows = np.column_stack((a, y))[np.argsort(order)]
        if np.any(b):
            candidates.append(_finish(rows, case.price, "SOCP", lower))
    # On a boundary the cone solution can have zero or one fractional row.
    # Try the two adjacent one-trial plans; keep the best actual upper bound.
    for select in (a > b, a > 0):
        read = select[np.argsort(order)]
        if read.any() and not read.all():
            w = case.reader_weights(read)
            candidates.append(_finish(w[:, None], case.price, "prefix", lower))
    if not candidates:
        from strategies import patterns

        mu = case.support(np.ones(case.k)) / case.k
        candidates.extend(p._replace(lower=lower) for p in patterns(case.price, mu, case.n))
    best = min(candidates, key=lambda plan: case.risk(plan.W))
    if exact_fallback and case.risk(best.W) > lower * (1 + target):
        from conic import recover

        full = recover(case.base, case.price, case.g, True, case=case, details=info)
        best = min([full, best], key=lambda plan: case.risk(plan.W))
        best = best._replace(lower=max(lower, full.lower))
    upper = case.risk(best.W)
    gap = upper / best.lower - 1
    if not np.isfinite(gap) or gap < -1e-7 or (exact_fallback and gap > target):
        raise ArithmeticError(f"Check recovered objective and dual certificate: {gap:.5g}")
    info.update(method=best.method, trials=best.U.shape[1], lower=best.lower, upper=upper, gap=gap)
    return best, info


if __name__ == "__main__":
    p = Experiment([2, 2, 1, 1], [1, 1, 1, 1], extra=[8, 8, 8, 8], count=2)
    plan, meta = optimize(p)
    print(meta)
    print("probe inputs\n", plan.U, "\nreadout weights\n", plan.W)
