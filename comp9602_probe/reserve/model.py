"""One bisection for matched meters and a supporting-plane reference.

All volumes and costs use individual paired records. Real volumes model
effective sample sizes. The fixed pulse bill is not a reporting price.
"""
from dataclasses import dataclass
from time import perf_counter

import numpy as np
from scipy.optimize import linprog
from scipy.special import log_ndtr, ndtri, ndtri_exp


SIGNAL = (3/200)*(2*.004/.8)
SIGMA = 2*1.02**2*.0005
TARGET = .95
B = -np.log(TARGET)


@dataclass(frozen=True)
class Problem:
    noise: tuple  # target SD / reference SD, one entry per unknown lateral
    loss: int
    cap: int
    price: float

    def __post_init__(self):
        if (not self.noise or min(self.noise) <= 0 or not all(np.isfinite(self.noise))
                or not np.isfinite(self.price) or self.price < 1
                or type(self.loss) is not int or type(self.cap) is not int
                or not 0 <= self.cap <= self.loss):
            raise ValueError("Expected positive noise, price >= 1 and 0 <= cap <= loss")
        if self.cap >= min(self.minimum):
            raise ValueError("Cannot infer full exposure to the loss budget from this cap")

    @property
    def n(self):
        return len(self.noise)

    @property
    def c(self):
        return SIGNAL**2 / (8*SIGMA**2*(1+np.square(np.asarray(self.noise, float))))

    @property
    def minimum(self):
        return ndtri(TARGET)**2/self.c

    @property
    def cost(self):
        return np.r_[np.ones(self.n), self.price]

    def exposures(self, plan):
        """Row i lists all delivered volumes if i loses the residual."""
        return np.asarray(plan[:-1]) - (self.loss-plan[-1])*np.eye(self.n)

    def rows(self, plan):
        t = self.exposures(plan)
        if np.any(t <= 0):
            raise ValueError("Nonpositive exposure on a supporting plane")
        z = np.sqrt(self.c*t)
        f = -log_ndtr(z)
        h = self.c*np.exp(f-.5*z*z)/(2*np.sqrt(2*np.pi)*z)
        return f.sum(axis=1), np.column_stack((h, np.diag(h)))

    def probability(self, plan):
        t = self.exposures(plan)
        if np.min(t) < 0 or min(plan[:-1]) < self.loss or not 0 <= plan[-1] <= self.cap:
            raise ValueError("Outside the domain of the reduction")
        return float(np.exp(log_ndtr(np.sqrt(self.c*t)).sum(1).min()))


def matched_point(c, n, a):
    """Attacked loss a -> ordinary quota, residual erasure and shadow price."""
    z, w = ndtri_exp([-a, -(B-a)/(n-1)])
    ratio = (z/w)*np.exp(.5*(z*z-w*w)+(B-a)/(n-1)-a)
    x, d = w*w/c, (w*w-z*z)/c
    return float(x), float(max(0., d)), float(n/(1+(n-1)*ratio))


def bisect(p, tol=2e-9, limit=70):
    """Bracket the log loss of the attacked lateral, not a decision threshold.

    The tangent of V gives a lower bound. To reach a larger residual
    erasure, add its increase to all quotas. To reach a smaller one,
    the same quotas are already feasible.
    """
    if len(set(p.noise)) != 1 or tol <= 0 or limit < 1:
        raise ValueError("Bisection requires equal noise and positive limits")
    start = perf_counter()
    n, c, L, D = p.n, p.c[0], p.loss, p.loss-p.cap
    lo, hi = B/n, B
    if n == 1 or L == 0:
        x = ndtri_exp(-lo)**2/c + L
        return dict(plan=[float(x)]*n+[0.], trace=[], seconds=perf_counter()-start,
                    rho=1., weights=[1.]*n, method="closed")
    lower, upper = 0., np.inf
    trace = []
    for _ in range(limit):
        a = (lo+hi)/2
        x, d, rho = matched_point(c, n, a)
        bound = n*x+rho*(L-d)+min(0., p.price-rho)*p.cap
        lower = max(lower, bound)
        rem = min(L, max(D, d))
        s = L-rem
        y = x+max(0., rem-d)
        val = n*y+p.price*s
        if val < upper:
            upper, plan, price = val, [float(y)]*n+[float(s)], rho
        trace.append([lower, upper, d, rho])
        if upper <= (1+tol)*lower:
            return dict(plan=plan, trace=trace, seconds=perf_counter()-start,
                        rho=price, method="bisect",
                        weights=[1.]*n)
        if d < D or (d < L and rho < p.price):
            lo = a
        else:
            hi = a
    raise ArithmeticError("Bisection did not close the gap")


def planes(p, tol=2e-8, limit=80):
    """A reference LP sequence. Linearize the 2n scalar functions separately."""
    if tol <= 0 or limit < 1:
        raise ValueError("Positive tolerances and iteration limits required")
    start = perf_counter()
    n, L, w = p.n, p.loss, p.cost
    base = np.r_[ndtri_exp(-B/(2*n))**2/p.c+L, 0.]
    slack = B-p.rows(base)[0].max()
    if slack <= 0:
        raise ArithmeticError("Missing strict risk slack")
    upper = float(w@base)
    plan, z = base.copy(), base.copy()
    # LP variables are thousands of records and log losses in units of B.
    # At each site the first epigraph is nominal, the second is damaged.
    eye = np.eye(n)
    budgets = np.column_stack((np.zeros((n, n+1)), 1-eye, eye))
    idx = np.column_stack((np.tile(eye, (2, 1)), np.repeat([0., 1.], n)))
    shift = L*idx[:, -1]
    A, b = [budgets], [np.ones(n)]
    bounds = [(L/1000, upper/1000)]*n+[(0., p.cap/1000)]+[(0., None)]*(2*n)
    # Keep all evaluation points safely inside the domain.
    A.append(np.column_stack((-idx[n:], np.zeros((n, 2*n)))))
    b.append(-(L+.5*p.minimum)/1000)
    trace, points, retries = [], [], []
    c = np.tile(p.c, 2)
    for it in range(1, limit+1):
        t = idx@z-shift
        q = np.sqrt(c*t)
        f = -log_ndtr(q)/B
        h = c*np.exp(B*f-.5*q*q)/(2*np.sqrt(2*np.pi)*q*B)
        A.append(np.column_stack((-1000*h[:, None]*idx, -np.eye(2*n))))
        b.append(-f-h*(t+shift))
        points.append(t)
        args = (np.r_[w, np.zeros(2*n)], np.vstack(A), np.concatenate(b))
        opts = dict(primal_feasibility_tolerance=1e-9, dual_feasibility_tolerance=1e-9,
                    time_limit=30.)
        ans = linprog(*args, bounds=bounds, options=opts, method="highs-ds")
        if ans.status == 4:
            retries.append([it, ans.message])
            ans = linprog(*args, bounds=bounds, options=opts, method="highs-ipm")
        if not ans.success:
            raise ArithmeticError(f"LP {it} failed. {ans.message}")
        lower = float(ans.fun*1000)
        z = np.maximum(ans.x[:n+1]*1000, 0.)
        z[-1] = min(z[-1], p.cap)
        v = max(0., float(p.rows(z)[0].max()-B))
        repaired = (slack*z+v*base)/(slack+v)
        repaired[-1] = min(repaired[-1], p.cap)
        if w@repaired < upper:
            plan, upper = repaired, float(w@repaired)
        trace.append([lower, upper, v, int(ans.nit)])
        if upper <= (1+tol)*lower:
            prices = -ans.ineqlin.marginals
            cuts = [[] for _ in range(2*n)]
            for k, u in enumerate(prices[2*n:]):
                if u > 0:
                    j = k % (2*n)
                    cuts[j].append([float(u), float(points[k//(2*n)][j])])
            return dict(method="planes", plan=plan.tolist(), trace=trace, retries=retries,
                        seconds=perf_counter()-start, weights=prices[:n].tolist(), cuts=cuts)
    raise ArithmeticError("Supporting planes did not close the gap")
