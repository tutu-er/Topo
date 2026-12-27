"""The model and the score of draft v16 (eqs 1-5; the load gate is eq. 3).

Data, all slots (hourly, pu): P, Q and Y = V0^2 - V^2 (T x n), V0sq (T); with the PCC power, the unmetered power
u = (uP, uQ) from the balance (eq. 2). Leaf n is then the load: its flow is u and it has no voltage row.

LinDistFlow on V^2: Y_i = V0^2 - V_i^2 = 2 sum over the lines C holding meter i of (r_C P_C + x_C Q_C), with r_C, x_C
the line's resistance and reactance (pu) and P_C, Q_C the summed flows of its leaves; the fit's columns are 2 P_C and
2 Q_C. (Until 2026-12-04 the columns were P_C and Q_C, so the code's r_C, x_C were twice the impedances, and BOUND was
2; the user: give r_C, x_C their own meaning and write the factor as 2 P R + 2 Q X. Every score is unchanged.)
M (eq. 3) removes each meter's offset (the time mean) and whitens the shared PCC error with S = I - gamma 11'/n over
the meters. For a family F, RSS(F) is the residual of the bounded fit (0 <= r_C, x_C <= BOUND) under M, divided by the
noise variance sigma2, and
    crit(F) = RSS(F) / N + alpha k(F),    alpha = (p_s ln N - 2 lam) / N,    N = T n,
so the draft's score is H(F) = crit(F) N / 2 (half-BIC units). Everything here is numpy, plus Gurobi for the bounded fit.
"""
from __future__ import annotations

import copy
import math
import os
import warnings

import gurobipy as gp
import numpy as np

from . import solvelog
from .sets import basis, canonical, is_line

BOUND = 1.                    # upper bound of every r_C and x_C (pu: 0.8 ohm at 0.4 kV, 200 kVA); the registered code's 2,
                              # whose r_C, x_C stand for 2 r_C, 2 x_C (the same bound)
GATE = .01                    # the unmetered power is modelled when |its mean| >= 1% of the metered mean power
P_S = int(os.environ.get("PTID_P_S", "2")) or None   # p_s = 2 on every feeder, the default since 2026-12-04 (the
                              # user, after E9's PS2: every line priced as two parameters, r and x). 1 or 2 fixes p_s in
                              # every Model given none; None (PTID_P_S=0, main_cases --p-s 0) keeps the measured rule
                              # (parameters_per_line), the default until 2026-12-04. main_cases --p-s sets PTID_P_S, so
                              # worker processes see it too
PENALTY = os.environ.get("PTID_PENALTY", "orig")   # the P2 study (2026-12-17; experiments/node_miqp/P2/PROTOCOL.md):
                              # the base line price beta (H units, per line) of every Model. "orig": p_s ln N / 2 - lam
                              # (the method: ln N - 1.96 with p_s = 2); "bic": p_s ln N / 2 (pure BIC, lam = 0); "p2":
                              # 1/2 ln[N (1 + (N - 1) eta_s)], eta_s = mu_2 / mu_1 of G_s = sum_i X_i'X_i, X_i = meter
                              # i's time-centred (P_i, Q_i) (pu). Read once per process; worker processes inherit the
                              # environment
ETA_HOURS = int(os.environ.get("PTID_ETA_HOURS", "0")) or None   # "p2": eta_s from the first ETA_HOURS hours only (the
                              # passive history of a probing day, held fixed while N grows); None: all the Model's hours
if PENALTY not in ("orig", "bic", "p2"):
    raise ValueError(f"PTID_PENALTY must be orig, bic or p2, not {PENALTY!r}")
_ENV = None


def information_ratio(P, Q):
    """eta_s = mu_2 / mu_1 of the feeder's information matrix G_s = sum_i X_i'X_i, X_i = (P_i, Q_i) of meter i centred in
    time (T x 2, pu): the ratio of the weakest to the strongest direction of the (r, x) information. Invariant to a
    common scale of P and Q, not to scaling P and Q apart."""
    Pc, Qc = P-P.mean(0), Q-Q.mean(0)
    G = np.array([[np.sum(Pc*Pc), np.sum(Pc*Qc)], [np.sum(Pc*Qc), np.sum(Qc*Qc)]])
    w = np.linalg.eigvalsh(G)
    return float(max(w[0], 0.)/w[1]) if w[1] > 0 else 0.


def line_price(kind, N, p_s, lam, eta=None):
    """beta, the price of one line in H units (half-BIC): crit's alpha = 2 beta / N."""
    if kind == "orig":
        return p_s*math.log(N)/2-lam
    if kind == "bic":
        return p_s*math.log(N)/2
    return .5*math.log(N*(1.+(N-1.)*eta))


def env():
    """One quiet Gurobi environment per process."""
    global _ENV
    if _ENV is None:
        _ENV = gp.Env(empty=True)
        _ENV.setParam("OutputFlag", 0)
        _ENV.start()
    return _ENV


# ------------------------------------------------------------------ inputs of the score
def balance(P, Q, Y, V0sq, Ppcc, Qpcc):
    """Eq. (2): PCC power minus the meters' power and the losses sum_i S_i (V0 - V_i) / V_i."""
    v0 = np.sqrt(V0sq)[:, None]
    v = np.sqrt(V0sq[:, None]-Y)
    rise = (v0-v)/v
    return Ppcc-(P*(1+rise)).sum(1), Qpcc-(Q*(1+rise)).sum(1)


def load_share(P, u):
    """The gate's statistic (Section II): the unmetered mean power as a share of the metered mean power. Below GATE in
    size no load is modelled (a prior setting: on the development cases no-load feeders stay within +-0.66%, loads are
    >= 1.53%). Two-sided since 2026-12-02: a negative share is generation that nobody meters (PV), and the load leaf
    places it as it places a load (experiments/node_miqp/diagnostics/load_sign_check.py)."""
    return float(np.mean(u[0])/np.mean(P.sum(1)))


def gls_gamma(V0sq, Y):
    """Weight of the shared PCC error: S = I - gamma 11'/n whitens the covariance I + rho 11', rho = V0^4 / V^4."""
    n = Y.shape[1]
    rho = float(np.mean(V0sq**2)/np.mean((V0sq[:, None]-Y)**2))
    return 1.-1./math.sqrt(1.+n*rho)


def parameters_per_line(P, Q, pq_sigma=.005, k=2.):
    """p_s: 2 when most meters' Q moves apart from their P beyond the meter class (x identifiable), else 1."""
    pd, qd = P-P.mean(0), Q-Q.mean(0)
    votes = 0
    for i in range(P.shape[1]):
        level = float(np.linalg.norm(Q[:, i]))
        coef = float(pd[:, i]@qd[:, i])/max(float(pd[:, i]@pd[:, i]), 1e-300)
        resid = float(np.linalg.norm(qd[:, i]-coef*pd[:, i]))
        votes += level > 0 and resid > k*math.sqrt(2)*pq_sigma*level
    return 2 if votes > P.shape[1]/2 else 1


def time_basis(T, u=None):
    """Orthonormal time directions removed at set-up: the constant; with u, also the load's profiles (D1, draft v16
    Appendix B; the score itself removes only the constant)."""
    X = np.ones((T, 1)) if u is None else np.column_stack([np.ones(T), *u])
    U, s, _ = np.linalg.svd(X/np.linalg.norm(X, axis=0), full_matrices=False)
    return U[:, s > 1e-8]


class NoiseEstimateError(ZeroDivisionError):
    """The saturated model leaves no residual degree of freedom, so the data cannot give a noise variance."""


class NumericalError(RuntimeError):
    """A solver gave no usable answer to a fit (not a topology rejection)."""


WEAK_NOISE = .10    # the noise estimate is reported as weak when its relative standard error sqrt(2 / dof) is above this


def saturated_sigma2(P, Q, Y, gamma, u=None):
    """Noise variance: residual of the saturated model (every R_ij, X_ij free, symmetric) under M; with u the load's
    terms R_is, X_is are free as well (the saturated model, draft v16 eq. 5), so the estimate does not depend on where
    the load is. Projecting out the load's profiles (D1) is the same as fitting those free terms first. Only the
    residual is used, so the columns are the flows themselves (the free coefficients stand for 2 R_ij, 2 X_ij)."""
    T, n = P.shape
    E = time_basis(T, u)
    drop = lambda A: A-E@(E.T@A)
    Pp, Qp, Yp = drop(P), drop(Q), drop(Y-gamma*Y.mean(1, keepdims=True))
    ii, jj = np.triu_indices(n)
    k = np.arange(len(ii))
    cols = []
    for F0 in (Pp, Qp):                                  # entry (i, j): meter i sees flow j, meter j sees flow i
        F = np.zeros((T, n, len(ii)))
        F[:, jj, k] = F0[:, ii]
        F[:, ii, k] = F0[:, jj]
        cols.append((F-gamma*F.mean(1, keepdims=True)).reshape(T*n, len(ii)))
    F = np.hstack(cols)
    theta, _, rank, _ = np.linalg.lstsq(F, Yp.ravel(), rcond=1e-10)
    sse = float(np.sum((Yp.ravel()-F@theta)**2))
    dof = (T-E.shape[1])*(n-int(gamma == 1.))-int(rank)
    if dof <= 0:
        raise NoiseEstimateError(f"the noise variance cannot be estimated: {T} readings of {n} meters leave {dof} "
                                 f"degrees of freedom after the saturated model's {int(rank)} parameters; use more hours")
    if math.sqrt(2/dof) > WEAK_NOISE:
        text = (f"weak noise estimate: {dof} degrees of freedom ({T} readings of {n} meters), "
                f"relative standard error {math.sqrt(2/dof):.0%}")
        solvelog.check("noise", text, size=n)
        warnings.warn(text, RuntimeWarning, stacklevel=2)
    return sse/dof


# ------------------------------------------------------------------ the model
class Model:
    """Transformed data of one feeder. `leaves` = n, or n + 1 with the load as leaf n."""

    def __init__(self, P, Q, Y, V0sq, u=None, lam=1.96, pq_sigma=.005, *, p_s=None):
        if P_S is not None and p_s is None:          # P_S: 2 on every feeder (since 2026-12-04)
            p_s = P_S
        if p_s is not None and (isinstance(p_s, (bool, np.bool_)) or p_s not in (1, 2)):
            raise ValueError("p_s must be 1, 2 or None (automatic)")
        P, Q, Y, V0sq = (np.asarray(a, float) for a in (P, Q, Y, V0sq))
        T, n = P.shape
        self.T, self.n, self.N = T, n, T*n
        self.leaves = n if u is None else n+1
        self.gamma = gls_gamma(V0sq, Y)
        self.sigma2 = saturated_sigma2(P, Q, Y, self.gamma, u)
        flows_p = P if u is None else np.column_stack([P, u[0]])
        flows_q = Q if u is None else np.column_stack([Q, u[1]])
        self.Pt, self.Qt = flows_p-flows_p.mean(0), flows_q-flows_q.mean(0)      # offsets removed from the flows
        Yt = Y-self.gamma*Y.mean(1, keepdims=True)                              # S on the meters, then offsets
        self.Yt = Yt-Yt.mean(0)
        self.yy = float(np.sum(self.Yt**2))/self.sigma2
        self.p_s = parameters_per_line(P, Q, pq_sigma) if p_s is None else int(p_s)
        self.lam = lam
        self.penalty = PENALTY
        self.eta = None
        if PENALTY == "p2":
            if ETA_HOURS is not None and T < ETA_HOURS:
                raise ValueError(f"P2: a model of {T} hours, fewer than the passive history's {ETA_HOURS}")
            h = ETA_HOURS or T
            self.eta = information_ratio(P[:h], Q[:h])
        self.beta = line_price(PENALTY, self.N, self.p_s, lam, self.eta)
        self.alpha = (self.p_s*math.log(self.N)-2*lam)/self.N if PENALTY == "orig" else 2*self.beta/self.N   # orig:
        # the method's expression, bit for bit
        if self.alpha <= 0:
            raise ValueError("the structural prior is larger than the BIC price")

    def without_load(self):
        """The same model with u = 0 (for the load's evidence)."""
        other = copy.copy(self)
        if self.leaves > self.n:
            other.Pt, other.Qt = self.Pt.copy(), self.Qt.copy()
            other.Pt[:, self.n] = 0.
            other.Qt[:, self.n] = 0.
        return other

    def flow(self, support, which="p"):
        """Summed (offset-free) flow of a support's leaves, T values."""
        F = self.Pt if which == "p" else self.Qt
        return F[:, list(support)].sum(1)

    def gram(self, family):
        """G = F'F / sigma2 and b = F'Y / sigma2 for the columns of the supports (all r columns, then all x columns).

        Column r_C, row (t, i): twice the summed flow of C's leaves at t (LinDistFlow on V^2: 2 P_C r_C + 2 Q_C x_C),
        times meter i's weight W_Ci = [i in C] - gamma |C|/n (the meters of C after S); so F'F factorises over time and
        meters."""
        family = list(family)
        Z = np.zeros((len(family), self.leaves))
        for k, C in enumerate(family):
            Z[k, list(C)] = 1.
        W = Z[:, :self.n]-self.gamma*Z[:, :self.n].mean(1, keepdims=True)
        A, B = 2*(self.Pt@Z.T), 2*(self.Qt@Z.T)
        Wg = W@W.T
        G = np.block([[(A.T@A)*Wg, (A.T@B)*Wg], [(B.T@A)*Wg, (B.T@B)*Wg]])/self.sigma2
        V = self.Yt@W.T
        b = np.r_[(A*V).sum(0), (B*V).sum(0)]/self.sigma2
        return G, b


def factor(G, b, yy):
    """min ||F theta - y||^2 / sigma2 as ||A theta - c||^2 + const, with A'A = G and A'c = b (eigen-decomposition)."""
    w, V = np.linalg.eigh(G)
    keep = w > max(float(w.max()), 0.)*1e-13
    A = np.sqrt(w[keep])[:, None]*V[:, keep].T
    c = (V[:, keep].T@b)/np.sqrt(w[keep])
    return A, c, yy-float(c@c)


def factor_scaled(G, b, yy):
    """factor() in scaled coefficients phi = d theta, d_k = sqrt(G_kk): returns (A, c, const, d) with
    ||F theta - y||^2 / sigma2 = ||A phi - c||^2 + const. The scaled Gram has a unit diagonal, which keeps the solver's
    numbers within a few orders of magnitude (unscaled, Gurobi declared feasible root relaxations infeasible on 47-60
    meter feeders: RESULTS.md, "Solver fix"). Zero columns (the load's own branch {s}) get d = 0: their phi is 0."""
    d = np.sqrt(np.maximum(np.diag(G), 0.))
    live = d > 1e-12*max(float(d.max()), 1e-300)
    inv = np.where(live, 1./np.where(live, d, 1.), 0.)
    A, c, const = factor(G*np.outer(inv, inv), b*inv, yy)
    return A, c, const, np.where(live, d, 0.)


BOX_TOL = 1e-6      # a bounded fit is accepted when its own residual is the objective that Gurobi reports, to this share
                    # of ||c||^2 (and of 1)


def _box_qp(A, c, ub, method=None):
    """(theta or None, its residual, what is wrong or None, status) of the bounded fit by Gurobi; the residual is
    computed again from the returned theta."""
    with gp.Model(env=env()) as m:
        for key, value in dict(Threads=1, OptimalityTol=1e-9, FeasibilityTol=1e-9, BarConvTol=1e-12).items():
            m.setParam(key, value)
        if method is not None:
            m.setParam("Method", method)
        x = m.addMVar(A.shape[1], lb=0., ub=ub)
        res = m.addMVar(A.shape[0], lb=-gp.GRB.INFINITY)
        m.addConstr(res == A@x-c)
        m.setObjective(res@res)
        m.optimize()
        status = int(m.Status)
        if not m.SolCount:
            return None, math.inf, f"status {status}, no solution", status
        theta, reported = np.clip(x.X, 0., ub), float(m.ObjVal)
    rss = float(np.sum((A@theta-c)**2))
    if not (np.isfinite(theta).all() and math.isfinite(rss)):
        return None, math.inf, f"status {status}, values not finite", status
    if status != gp.GRB.OPTIMAL or abs(rss-reported) > BOX_TOL*max(1., float(c@c)):
        return theta, rss, f"status {status}, residual {rss:.6g}, reported {reported:.6g}", status
    return theta, rss, None, status


def box_ls(A, c, ub=BOUND):
    """argmin ||A theta - c||^2 subject to 0 <= theta <= ub: the unconstrained solution when it is inside the box,
    otherwise Gurobi. LAPACK's SVD can fail to converge (once, in a polish move of the seed 82-83 M ladder,
    2026-12-02, which stopped the whole run); Gurobi's bounded fit then gives the answer without it.
    Gurobi's answer is checked (status, finite values, residual). One that fails is solved again by dual simplex and
    the failure logged (solvelog.check). The first answer is kept when its residual is as good as the second's within
    BOX_TOL (an early barrier stop at the optimum, several per search, so results do not move), otherwise the second;
    without any usable answer: NumericalError."""
    try:
        theta = np.linalg.lstsq(A, c, rcond=None)[0]
    except np.linalg.LinAlgError:
        theta = None
    if theta is not None and theta.min() >= 0. and theta.max() <= ub:
        return theta
    if not (np.isfinite(A).all() and np.isfinite(c).all()):
        raise NumericalError("bounded fit: the data are not finite")
    theta, rss, wrong, status = _box_qp(A, c, ub)
    if wrong is None:
        return theta
    again, rss2, still, _ = _box_qp(A, c, ub, method=1)
    keep = theta is not None and rss <= rss2+BOX_TOL*max(1., float(c@c))
    solvelog.check("box_ls", f"{wrong}; dual simplex: {still or 'sound'}; {'first' if keep else 'second'} kept",
                   status, A.shape[1])
    if again is not None and not keep:
        return again
    if theta is None:
        raise NumericalError(f"bounded fit: {wrong}; dual simplex: {still}")
    return theta


class Fitter:
    """Bounded fits of sub-families of a fixed universe of supports, from one Gram matrix (cached)."""

    def __init__(self, model, universe, extra=None):
        self.model = model
        self.extra = extra or {}          # line -> price on top of alpha (crit units), >= 0: the first solve's
        self.base = basis(model.leaves)
        self.supports = canonical([*universe, *self.base])
        self.index = {C: k for k, C in enumerate(self.supports)}
        self.K = len(self.supports)
        self.G, self.b = model.gram(self.supports)
        self.cache = {}

    def rss(self, family):
        """(RSS / sigma2, theta) of the family plus the basis."""
        family = canonical([*family, *self.base])
        if family not in self.cache:
            idx = [self.index[C] for C in family]
            cols = idx+[k+self.K for k in idx]
            A, c, const = factor(self.G[np.ix_(cols, cols)], self.b[cols], self.model.yy)
            theta = box_ls(A, c)
            self.cache[family] = (const+float(np.sum((A@theta-c)**2)), theta)
        return self.cache[family]

    def crit(self, family):
        family = canonical(family)
        lines = sum(1 for C in family if is_line(C, self.model.leaves))
        return self.rss(family)[0]/self.model.N+self.model.alpha*lines+sum(self.extra.get(C, 0.) for C in family)


def crit(model, family):
    """crit of one family (its own Fitter)."""
    return Fitter(model, family).crit(family)
