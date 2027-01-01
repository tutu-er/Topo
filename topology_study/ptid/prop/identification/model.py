"""The model of the readings and the score H of a tree.

With all lines at most 1 pu, the squared voltage drop of meter i is y_i(t) = V0^2 - V_i^2 = sum over the lines C that hold
i of 2 (r_C P_C(t) + x_C Q_C(t)) + offset_i, P_C and Q_C the power through C. A tree T with k lines scores
    H(T) = RSS(T) / (2 sigma^2) + beta k,      beta = 1/2 ln[ N (1 + (N - 1) eta) ],
RSS the least squares with 0 <= r, x <= BOUND_PU, N = hours x meters, and eta how much the meters' reactive power tells
apart from their active power (0: nothing, the line then has one free parameter; 1: as much). The code minimises
crit = H 2 / N. `Y - gamma mean(Y)` takes out most of the error that all meters share through V0."""
from __future__ import annotations

import math
import warnings

import gurobipy as gp
import numpy as np

from .. import config
from .sets import basis, canonical, is_line
from .solvelog import note

BOUND_PU = 1.                   # r and x of a line: 0.8 ohm at 0.4 kV and 200 kVA
WEAK_NOISE = .10                # relative standard error above which a noise estimate is reported as weak
_ENV = None


class NoiseEstimateError(ZeroDivisionError):
    """The saturated model leaves no residual degree of freedom, so the data cannot give a noise variance."""


class NumericalError(RuntimeError):
    """A solver gave no usable answer to a fit (not a topology rejection)."""


def env():
    """The process's Gurobi environment (no output)."""
    global _ENV
    if _ENV is None:
        _ENV = gp.Env(empty=True)
        _ENV.setParam("OutputFlag", 0)
        _ENV.start()
    return _ENV


# ------------------------------------------------------------------ what the score needs of the data
def information_ratio(P, Q):
    """eta in [0, 1]: the smaller over the larger eigenvalue of the scatter of (P, Q) about each meter's mean."""
    Pc, Qc = P-P.mean(0), Q-Q.mean(0)
    G = np.array([[np.sum(Pc*Pc), np.sum(Pc*Qc)], [np.sum(Pc*Qc), np.sum(Qc*Qc)]])
    w = np.linalg.eigvalsh(G)
    return float(max(w[0], 0.)/w[1]) if w[1] > 0 else 0.


def balance(P, Q, Y, V0sq, Ppcc, Qpcc):
    """The power at the transformer that no meter reads (P and Q per hour): the PCC's less the meters' with their losses."""
    v0 = np.sqrt(V0sq)[:, None]
    v = np.sqrt(V0sq[:, None]-Y)
    rise = (v0-v)/v
    return Ppcc-(P*(1+rise)).sum(1), Qpcc-(Q*(1+rise)).sum(1)


def load_share(P, u):
    """The unmetered power's mean over the metered power's (negative: generation)."""
    return float(np.mean(u[0])/np.mean(P.sum(1)))


def gls_gamma(V0sq, Y):
    """The share of the meters' mean that is taken out of every reading: the error of V0 is common to all of them."""
    n = Y.shape[1]
    rho = float(np.mean(V0sq**2)/np.mean((V0sq[:, None]-Y)**2))
    return 1.-1./math.sqrt(1.+n*rho)


def time_basis(T, u=None):
    """An orthonormal basis of the time profiles taken out: the offsets' constant and, with a load, its flow."""
    X = np.ones((T, 1)) if u is None else np.column_stack([np.ones(T), *u])
    U, s, _ = np.linalg.svd(X/np.linalg.norm(X, axis=0), full_matrices=False)
    return U[:, s > 1e-8]


def saturated_sigma2(P, Q, Y, gamma, u=None):
    """The noise variance from the saturated model, in which every pair of meters has its own shared r and x: whatever the
    tree, its residual is noise."""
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
        note("check", 0, n, what="noise", detail=text)
        warnings.warn(text, RuntimeWarning, stacklevel=2)
    return sse/dof


# ------------------------------------------------------------------ the model
class Model:
    """The readings prepared for the score. u: the unmetered load's (P, Q) per hour, then it is leaf n. eta_hours: eta is
    measured on the first so many hours and stays fixed while a probing day adds readings (None: on all hours)."""

    def __init__(self, P, Q, Y, V0sq, u=None, eta_hours=None):
        P, Q, Y, V0sq = (np.asarray(a, float) for a in (P, Q, Y, V0sq))
        T, n = P.shape
        if eta_hours is not None and T < eta_hours:
            raise ValueError(f"a model of {T} hours, fewer than the {eta_hours} that eta is measured on")
        self.T, self.n, self.N = T, n, T*n
        self.leaves = n if u is None else n+1
        self.gamma = gls_gamma(V0sq, Y)
        self.sigma2 = saturated_sigma2(P, Q, Y, self.gamma, u)
        flows_p = P if u is None else np.column_stack([P, u[0]])
        flows_q = Q if u is None else np.column_stack([Q, u[1]])
        self.Pt, self.Qt = flows_p-flows_p.mean(0), flows_q-flows_q.mean(0)     # the meters' offsets leave the fit
        Yt = Y-self.gamma*Y.mean(1, keepdims=True)
        self.Yt = Yt-Yt.mean(0)
        self.yy = float(np.sum(self.Yt**2))/self.sigma2
        h = eta_hours or T
        self.eta = information_ratio(P[:h], Q[:h])
        self.beta = .5*math.log(self.N*(1.+(self.N-1.)*self.eta))
        self.alpha = 2*self.beta/self.N                                         # beta in crit
        if self.alpha <= 0:
            raise ValueError("a line has no price: too few readings")

    def flow(self, support, which="p"):
        """The power through a line, hour by hour, without its mean."""
        F = self.Pt if which == "p" else self.Qt
        return F[:, list(support)].sum(1)

    def gram(self, family):
        """(F'F, F'y) of the fit, in units of sigma: a column for every support's r, then for every x."""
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


def model_of(data, load=None, eta_hours=None):
    """(the model of the readings `data`, whether an unmetered load is its leaf n). data: dict P, Q, Y (hours x meters),
    V0sq, Ppcc, Qpcc (hours). load None: the gate decides; a probing day keeps its start's answer."""
    u = balance(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"])
    if load is None:
        load = abs(load_share(data["P"], u)) >= config.GATE
    return Model(data["P"], data["Q"], data["Y"], data["V0sq"], u if load else None, eta_hours), bool(load)


# ------------------------------------------------------------------ the bounded fit
def factor(G, b, yy):
    """(A, c, const) with theta'G theta - 2 b'theta + yy = ||A theta - c||^2 + const."""
    w, V = np.linalg.eigh(G)
    keep = w > max(float(w.max()), 0.)*1e-13
    A = np.sqrt(w[keep])[:, None]*V[:, keep].T
    c = (V[:, keep].T@b)/np.sqrt(w[keep])
    return A, c, yy-float(c@c)


def factor_scaled(G, b, yy):
    """factor with columns of unit length, for the MIQPs: (A, c, const, the lengths); a variable is its length times r."""
    d = np.sqrt(np.maximum(np.diag(G), 0.))
    live = d > 1e-12*max(float(d.max()), 1e-300)
    inv = np.where(live, 1./np.where(live, d, 1.), 0.)
    A, c, const = factor(G*np.outer(inv, inv), b*inv, yy)
    return A, c, const, np.where(live, d, 0.)


def _box_qp(A, c, ub, method=None):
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
    if status != gp.GRB.OPTIMAL or abs(rss-reported) > config.BOX_TOL*max(1., float(c@c)):
        return theta, rss, f"status {status}, residual {rss:.6g}, reported {reported:.6g}", status
    return theta, rss, None, status


def box_ls(A, c, ub=BOUND_PU):
    """Least squares of A theta = c with 0 <= theta <= ub: the plain answer when it lies inside, else a QP. An answer whose
    residual is not the one the solver reports is solved again by dual simplex, and the event is logged."""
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
    keep = theta is not None and rss <= rss2+config.BOX_TOL*max(1., float(c@c))
    note("check", status, A.shape[1], what="box_ls",
         detail=f"{wrong}; dual simplex: {still or 'sound'}; {'first' if keep else 'second'} kept")
    if again is not None and not keep:
        return again
    if theta is None:
        raise NumericalError(f"bounded fit: {wrong}; dual simplex: {still}")
    return theta


class Fitter:
    """Scores of the trees over one universe of lines: the universe's Gram matrix is made once, each tree's fit kept.
    extra: {line: its price on top of alpha}, in crit."""

    def __init__(self, model, universe, extra=None):
        self.model, self.extra = model, extra or {}
        self.base = basis(model.leaves)
        self.supports = canonical([*universe, *self.base])
        self.index = {C: k for k, C in enumerate(self.supports)}
        self.K = len(self.supports)
        self.G, self.b = model.gram(self.supports)
        self.cache = {}

    def rss(self, family):
        """(RSS / sigma^2, the lines' r and then x in canonical order)."""
        family = canonical([*family, *self.base])
        if family not in self.cache:
            idx = [self.index[C] for C in family]
            cols = idx+[k+self.K for k in idx]
            A, c, const = factor(self.G[np.ix_(cols, cols)], self.b[cols], self.model.yy)
            theta = box_ls(A, c)
            self.cache[family] = (const+float(np.sum((A@theta-c)**2)), theta)
        return self.cache[family]

    def crit(self, family):
        """The score in crit (H = crit N / 2), with the extra prices."""
        family = canonical(family)
        lines = sum(1 for C in family if is_line(C, self.model.leaves))
        return self.rss(family)[0]/self.model.N+self.model.alpha*lines+sum(self.extra.get(C, 0.) for C in family)


def score(model, lines):
    """H of the tree with these lines."""
    return Fitter(model, lines).crit(lines)*model.N/2
