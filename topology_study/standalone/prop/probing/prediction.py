"""What the operator can say about an hour before it happens: under each tree, the readings expected without an order and with
one; between two trees, how far apart an order would move them; and the evidence expected from that.

The order's view of a rival is `separation`: d the expected difference of the readings without an order, G the difference per
pu ordered at each meter, W the inverse of the noise and parameter covariance. An order u then separates the trees by
q = (d + G u)' W (d + G u), and the gap H(rival) - H(leader) grows by about q / 2 if the leader is right."""
from __future__ import annotations

import math

import numpy as np

from .. import config
from ..identification.model import BOUND_PU, Fitter, balance
from ..identification.sets import basis, canonical


def expected_evidence(delta, q):
    """E[min(delta, e)] for a gap change e ~ N(q / 2, q): the evidence expected of a separation q, counted up to what the
    question still needs (delta)."""
    if q <= 0.:
        return min(delta, 0.)
    s = math.sqrt(q)
    a = (q/2-delta)/s
    cdf, pdf = .5*(1+math.erf(a/math.sqrt(2))), math.exp(-a*a/2)/math.sqrt(2*math.pi)
    return q/2-(q/2-delta)*cdf-s*pdf


def leaf_flows(data, model):
    """P and Q of every leaf: the meters' and, when it is modelled, the unmetered load's from the balance."""
    if model.leaves == model.n:
        return data["P"], data["Q"]
    uP, uQ = balance(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"])
    return np.column_stack([data["P"], uP]), np.column_stack([data["Q"], uQ])


def forecast(data, model, hour, tan):
    """The hour's expected flows (less the means the model takes out), V0^2 and transformer power: the mean of the same hour
    of the earlier days. tan: an order's Q per P, one number or one per meter."""
    fp, fq = leaf_flows(data, model)
    rows = slice(hour % 24, None, 24)
    return dict(p=fp[rows].mean(0)-fp.mean(0), q=fq[rows].mean(0)-fq.mean(0), v0sq=data["V0sq"][rows].mean(),
                pcc=data["Ppcc"][rows].mean(), ybar=data["Y"].mean(0), tan=tan)


def prediction(model, tree, fc):
    """A tree's view of the hour, its lines refitted on all readings: s and ds, the model's readings without an order and per
    pu ordered at each meter; y and dy, the same for V0^2 - V^2 itself (the voltage band); cov, the covariance of s from
    the fit. A line's response to an order is at most config.MAX_RESPONSE_PU: short records can give absurd impedances."""
    fam = canonical([*tree, *basis(model.leaves)])
    fit = Fitter(model, fam)
    theta = fit.rss(fam)[1]
    k, n = len(fam), model.n
    Z = np.zeros((k, model.leaves))
    for j, C in enumerate(fam):
        Z[j, list(C)] = 1.
    Zm = Z[:, :n]
    W = Zm-model.gamma*Zm.mean(1, keepdims=True)
    flow_p, flow_q = Z@fc["p"], Z@fc["q"]
    Phi = 2*np.hstack([W.T*flow_p, W.T*flow_q])
    r, x = theta[:k], theta[k:]
    free = np.flatnonzero((theta > 1e-9) & (theta < BOUND_PU-1e-9))
    cov = np.zeros((2*k, 2*k))
    cov[np.ix_(free, free)] = np.linalg.pinv(fit.G[np.ix_(free, free)])
    if np.ndim(fc["tan"]) == 0:
        rb = np.minimum(r+fc["tan"]*x, config.MAX_RESPONSE_PU)
        ds, dy = 2*(W.T*rb)@Zm, 2*(Zm.T*rb)@Zm
    else:                                                          # line j's response to an order at meter i
        rb = np.minimum(r[:, None]+x[:, None]*np.asarray(fc["tan"], float)[None, :], config.MAX_RESPONSE_PU)*Zm
        ds, dy = 2*W.T@rb, 2*Zm.T@rb
    return dict(s=Phi@theta, ds=ds, y=fc["ybar"]+2*Zm.T@(r*flow_p+x*flow_q), dy=dy, cov=Phi@cov@Phi.T)


def separation(lead, rival, sigma2):
    """(d, G, W) of two predictions."""
    Sigma = sigma2*np.eye(len(lead["s"]))+.5*lead["cov"]+.5*rival["cov"]
    return lead["s"]-rival["s"], lead["ds"]-rival["ds"], np.linalg.inv(Sigma)


def evidence(seps, u):
    """{question: the gap change q / 2 expected of the order u}."""
    return {k: float((d+G@u)@W@(d+G@u))/2 for k, (d, G, W) in seps.items()}


# ------------------------------------------------------------------ the network's limits
def drop_limits(v0sq, sigma2):
    """The voltage band as limits of V0^2 - V^2, BAND_Z standard deviations inside it."""
    sv, (low, high) = math.sqrt(sigma2)/2, config.VOLTAGE_BAND_PU
    return v0sq-(high-config.BAND_Z*sv)**2, v0sq-(low+config.BAND_Z*sv)**2


def size_range(views, i, sign, fc, sigma2):
    """The sizes (pu) of an order at meter i alone, up (+1) or down (-1), that keep every meter in the band under every
    view: (low, high), empty when low > high."""
    y_low, y_high = drop_limits(fc["v0sq"], sigma2)
    if y_low > y_high:
        return math.inf, 0.
    low, high = 0., math.inf
    for t in views:
        g = sign*t["dy"][:, i]
        moved = np.abs(g) > 1e-15
        fixed = t["y"][~moved]
        if np.any((fixed < y_low) | (fixed > y_high)):
            return math.inf, 0.
        a, b = (y_low-t["y"][moved])/g[moved], (y_high-t["y"][moved])/g[moved]
        low, high = max(low, np.minimum(a, b).max(initial=0.)), min(high, np.maximum(a, b).min(initial=math.inf))
    return low, high


def within_limits(views, u, fc, sigma2):
    """Whether the order u keeps every meter in the band under every view, and the transformer in its rating."""
    if fc["pcc"]+u.sum() > config.TRANSFORMER_PU:
        return False
    low, high = drop_limits(fc["v0sq"], sigma2)
    return all(np.all((t["y"]+t["dy"]@u >= low) & (t["y"]+t["dy"]@u <= high)) for t in views)


def stacked(views, fc, sigma2):
    """(low, high, y, dy): the same limits with every view's meters in one column, for the MIQPs."""
    return *drop_limits(fc["v0sq"], sigma2), np.concatenate([t["y"] for t in views]), np.vstack([t["dy"] for t in views])
