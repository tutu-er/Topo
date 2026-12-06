"""Algorithm 2 of method draft v16 (Probe): one day of cost-aware probing. Development only.

Gate h, at the start of hour h, with data up to the end of hour h-1:
  1. refresh the leader and its labels: Algorithm 1, lines 4-11, on all data so far (identify.refine);
  2. relabel every target (one outside the tree that no local swap shows open gets the flip test with its grouping
     required); stop when every target is decided at this gate and at the previous one;
  3. if the leader passes the trust gate s2_L / sigma2_y <= kappa_A, buy for hour h+1 the feasible block with the
     largest J(u) = psi sum_M [kappa(delta_M, q_M(u)) - kappa(delta_M, q_M(0))] - c(u)   (eq. 15), when J > 0;
  4. hour h runs with the block sealed at the previous gate, and its readings join the data.
A last gate after hour 23 relabels on the whole day, so the last block's readings are used.

Planner choices (stated in the draft's Section V since v13):
  - a block acts at one meter with one sign; its size is 1/4, 2/4, 3/4 or all of the largest feasible size;
  - the forecast of an hour is the mean of the same hour over the data (24 rows a day, from midnight);
  - sigma2_y = 4 sigma_v^2 1.02^4, the meter class, as in the earlier probing study's trust gate;
  - the load's place is open when a different tested attachment scores within m of the current fitted tree;
  - the voltage band keeps z sigma_V of margin, sigma_V = sigma / 2 (one reading of V);
  - the separation q compares the S-weighted predictions, whose noise covariance is sigma^2 I.
Target variants (PROPOSALS.md, section 3): T0 is the draft; T1 drops groupings outside the leader that
are nested in it; T2 values those in the rival-true world, w kappa(m + e, q) with w = 1 / (1 + exp(e)).

The world (a simulated feeder, or a real one) provides:
  world.base_kw                   base power in kW (the transformer rating is ps.transformer times it)
  world.headroom(hour, pending)   (up, down) in pu per meter for that hour, after `pending` ran in the hour before
  world.run_hour(hour, u)         the hour's readings with block u (pu per meter) held for the hour:
                                  dict(P, Q, Y: n values each; V0sq, Ppcc, Qpcc: one value each)
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from .model import BOUND, Fitter
from .sets import basis, canonical


@dataclass(frozen=True)
class ProbeSettings:
    psi: float = 5.              # CNY per half-BIC unit; PLACEHOLDER until the knee of the cost-coverage curve
    variant: str = "T0"          # target rule: T0 (the draft), T1 or T2
    price_up: float = 1.2        # CNY per kWh of extra consumption
    price_down: float = 4.       # CNY per kWh of reduced consumption
    cap_hour: float = 20.        # CNY
    cap_day: float = 100.        # CNY
    band: tuple = (.96, 1.035)   # pu, for the leader and every rival
    z: float = 2.33
    transformer: float = 1.      # rating, in base powers
    kappa_A: float = 1.2         # trust gate
    sigma_v: float = 5e-4        # meter class: relative noise of a voltage reading
    sizes: int = 4
    hours: int = 24


RB_MAX = .1     # pu (0.08 ohm at 0.4 kV, 200 kVA): the largest r + x tan(phi) an order's predicted effect may use. A
               # line the data cannot fix sits at the fit's bound, 1 pu (0.8 ohm, more than any LV cable); a microgrid
               # on self-consumption holds its PCC's net power near zero for hours, so its own service cable sits there
               # and an order at it was predicted to move its voltage a hundred times too much (M2p_1, 2026-11-30).
               # Predictions only; the fit and the score are unchanged. (Until 2026-12-04 written .05 in the code's
               # double units: the same clamp.) It was meant to lie above every cable of the cases, but the cases'
               # cables are services 0.015-0.025 ohm, laterals 0.03-0.05 ohm and cabinet cables 0.0025-0.0035 ohm,
               # so 0.025 pu (0.02 ohm), the value until 2026-12-04, also cut the real laterals (r + x tan(phi) up to
               # 0.071 pu) about 2.3 times. 0.1 pu lies above every cable of the cases and a tenth of the bound (the
               # user, 2026-12-04, after E9's A2-RB: "use the right one").


def kappa(delta, q):
    """E min(delta, Z) for Z ~ N(q/2, q): the expected evidence (Lemma 4), counted up to delta."""
    if q <= 0.:
        return min(delta, 0.)
    s = math.sqrt(q)
    a = (q/2-delta)/s
    cdf, pdf = .5*(1+math.erf(a/math.sqrt(2))), math.exp(-a*a/2)/math.sqrt(2*math.pi)
    return q/2-(q/2-delta)*cdf-s*pdf


def forecast(data, fp, fq, hour):
    """The hour's flows (centred, as in the model), V0^2 and PCC power: means of the same hour over the data."""
    rows = slice(hour % 24, None, 24)
    return dict(p=fp[rows].mean(0)-fp.mean(0), q=fq[rows].mean(0)-fq.mean(0), v0sq=data["V0sq"][rows].mean(),
                pcc=data["Ppcc"][rows].mean(), ybar=data["Y"].mean(0))


def prediction(model, family, fc):
    """A fitted tree's prediction for the forecast hour:
    s, ds: S-weighted prediction (n) and its change per pu of block at each meter (n x n), as the score sees them;
    y, dy: predicted V0^2 - V^2 per meter and its change per pu of block (for the voltage band);
    cov:   covariance of s from the fitted parameters (eq. 13; parameters at a bound held fixed)."""
    fam = canonical([*family, *basis(model.leaves)])
    fit = Fitter(model, fam)
    theta = fit.rss(fam)[1]
    k, n = len(fam), model.n
    Z = np.zeros((k, model.leaves))
    for j, C in enumerate(fam):
        Z[j, list(C)] = 1.
    Zm = Z[:, :n]
    W = Zm-model.gamma*Zm.mean(1, keepdims=True)                  # the meters' weights after S, as in Model.gram
    flow_p, flow_q = Z@fc["p"], Z@fc["q"]
    Phi = 2*np.hstack([W.T*flow_p, W.T*flow_q])                    # n x 2k: 2 P r + 2 Q x, as in Model.gram
    r, x = theta[:k], theta[k:]
    free = np.flatnonzero((theta > 1e-9) & (theta < BOUND-1e-9))
    cov = np.zeros((2*k, 2*k))
    cov[np.ix_(free, free)] = np.linalg.pinv(fit.G[np.ix_(free, free)])   # G = F'F / sigma2
    tan = fc.get("tan", 0.)             # the order's Q per P: one number, or one per meter (households.order_tan)
    if np.ndim(tan) == 0:
        rb = r+tan*x                    # a block's lines: r, plus x tan(phi) when the block draws Q at tan(phi) of its P
        rb = np.minimum(rb, RB_MAX)     # an order's predicted response through a line at most RB_MAX (see RB_MAX)
        ds, dy = 2*(W.T*rb)@Zm, 2*(Zm.T*rb)@Zm
    else:                               # line j's response to a block at meter i: min(r_j + x_j tan_i, RB_MAX)
        rbm = np.minimum(r[:, None]+x[:, None]*np.asarray(tan, float)[None, :], RB_MAX)*Zm
        ds, dy = 2*W.T@rbm, 2*Zm.T@rbm
    return dict(s=Phi@theta, ds=ds, y=fc["ybar"]+2*Zm.T@(r*flow_p+x*flow_q), dy=dy, cov=Phi@cov@Phi.T)


def separation(lead, rival, sigma2):
    """Eq. 13 for one target: q(u) = (d0 + G u)' Sinv (d0 + G u). Returns (d0, G, Sinv)."""
    Sigma = sigma2*np.eye(len(lead["s"]))+.5*lead["cov"]+.5*rival["cov"]
    return lead["s"]-rival["s"], lead["ds"]-rival["ds"], np.linalg.inv(Sigma)


def term(state, q, m, variant):
    """One target's share of J before psi: the evidence expected towards its decision."""
    e = state["high"]
    if variant == "T2" and state["kind"] == "nested":
        return kappa(m+e, q)/(1+math.exp(e))
    return kappa(m-e, q)


def band_interval(trees, i, sign, fc, sigma2, ps):
    """Sizes a >= 0 of a block (meter i, sign) that keep every tree's predicted voltages in the band, with z sigma_V
    of margin: [low, high]. Each tree's V0^2 - V^2 moves linearly in a."""
    sv = math.sqrt(sigma2)/2
    y_low, y_high = fc["v0sq"]-(ps.band[1]-ps.z*sv)**2, fc["v0sq"]-(ps.band[0]+ps.z*sv)**2
    if y_low > y_high:
        return math.inf, 0.
    low, high = 0., math.inf
    for t in trees:
        g = sign*t["dy"][:, i]
        moved = np.abs(g) > 1e-15
        fixed = t["y"][~moved]
        if np.any((fixed < y_low) | (fixed > y_high)):
            return math.inf, 0.
        a, b = (y_low-t["y"][moved])/g[moved], (y_high-t["y"][moved])/g[moved]
        low, high = max(low, np.minimum(a, b).max(initial=0.)), min(high, np.maximum(a, b).min(initial=math.inf))
    return low, high


def feasible_ranges(model, lead, rivals, fc, up, down, budget, base_kw, ps):
    """Continuous intervals from the common offer, forecast, voltage and purchase limits."""
    for i in range(model.n):
        for sign, room, price in ((1., up[i], ps.price_up), (-1., down[i], ps.price_down)):
            low, high = band_interval([lead, *rivals.values()], i, sign, fc, model.sigma2, ps)
            high = min(high, room, budget/(base_kw*price), ps.transformer-fc["pcc"] if sign > 0 else math.inf)
            if high > low:
                yield i, sign, price, low, high


def feasible_blocks(model, lead, rivals, fc, up, down, budget, base_kw, ps):
    """The four one-hour offers at each feasible meter and sign."""
    for i, sign, price, low, high in feasible_ranges(model, lead, rivals, fc, up, down, budget, base_kw, ps):
        for k in range(1, ps.sizes+1):
            a = low+(high-low)*k/ps.sizes
            if a > 1e-12:
                yield i, sign*a, base_kw*price*a
