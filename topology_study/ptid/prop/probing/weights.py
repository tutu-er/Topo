"""How much each question counts in an order, and how far its predicted separation is trusted."""
from __future__ import annotations

import math

import numpy as np

from .. import config


def weights(H, lead, questions):
    """w_R = 2 / (1 + e^(g / 2)), g = H(R) - H(leader): twice the chance that the leader is wrong on R, as
    calibrated on the development days: 1 at a tie, less the further behind R is. (The scores' own odds would be e^-g; in
    practice they were too sure, and half the gap fits.)"""
    return {k: 2.*(1./(1.+math.exp(min(50., (H[k]-H[lead])/2)))) for k in questions}


def kappa(realised, predicted):
    """kappa_R in (0, 1]: how much of the predicted evidence of question R the last hours really gave.

    Model: the sum r of the hourly gap changes is N(s K e, 2 e), e the predicted sum, K ~ N(1, 1) on [0, 2] the share of it
    that is real, and s = +1 when the leader is right, -1 when the rival is (even odds). kappa_R is K's posterior mean, at
    most 1; before any evidence it is 1. The numbers are config.KAPPA_*."""
    K, odds = np.linspace(0., config.KAPPA_MOST, config.KAPPA_GRID), config.KAPPA_RIVAL
    base = -((K-config.KAPPA_MEAN)/config.KAPPA_SD)**2/2-K**2*max(predicted, 0.)/4
    log_post = np.logaddexp(math.log1p(-odds)+(base+K*realised/2), math.log(odds)+base-K*realised/2)
    w = np.exp(log_post-log_post.max())
    return min(1., float((w*K).sum()/w.sum()))


def trusted(lead, rival, k):
    """The rival's prediction moved towards the leader's by sqrt(kappa): the order then sees kappa times the predicted
    separation q of this rival, and nothing else of it changes. This is all that kappa does: it does not move a question's
    target, its gap, the leader, or the readings, and the evidence sums that feed it use the unscaled prediction."""
    a = math.sqrt(k)
    return dict(rival, s=lead["s"]+a*(rival["s"]-lead["s"]), ds=lead["ds"]+a*(rival["ds"]-lead["ds"]))
