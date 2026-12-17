"""Paired power profiles, uncertain voltage responses and separating planes.

Channels use differences of source-to-meter squared drops. Power is
normalized by 3 kW, resistance by 4 milliohms, and the half-difference
between opposite windows by DELTA. A column of U is one sign pair.
"""
from dataclasses import dataclass
from itertools import combinations
from math import sqrt

import numpy as np
from scipy.optimize import lsq_linear
from scipy.special import ndtr

DELTA = 3 / 200 * (2 * .004 / .8)
SIGMA = 2 * 1.02**2 * .0005
READINGS = 1800
OUTER = 15.0  # old resistance range [0, 60] / 4


def require(ok, message):
    if not ok:
        raise ValueError(message)


@dataclass(frozen=True)
class Panel:
    d: int
    actuators: tuple
    meters: tuple
    groups: tuple
    samples: int = READINGS
    floor: float = 1.
    ceiling: float = 4.

    def __post_init__(self):
        require(isinstance(self.d, int) and self.d >= 3, "At least three laterals")
        for positions in [self.actuators, self.meters]:
            require(len(positions) > 0 and len(set(positions)) == len(positions)
                    and set(positions) <= set(range(self.d)), "Access indices")
        require(len(self.groups) >= 2 and len(set(self.groups)) == len(self.groups),
                "At least two distinct maps")
        for group in self.groups:
            require(tuple(sorted(set(group))) == group and set(group) <= set(range(self.d))
                    and len(group) != 1 and len(group) < self.d, "Use flat or a proper group")
        require(isinstance(self.samples, int) and self.samples >= 1
                and 0 <= self.floor < self.ceiling <= 4, "Noise or line range")

    @property
    def kappa(self):
        return 2 * self.samples * (DELTA/SIGMA)**2

    @property
    def shape(self):
        return len(self.meters), len(self.actuators)

    @property
    def pairs(self):
        return tuple(combinations(range(len(self.groups)), 2))

    def component(self, group):
        return np.outer([int(i in group) for i in self.meters],
                        [int(i in group) for i in self.actuators]).astype(float)

    @property
    def old(self):
        # Group membership is common within a lateral. A reporting meter
        # never shares the terminal spur of an actuator in this experiment.
        common = sorted(set(self.actuators) & set(self.meters))
        return np.array([np.ones(self.shape)]+[self.component((i,)) for i in common])

    @property
    def lines(self):
        return np.array([self.component(s) for s in self.groups])

    @property
    def precision(self):
        r = self.shape[0]
        return np.eye(r)-np.ones((r,r))/(1+r)

    @property
    def whitener(self):
        r = self.shape[0]
        return np.eye(r)-(1-1/sqrt(1+r))*np.ones((r,r))/r


def siblings(d=3, samples=READINGS):
    """Sight of all but lateral 0, control of all but lateral 1."""
    groups = ((),) + tuple(g for n in range(2, d) for g in combinations(range(d), n))
    return Panel(d, tuple(i for i in range(d) if i != 1), tuple(range(1,d)), groups, samples)


def factor(x):
    """Repair a trial Gram matrix and return a directly executable profile.

    Exact arithmetic would need no shrinkage at trace one. Leave a few
    ulps for the archive check using the exact stored binary floats.
    """
    eig, v = np.linalg.eigh((x+x.T)/2)
    eig = np.maximum(0., eig)
    if eig.sum() == 0:
        eig[:] = 1.
    # The symmetric square root is insensitive to eigenbasis choices.
    u = (v*np.sqrt(eig/eig.sum()))@v.T
    return u*((1-2.e-13)/np.linalg.norm(u))


class Channel:
    """Different networks can refit the common old lines independently."""
    def __init__(self, panel):
        self.p = panel
        self.old, self.lines = panel.old, panel.lines
        self.precision = panel.precision
        self.A = np.concatenate((self.old, self.lines))
        self.whitened = panel.whitener@self.A
        self.no = len(self.old)
        self.boxes = {}
        for i,j in panel.pairs:
            which = [h for h in (i,j) if panel.groups[h]]
            index = list(range(self.no))+[self.no+h for h in which]
            signs = np.asarray([1.]*self.no+[1. if h == i else -1. for h in which])
            self.boxes[i,j] = (index,signs)

    def matrix(self, pair, z):
        ids, signs = self.boxes[pair]
        return np.einsum('b,bij->ij', np.asarray(z)*signs, self.A[ids])

    def matrix_cost(self, pair, z):
        d = self.matrix(pair, z)
        return self.p.kappa*(d.T@self.precision@d)

    def projection(self, u, pair, radius=OUTER, precomputed=None):
        """Find the closest difference under a single pair of refits.

        The returned fitted point generates a valid inequality even if
        the least-squares optimizer had stopped short of the minimum.
        """
        ids, signs = self.boxes[pair]
        a = precomputed if precomputed is not None else (self.whitened@u).reshape(len(self.A), -1)
        a = a[ids].T*signs
        extra = len(ids)-self.no
        lo = [-radius]*self.no+[self.p.floor]*extra
        hi = [ radius]*self.no+[self.p.ceiling]*extra
        fit = lsq_linear(a, np.zeros(len(a)), bounds=(lo,hi), method='bvls',
                         tol=1.e-13, max_iter=200)
        require(fit.success, "Pairwise least squares failed")
        z = np.clip(fit.x, lo, hi)
        return z

    def supports(self, u, pair, normal, radius=OUTER):
        """Smallest mean on i and largest on j for this raw score.

        Old coefficients range over [0,radius] on either map. For a
        translated range, add the known common offset to the threshold.
        """
        i,j = pair
        h = (self.A@u * normal).sum((1,2))
        old, extra = h[:self.no], h[self.no:]
        low = radius*np.minimum(old,0.).sum()+min(self.p.floor*extra[i], self.p.ceiling*extra[i])
        high = radius*np.maximum(old,0.).sum()+max(self.p.floor*extra[j], self.p.ceiling*extra[j])
        return low,high

    def separator(self, u, pair, z, split, radius=OUTER):
        """Use the closest direction but evaluate its supports afresh."""
        require(0 <= split <= 1, "Margin division")
        d = self.matrix(pair,z)
        w = self.precision@d@u
        sd = sqrt((np.sum(w**2)+np.sum(w.sum(0)**2))/self.p.kappa)
        lo,hi = self.supports(u, pair, w, radius)
        if lo <= hi or sd == 0:
            return dict(coin=True, split=.5, normal=np.zeros_like(w), threshold=0.,
                        margins=[0.,0.], separation=0.)
        b = lo-split*(lo-hi)
        gap = (lo-hi)/sd
        return dict(coin=False, normal=w, threshold=b, split=split, means=[lo,hi],
                    sd=sd, separation=gap, margins=[gap*split, gap*(1-split)])

    def assess(self, u, shares=None, radius=OUTER):
        """A valid bound for the returned filter, including a zero-distance case."""
        pairs = self.p.pairs
        if shares is None:
            shares = [.5]*len(pairs)
        a = (self.whitened@u).reshape(len(self.A),-1)
        filters, terms = [], np.zeros((len(self.lines),len(self.lines)))
        for pair,split in zip(pairs,shares,strict=True):
            z = self.projection(u,pair,radius,a)
            plane = self.separator(u,pair,z,split,radius)
            plane.update(pair=pair, parameters=z)
            i,j = pair
            terms[i,j],terms[j,i] = ndtr(-np.array(plane['margins']))
            filters.append(plane)
        totals = terms.sum(1)
        return dict(u=u, X=u@u.T, filters=filters, tails=terms, sums=totals, upper=max(totals))
