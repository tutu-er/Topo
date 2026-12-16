"""Optimize Gaussian decision margins on a graph with a fixed design.

Units: F is normalized per-trial separation. A decision has whitened
separation sqrt(F)/s with s = 1/sqrt(2 N G(1) K). The rate in our LP is
R=(2 u s)^2 so a single binary pair has R=F exactly, u=Q^{-1}(eps).
"""
from dataclasses import dataclass
from math import pi, sqrt

import numpy as np
from scipy.special import ndtr, ndtri

from multi.algebra import G, require

NORMAL = 1/sqrt(2*pi)
SCALE = 2*48*G(1)
OPTIONS = dict(primal_feasibility_tolerance=1e-9, dual_feasibility_tolerance=1e-9,
               time_limit=30.)


def Q(t):
    return ndtr(-t)


def phi(t):
    return NORMAL*np.exp(-.5*t*t)


def units(eps):
    return 4*float(ndtri(eps))**2/SCALE


@dataclass(frozen=True)
class Balance:
    rate: float          # value from the constructed thresholds
    s: float
    potential: np.ndarray
    risk: np.ndarray     # row sums, per original hypothesis
    margin: np.ndarray   # forward arcs first, then reverse
    mass: np.ndarray     # per original hypothesis dual weights
    support: np.ndarray  # R(v) <= support @ F(v)
    iterations: int
    max_residual: float
    mode: str


class Decisions:
    def __init__(self, graph, eps=.05):
        require(0 < eps < .5, "An individual failure target below 1/2 is required")
        self.graph = g = graph
        self.eps = eps
        self.u = -ndtri(eps)
        self.i, self.j, self.m = g.arcs()
        self.degree = self.sum(np.ones_like(self.m))
        self.v = -ndtri(eps/self.degree)

    def sum(self, a):
        return np.bincount(self.i, a*self.m, self.graph.n)

    def row_root(self, f, y, s):
        """T_i(y,s) is the least replacement for y_i with all neighbors fixed.

        A self arc here stands for another vertex in the same class.
        Both endpoints are updated together only after finding the root.
        Start where some term alone saturates eps, then use scalar Newton
        from below. Positive standardized margins make Q convex.
        """
        i, j, n = self.i, self.j, self.graph.n
        length = s*np.sqrt(f)
        base = y[j]-.5*f
        root = np.full(n, -np.inf)
        np.maximum.at(root, i, base+self.u*length)
        for _ in range(24):
            t = (root[i]-base)/length
            grad = phi(t)/length
            total = self.sum(grad)
            res = self.sum(Q(t))-self.eps
            if np.max(abs(res)) < 2e-12*self.eps:
                break
            require(min(total) > 0 and min(t) > 0, "Invalid row threshold")
            root += res/total
        require(np.max(abs(res)) < 2e-8*self.eps, "Decision row root did not converge")
        w = grad*self.m/total[i]
        p = np.bincount(i*n+j, w, n*n).reshape(n, n)
        b = np.bincount(i, w*t*np.sqrt(f), n)
        h = np.bincount(i, w*f/2, n)
        return root, p, b, h

    def linearized(self, f, y, s, max_steps):
        """Solve one (n+1)-dimensional graph system after each row update.

        With exact probability values P is irreducible on the connected
        graph. Tiny densities can round to zero. Use a vanishing mix
        with the uniform kernel to stabilize the solve. The stopping
        residual and the two certificates use the original kernel.
        """
        n = self.graph.n
        ident = np.eye(n)
        ridge = 1e-6
        for it in range(1, max_steps+1):
            target, prob, b, h = self.row_root(f, y, s)
            residual = float(np.max(abs(target-y)))
            if residual < 1e-9*min(f):
                return y, s, it, residual
            if residual < 1e-4*max(1., max(abs(y))) or it >= 10:
                ridge = 1e-11
            mat = ident-((1-ridge)*prob+ridge/n)
            step = np.linalg.solve(np.column_stack((mat[:, :-1], -b)), -h)
            y, s = np.r_[step[:-1], 0.], float(step[-1])
            require(s > 0 and np.all(np.isfinite(step)), "Invalid graph solution")
        residual = float(np.max(abs(self.row_root(f, y, s)[0]-y)))
        return y, s, it, residual

    def fixed_direction(self, slopes, center):
        """Largest feasible s for fixed standardized margins slopes/s - center."""
        require(min(slopes) > 0, "Nonpositive test margin")
        lo = min(slopes)/(max(self.v)+center)
        hi = min(slopes)/(self.u+center)
        # Solve max_i r_i(1/s)=eps from the high-risk side. This maximum
        # is convex and decreasing over the search interval.
        a = 1/hi
        for step in range(1, 27):
            t = a*slopes-center
            risk = self.sum(Q(t))
            row = int(np.argmax(risk))
            error = risk[row]-self.eps
            if error <= 3e-14*self.eps:
                break
            a += error/self.sum(phi(t)*slopes)[row]
        require(abs(error) < 2e-10*self.eps and 1/a >= lo*.999999, "Precision root")
        return 1/a, row, step

    def optimize(self, values, mode="joint", limit=55):
        """Return feasible margins and a global supporting inequality.

        Modes are the joint sufficient certificate, unshifted sufficient
        certificate, and the intersection of the necessary star tests.
        """
        g, i, j = self.graph, self.i, self.j
        require(mode in ("joint", "plain", "stars"), "Unknown margin model")
        values = np.asarray(values, dtype=float)
        require(values.shape == (g.p,) and min(values) > 0, "Missing edge distance")
        f = np.tile(values, 2)
        length = np.sqrt(f)
        y = np.zeros(g.n)
        scale, center = (1., self.u) if mode == "stars" else (.5, 0.)
        it, residual = 0, 0.
        if mode == "joint":
            # Scale the system so the shortest squared edge is one.
            a = float(min(f))
            y, _, it, residual = self.linearized(f/a, y, 1/(2*max(self.v)), limit)
            y *= a
        slopes = scale*length + (y[i]-y[j])/length
        s, row, steps = self.fixed_direction(slopes, center)
        # An infinitesimal precision reserve also protects floating point
        # comparisons. Final certificates use rational witnesses.
        s *= 1-2e-12
        t = slopes/s-center
        risk = self.sum(Q(t))
        require(min(t) > 0 and max(risk) <= self.eps*(1+1e-12), "Decision infeasible")
        mass = np.zeros(g.n)
        if mode == "joint":
            mass = np.exp((y-max(y))/s**2)
        else:
            mass[row] = 1.
        mass /= g.size @ mass
        k = mass[i]*phi(t)
        l = mass @ (g.size*(risk-self.eps)) + k @ (np.tile(g.count, 2)*(t+center))
        mu = (np.maximum(k[:g.p], k[g.p:]) if mode == "joint"
              else scale*(k[:g.p]+k[g.p:]))*g.count
        require(l > 0 and max(mu) > 0., "No supporting price")
        r = np.sqrt(values)
        support = ((2*self.u/l)**2*(mu@r))*(mu/r)
        rate = (2*self.u*s)**2
        require(rate <= support @ values*(1+5e-10), "Inner gap reversed")
        return Balance(rate, s, y, risk, t, mass, support, it or steps, residual, mode)
