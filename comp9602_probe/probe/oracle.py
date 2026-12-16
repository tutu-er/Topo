"""Direct sparse conic model for support functions and fixed-design separation."""
from dataclasses import dataclass
from time import perf_counter

import clarabel as cl
import numpy as np
from scipy import sparse

from .certificates import CheckedDomain, Checker
from prepare import CONFIG as CFG


def cone_system(domains):
    lo = np.concatenate([d.lo for d in domains])
    hi = np.concatenate([d.hi for d in domains])
    p = len(lo)
    parts = [-sparse.eye(p), sparse.eye(p)]
    rhs = [-lo, hi]
    cones = [cl.NonnegativeConeT(2*p)]
    offset, h = 0, 2*p
    tails = []
    for dom in domains:
        # Clarabel convention: Bx + s = b, s = (rho, A x - c) in Q.
        k, n = dom.A.shape
        if k:
            rows = np.zeros((1+k, p))
            rows[1:, offset:offset+n] = -dom.A
            parts.append(sparse.csc_matrix(rows))
            rhs.append(np.r_[dom.radius, -dom.c])
            cones.append(cl.SecondOrderConeT(1+k))
            tails.append(slice(h+1, h+1+k))
            h += k+1
        else:
            tails.append(slice(h, h))
        offset += n
    return sparse.vstack(parts, format="csc"), np.concatenate(rhs), cones, tails


def settings():
    s = cl.DefaultSettings()
    s.verbose = False
    s.max_threads = 1
    s.max_iter = 250
    s.time_limit = CFG["solver_seconds"]
    s.tol_feas = s.tol_gap_abs = s.tol_gap_rel = CFG["solver_tolerance"]
    return s


def solve_checked(solver):
    ret = solver.solve()
    if str(ret.status) not in ("Solved", "AlmostSolved"):
        raise ArithmeticError(f"Clarabel {ret.status} after {ret.iterations} iterations")
    return ret


@dataclass(frozen=True)
class Witness:
    x: np.ndarray
    vectors: tuple
    lo: float
    hi: float
    cut: np.ndarray
    status: str
    repair: float
    seconds: float


class Separator:
    def __init__(self, design):
        self.design = design
        self.check = Checker(design)
        self.B, self.b, self.cones, self.tails = cone_system(design.domains)

    def __call__(self, counts):
        start = perf_counter()
        d = self.design
        if d.overlap is not None:
            # This is an exact certificate only after both domain and
            # all-action checks, even if the lower resistance bound is zero.
            zero = tuple(np.zeros_like(dom.c) for dom in d.domains)
            lo, hi, cut = self.check.interval(counts, d.overlap, zero)
            if not np.any(cut):
                return Witness(d.overlap, zero, lo, hi, cut, "coincident_witness", 0.,
                               perf_counter()-start)
        w = counts / counts.sum()
        # P and q of the convex quadratic, omitting only its constant term.
        H = d.F.reshape(-1, d.F.shape[-1])
        weighted = (w[:, None, None] * d.F).reshape(H.shape)
        P = sparse.triu(sparse.csc_matrix(weighted.T @ H), format="csc")
        q = weighted.T @ d.shift.ravel()
        solver = cl.DefaultSolver(P, q, self.B, self.b, self.cones, settings())
        sol = solve_checked(solver)
        raw = np.array(sol.x)
        x = d.repair(raw)
        vectors = tuple(-np.array(sol.z)[s] for s in self.tails)
        lo, hi, cut = self.check.interval(counts, x, vectors)
        return Witness(x, vectors, lo, hi, cut, str(sol.status),
                       float(np.max(abs(raw - x))), perf_counter() - start)


class LinearOracle:
    """Reuse one factorization pattern across all terminal voltage objectives."""
    def __init__(self, dom):
        self.dom, self.check = dom, CheckedDomain(dom)
        B, b, cones, tails = cone_system((dom,))
        self.tail = tails[0]
        p = len(dom.lo)
        self.solver = cl.DefaultSolver(sparse.csc_matrix((p, p)), np.zeros(p), B, b, cones, settings())

    def __call__(self, g):
        scale = 100.
        self.solver.update(q=g * scale)
        sol = solve_checked(self.solver)
        x = self.dom.feasible(np.array(sol.x))
        v = -np.array(sol.z)[self.tail] / scale
        lo, hi = self.check.linear_interval(g, x, v)
        return lo, hi, str(sol.status)
