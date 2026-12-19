"""Independent block SDP. 'two' optimizes every signed two-lateral experiment."""

from dataclasses import dataclass

import cvxpy as cp
import numpy as np
from scipy import sparse


@dataclass
class Reference:
    X: np.ndarray
    lower: float
    upper: float
    status: str
    iterations: int
    Z: np.ndarray
    weights: np.ndarray
    atoms: np.ndarray
    pulses: np.ndarray
    shift: np.ndarray

    @property
    def gap(self):
        return self.upper / self.lower - 1


def dictionary(net):
    """Physical directions on each subtree: equal amplitude, cost or inverse price."""
    p = net.price[:, None]
    S = net.A[:, : net.m]
    D = np.column_stack([p**t * S for t in (0.5, 0, -0.5)])
    return D / np.linalg.norm(D, axis=0)


def price(H, mode, D):
    if mode in ("full", "average", "dnn"):
        return np.linalg.eigvalsh(H)[-1]
    if mode == "solo":
        return H.diagonal().max()
    i, j = np.triu_indices(len(H), 1)
    a, b = H[i, i], H[j, j]
    two = np.max((a + b + np.hypot(a - b, 2 * H[i, j])) / 2)
    if mode == "two":
        return two
    return max(two, np.max(np.sum(D * (H @ D), axis=0)))


def reference(net, mode="full", tol=1e-8, solver="CLARABEL"):
    """Minimize variance at fixed spend. Obtain upper and lower bounds independently."""
    k, m = net.k, net.m
    D = dictionary(net)
    cons = []
    if mode in ("full", "average", "dnn"):
        X = cp.Variable((k, k), symmetric=True)
        cons.append(X >> 0)
        if mode == "dnn":
            # Necessary condition for trials that never mix signs. The returned
            # pulses only realize the relaxation and may have mixed signs.
            positive = X >= 0
            cons.append(positive)
    elif mode == "solo":
        X = cp.diag(cp.Variable(k, nonneg=True))
    elif mode in ("two", "hybrid"):
        i, j = np.triu_indices(k, 1)
        a, b, c = (cp.Variable(len(i)) for _ in range(3))
        cons.append(cp.SOC(a + b, cp.vstack([a - b, 2 * c])))
        incidence = np.eye(k)
        diag = incidence[:, i] @ a + incidence[:, j] @ b
        T = sparse.coo_matrix(
            (np.ones(len(i)), (i + k * j, np.arange(len(i)))), shape=(k * k, len(i))
        )
        V = cp.reshape(T @ c, (k, k), order="F")
        X = cp.diag(diag) + V + V.T
        if mode == "hybrid":
            mix = cp.Variable(D.shape[1], nonneg=True)
            X = X + D @ cp.diag(mix) @ D.T
    else:
        raise ValueError(mode)
    cons.append(cp.trace(X) == 1)

    # Positive diagonal congruence and a change of variance units.
    F0 = net.info(np.eye(k) / k)
    scale = np.linalg.solve(F0, net.E).diagonal().max()
    d = 1 / np.sqrt(F0.diagonal())
    gram = cp.multiply(net.M * np.outer(d, d), net.B.T @ X @ net.B)
    E = d[:, None] * net.E / np.sqrt(scale)
    S = cp.Variable((m, m), symmetric=True)
    cone = cp.bmat([[gram, E], [E.T, S]]) >> 0
    objective = cp.trace(S) / m if mode == "average" else cp.max(cp.diag(S))
    prob = cp.Problem(cp.Minimize(objective), cons + [cone])
    if solver == "CLARABEL":
        prob.solve(
            solver=solver,
            tol_gap_abs=tol,
            tol_gap_rel=tol,
            tol_feas=tol,
            max_iter=300,
            max_threads=1,
        )
    else:
        prob.solve(solver=solver, eps=tol, max_iters=120000)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        raise ArithmeticError(prob.status)

    # Factor actual affordable probes, projecting each 2x2 block before summing.
    if mode in ("two", "hybrid"):
        u, v = np.maximum(0, a.value), np.maximum(0, b.value)
        lim = np.sqrt(u * v)
        y = np.clip(c.value, -lim, lim)
        z = np.divide(y, np.sqrt(u), out=np.zeros_like(y), where=u > 0)
        pair = incidence[:, i] * np.sqrt(u) + incidence[:, j] * z
        rest = np.bincount(j, weights=np.maximum(0, v - z * z), minlength=k)
        pulses = np.column_stack([pair, np.diag(np.sqrt(rest))])
        if mode == "hybrid":
            pulses = np.column_stack([pulses, D * np.sqrt(np.maximum(0, mix.value))])
    else:
        q, U = np.linalg.eigh(X.value)
        pulses = U * np.sqrt(np.maximum(0, q))
        if mode == "dnn":
            repair = max(0, -(pulses @ pulses.T).min()) + 1e-14
            pulses = np.column_stack([pulses, np.full(k, np.sqrt(repair))])

    # A small amount of solo probing keeps the verification solve nonsingular.
    pulses = np.column_stack([pulses, 1e-5 * np.eye(k)])
    pulses /= np.linalg.norm(pulses)
    plan = pulses @ pulses.T
    var = net.variances(plan)
    hi = var.mean() if mode == "average" else var.max()

    # Any nonnegative mixture and witness columns give a valid lower bound.
    dual = cone.dual_value
    w = np.maximum(dual[-m:, -m:].diagonal(), 1e-12)
    if mode == "average":
        w = np.ones(m)
    w /= w.sum()
    Z = -d[:, None] * dual[:-m, -m:] / w
    H = net.adjoint((Z * w) @ Z.T)
    num = Z.diagonal().mean() ** 2 if mode == "average" else w @ (Z.diagonal() ** 2)
    shift = np.zeros_like(H)
    if mode == "dnn":
        W = positive.dual_value
        shift = np.maximum((W + W.T) / 2, 0)
        if plan.min() < 0:
            raise ArithmeticError("negative entry after repair")
    lo = num / price(H + shift, mode, D)
    return Reference(plan, lo, hi, prob.status, prob.solver_stats.num_iters, Z, w, D, pulses, shift)
