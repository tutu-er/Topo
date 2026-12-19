"""Priced probes for nested feeder contractions. The design algorithm uses only NumPy."""

from dataclasses import dataclass

import numpy as np


class Feeder:
    """Zero-based groups of metered laterals. Columns 0:m are optional lines."""

    def __init__(self, groups, price, covariance):
        price = np.asarray(price, dtype=float)
        C = np.asarray(covariance, dtype=float)
        k = price.size
        if k < 2 or price.shape != (k,) or not np.all(np.isfinite(price) & (price > 0)):
            raise ValueError("Expected at least two positive prices")
        if (
            C.shape != (k, k)
            or not np.isfinite(C).all()
            or not np.allclose(C, C.T, rtol=1e-13, atol=1e-15)
        ):
            raise ValueError("Expected a symmetric noise matrix")
        C = (C + C.T) / 2
        np.linalg.cholesky(C)
        sets = tuple(frozenset(g) for g in groups)
        if not sets or len(sets) != len(set(sets)):
            raise ValueError("Supply distinct internal groups")
        for s in sets:
            if len(s) < 2 or not s <= set(range(k)):
                raise ValueError("A common line must cover at least two valid meters")
            if any(s & r and not (s <= r or r <= s) for r in sets):
                raise ValueError("Crossing groups cannot share a tree")
        self.k, self.m = k, len(sets)
        self.groups, self.price, self.C = sets, price, C
        S = np.array([[i in s for s in sets] for i in range(k)])
        self.A = np.column_stack([S, np.eye(k)])
        self.B = self.A / np.sqrt(price[:, None])
        self.M = self.A.T @ np.linalg.solve(C, self.A)
        self.M = (self.M + self.M.T) / 2
        self.E = np.eye(k + self.m, self.m)

    def info(self, X):
        """X = K^(1/2) U U' K^(1/2), so its trace is the spend."""
        return self.M * (self.B.T @ X @ self.B)

    def adjoint(self, H):
        return self.B @ (self.M * H) @ self.B.T

    def inputs(self, X):
        """An actual sequence of k signed probes for a positive definite X."""
        return np.linalg.cholesky(X) / np.sqrt(self.price[:, None])

    def variances(self, X):
        return np.linalg.solve(self.info(X), self.E).diagonal()


@dataclass
class Result:
    X: np.ndarray  # trace one, in priced coordinates
    lower: float
    upper: float
    Z: np.ndarray  # best lower-bound witness, one column per target
    weights: np.ndarray
    history: list
    steps: int
    converged: bool

    @property
    def gap(self):
        return self.upper / self.lower - 1


def lower_bound(net, Z, weights, *, solo=False, average=False):
    """Feasible dual bound even if Z is not an inverse times E."""
    weights = np.asarray(weights, dtype=float)
    if np.any(weights < 0) or weights.sum() <= 0:
        raise ValueError("Use nonnegative weights of positive total mass")
    weights = np.full(net.m, 1 / net.m) if average else weights / weights.sum()
    h = net.adjoint((Z * weights) @ Z.T)
    rho = h.diagonal().max() if solo else np.linalg.eigvalsh(h)[-1]
    v = Z.diagonal()
    num = v.mean() ** 2 if average else weights @ (v * v)
    return num / rho if rho > 0 else 0.0


def _basis(k, solo):
    i, j = np.triu_indices(k)
    if solo:
        i = j = np.arange(k)
    e = np.eye(k)
    half = e[i, :, None] * e[j, None, :]
    return (half + half.transpose(0, 2, 1)) / np.sqrt(2 + 2 * (i == j))[:, None, None]


def _state(net, X, mu, average):
    """Interior objective and the inverse columns reused in its derivatives."""
    L = np.linalg.cholesky(X)
    F = net.info(X)
    Z = np.linalg.solve(F, net.E)
    v = Z.diagonal()
    slack = 1 - (np.array([v.mean()]) if average else v)
    if slack.min() <= 0 or v.min() <= 0 or not np.isfinite(v).all():
        raise ValueError("Outside the strict barrier domain")
    obj = np.trace(X) - mu * (2 * np.log(L.diagonal()).sum() + np.log(slack).sum())
    w = mu / slack
    if average:
        w = np.full(net.m, w[0] / net.m)
    return obj, F, Z, v, w


def _hessian(invX, F, Z, w, mu, basis, dF, average):
    """The three terms are log determinant, constraint curvature and log slack."""
    n = len(basis)

    def flat(x):
        return x.reshape(n, -1)

    W = dF @ Z
    J = np.sum(W * Z, axis=1) * w
    if average:
        J = J.sum(axis=1, keepdims=True)
    return (
        mu * flat(invX @ basis @ invX) @ flat(basis).T
        + 2 * flat((np.linalg.inv(F) @ W) * w) @ flat(W).T
        + J @ J.T / mu
    )


def solve(net, *, solo=False, average=False, tol=1e-6, limit=160):
    """Minimize the largest (or mean) line variance at unit spend.

    The search instead minimizes trace subject to a variance cap of one.
    The result contains the best feasible unit-spend plan and global bounds.
    The limit counts Newton steps, excluding barrier parameter changes.
    """
    if not 0 < tol < 1 or limit < 0:
        raise ValueError("Need 0 < tol < 1 and a nonnegative iteration limit")
    eye = np.eye(net.k)
    basis = _basis(net.k, solo)
    dF = net.info(basis)
    flat = basis.reshape(len(basis), -1)
    mu = net.variances(eye).max()
    X = 2 * mu * eye
    history, lo, hi, steps = [], 0.0, np.inf, 0
    while True:
        obj, F, Z, v, w = _state(net, X, mu, average)
        mass = w / w.sum()
        lb = lower_bound(net, Z, mass, solo=solo, average=average)
        ub = np.trace(X) * (v.mean() if average else v.max())
        if lb > lo:
            lo, witness, weights = lb, Z, mass
        if ub < hi:
            hi, plan = ub, X / np.trace(X)
        gap = hi / lo - 1
        if gap < -1e-8:
            raise ArithmeticError("Bounds crossed beyond numerical tolerance")
        if not history or history[-1]["step"] != steps:
            history.append(dict(step=steps, mu=mu, lower=lo, upper=hi, gap=gap))
        if gap <= tol or steps >= limit:
            return Result(plan, lo, hi, witness, weights, history, steps, gap <= tol)

        invX = np.linalg.inv(X)
        grad = eye - mu * invX - net.adjoint((Z * w) @ Z.T)
        g = flat @ grad.ravel()
        if np.linalg.norm(g) <= min(0.2, mu * (net.k + net.m) / np.trace(X)):
            mu /= 5
            continue
        hess = _hessian(invX, F, Z, w, mu, basis, dF, average)
        direction = np.linalg.solve(hess, -g)
        slope = g @ direction
        if slope >= 0:
            raise ArithmeticError("Numerical Newton step is not a descent direction")
        delta = (direction @ flat).reshape(X.shape)
        alpha = 1.0
        for _ in range(60):
            trial = X + alpha * delta
            try:
                merit = _state(net, trial, mu, average)[0]
                if merit <= obj + 0.01 * alpha * slope + 5e-15 * hi:
                    break
            except (np.linalg.LinAlgError, ValueError):
                pass
            alpha /= 2
        else:
            raise ArithmeticError("Line search failed")
        X = trial
        steps += 1


if __name__ == "__main__":
    from cases import benchmark

    for name in ("six", "ten", "depth3"):
        feeder = benchmark(name)
        answer = solve(feeder)
        print(
            f"{name:8}  {feeder.m} lines   cost [{answer.lower:.8f}, {answer.upper:.8f}]"
            f"   {answer.steps} Newton steps   gap {answer.gap:.2g}"
        )
        if feeder.k <= 4:
            print("Unit-cost probes, columns are trials\n", feeder.inputs(answer.X).round(5))
