"""Recover a short probe sequence and read the tree from voltages. Requires only NumPy."""

import csv
import json
from itertools import product
from pathlib import Path

import numpy as np

from cases import benchmark

OUT = Path(__file__).parent / "results"


def compact(net, X, eigen_tol=1e-6, row_tol=1e-5):
    """A proposal, never an optimality test. Recheck its response after discarding modes."""
    w, V = np.linalg.eigh(X)
    use = np.flatnonzero(w > eigen_tol)[::-1]
    V = V[:, use]
    P = V * np.sqrt(w[use])
    P *= np.sign(P[np.abs(P).argmax(axis=0), np.arange(len(use))])
    P[np.linalg.norm(P, axis=1) < row_tol] = 0
    if np.linalg.norm(P) == 0:
        raise ValueError("The cutoffs removed all inputs")
    return np.round(P / (np.sqrt(net.price[:, None]) * np.linalg.norm(P)), 12)


def decoder(net, U):
    """Return columns W such that W.T @ whiten(Y) estimates all optional gains."""
    L = np.linalg.cholesky(net.C)

    def whiten(Y):
        return np.linalg.solve(L, Y).ravel()

    D = np.column_stack([whiten(np.outer(a, a @ U)) for a in net.A.T])
    W = np.linalg.lstsq(D.T, net.E, rcond=None)[0]
    if np.max(np.abs(D.T @ W - net.E)) > 1e-8:
        raise ValueError("The shared lines are not all identifiable")
    return W, whiten


def evaluate(net, U):
    W, whiten = decoder(net, U)
    effort = net.price @ (U**2).sum(axis=1)
    risk = (W**2).sum(axis=0)
    # Use the unscaled plan and the corresponding radius. Try perturbations
    # on both sides of every support along the most sensitive readout.
    radius = 0.5 / np.sqrt(risk.max())
    z = W[:, risk.argmax()]
    noise = 0.999 * radius * z / np.linalg.norm(z)
    count = 0
    for bits in product((0, 1), repeat=net.m):
        gains = np.r_[bits, np.linspace(1, 4, net.k)]
        y = whiten((net.A * gains) @ (net.A.T @ U))
        for sign in (1, -1):
            if not np.array_equal(W.T @ (y + sign * noise) > 0.5, bits):
                raise ArithmeticError("incorrect decoding")
            count += 1
    return dict(
        rounds=U.shape[1],
        active=np.sum(np.any(U != 0, axis=1)),
        checks=count,
        effort=effort,
        cost=effort * risk.max(),
        radius=radius,
    )


def main():
    designs = json.loads((OUT / "witness.json").read_text("utf8"))
    for name in ("ten", "depth3"):
        net = benchmark(name)
        X = np.array(designs[name]["full"]["X"])
        U = compact(net, X)
        row = evaluate(net, U)
        print(name, row)
        assert row["cost"] / designs[name]["full"]["lower"] <= 1 + 1e-6
        with (OUT / f"{name}_short.csv").open("w", encoding="utf8", newline="") as stream:
            w = csv.writer(stream, lineterminator="\n")
            w.writerow(["meter", *[f"u{s + 1}" for s in range(U.shape[1])]])
            for i, u in enumerate(U):
                w.writerow([i + 1, *u])
    net = benchmark("six")
    assert np.isclose(evaluate(net, np.array([[0.0], [1.0]]))["cost"], 2)
    with np.testing.assert_raises(ValueError):
        decoder(net, np.ones((2, 1)))


if __name__ == "__main__":
    main()
