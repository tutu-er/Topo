"""Optimize for the two fitted trees, then challenge that input with full refits."""

from fractions import Fraction as Q

import cvxpy as cp
import numpy as np

from silent.history import read_tree, lift, slack, response
from .reference import masks, run, history_refit


def fitted(case):
    k = len(case["inside"])
    a, b = case["trees"]
    unit = case["unit_coeff"]
    local = (
        np.array(
            [[t["fit"][i] + t["fit"][j] for i, j in t["local"][:k]] for t in (a, b)]
        )
        / unit
    )
    h = b["fit"][b["disputed"]] / unit
    return h * np.ones((k, k)) + np.diag(local[1] - local[0])


def collision(case, direction):
    """Check the exact overlap of a specific rational direction in the QR archives."""
    a, b = [read_tree(t, case) for t in case["trees"]]
    x = a["fit"].copy()
    y = lift(a, b, x)
    unit = Q(case["unit_coeff"])
    y[b["disputed"]] = unit
    u = np.array([Q(int(i)) for i in direction])
    for i, z in enumerate(u):
        cost = unit * sum(u) / z / 2
        x[a["local"][i][0]] += cost
        y[b["local"][i][0]] -= cost
    if np.any((response(b, y) - response(a, x))[:, : len(u)] @ u != 0):
        raise ArithmeticError("Failed fitted-direction overlap check")
    return [float(slack(t, z, Q(case["cap"]))) for t, z in ((a, x), (b, y))]


def forecast(case, game, recorded=None):
    """Keep the flag uncertainty. Only replace both impedance sets by their fits."""
    k = game.k
    m = fitted(case)
    patterns = masks(game)
    mats = np.stack(
        [m.T @ (np.diag(w) - np.outer(w, w) / (game.n + w.sum())) @ m for w in patterns]
    )
    x = cp.Variable((k, k), symmetric=True)
    t = cp.Variable()
    rows = [cp.sum(cp.multiply(x, F)) >= t for F in mats]
    result = run(cp.Problem(cp.Maximize(t), [x >> 0, cp.trace(x) == 1, *rows]), 1e-10)
    lam, V = np.linalg.eigh(x.value)
    # Fix sign, keep 8 decimal digits, then check this actual rational direction.
    col = V[:, -1] * np.sign(V[0, -1])
    direction = (
        np.rint(1.0e8 * col).astype(int)
        if recorded is None
        else np.array(recorded, dtype=int)
    )
    u = direction / np.linalg.norm(direction)
    low = float(min(u @ F @ u for F in mats))
    q = np.maximum(0, np.array([row.dual_value for row in rows]))
    upper = float(np.linalg.eigvalsh(np.einsum("i,ijk->jk", q / q.sum(), mats))[-1])
    if not -1.0e-12 <= upper - low < 1.0e-7:
        raise ArithmeticError("No near-optimal rank-one point estimate for this input")
    check = history_refit(case, u[:, None], patterns[0])
    return u, dict(
        sdp=result,
        lower=low,
        upper=upper,
        eigenvalues=lam,
        direction=direction,
        overlap_slack=collision(case, direction),
        refit=check,
    )
