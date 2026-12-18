"""Fixed vs adjustable linear scores. These checks do not select the probes."""

from math import comb
import numpy as np

from .policy import Plan


def fixed_witness(game, u, score, sigma=1.0):
    """Two laws with the same flags and a shared scalar score.

    Inputs and linear score can be arbitrary. The records at the shared
    score need not coincide. A decoder may observe the flag vector and
    postprocess the single number in any randomized way.
    """
    k, n = game.k, game.n
    u, score = np.asarray(u, float), np.asarray(score, float)
    if (
        u.ndim != 2
        or u.shape[0] != k
        or not u.shape[1]
        or score.shape != (k + n, u.shape[1])
        or not np.isfinite(u).all()
        or not np.isfinite(score).all()
        or not np.isfinite(sigma)
        or sigma <= 0
    ):
        raise ValueError("Check input, score and scale")
    v = float(game.variance())
    pooled = np.r_[np.full(k, v), np.ones(n)][:, None]
    row_norms = np.sum(score[:k] ** 2, axis=1)
    degraded = np.argsort(-row_norms, kind="stable")[: game.bad]
    w = np.ones(k)
    w[degraded] = float(game.eta)
    scale = np.r_[1 / w, np.ones(n)][:, None]
    var = np.sum(scale * score**2)
    average = np.sum(pooled * score**2)
    if var < average - 1e-12 * average:
        raise ArithmeticError("A maximal variance fell below the average")

    d = k / (1 + np.sqrt(1 + k / (n * v)))
    y0 = np.zeros_like(score)
    y1 = np.zeros_like(score)
    y0[:k] = d * u / 2
    y1[:k] = u.sum(axis=0) - y0[:k]
    y1 -= np.sum((y1 - y0) / pooled, axis=0) / np.sum(1 / pooled)
    gap = np.sum(score * (y1 - y0))
    radius_sq = gap**2 / (4 * var * sigma**2) if var else 0.0
    bound = np.sum(u**2) * d**2 / (4 * v * sigma**2)
    np.testing.assert_allclose(
        np.sum((y1 - y0) ** 2 / pooled), 4 * bound * sigma**2, rtol=1e-12
    )
    if radius_sq > bound * (1 + 2e-12):
        raise ArithmeticError("Compressed score exceeds the uniform-design bound")
    mass = 1 / (1 + radius_sq)
    # C_w score / var maps a unit scalar displacement to the raw records.
    lift = scale * score / var if var else np.zeros_like(score)
    laws = []
    for mean, sign in ((y0, 1), (y1, -1)):
        step = sign * gap / 2 * lift
        if not radius_sq:
            atoms, probs = mean[None], np.ones(1)
        else:
            atoms = np.stack((mean + step, mean - step / radius_sq))
            probs = np.array([mass, radius_sq * mass])
        noise = ((atoms - mean) / sigma / np.sqrt(scale)).reshape(len(probs), -1)
        np.testing.assert_allclose(probs @ noise, 0, atol=1e-12)
        # The centered two-point law has rank at most one. Its whitened
        # trace is its only possible nonzero eigenvalue.
        top = probs @ np.sum(noise**2, axis=1)
        np.testing.assert_allclose(top, float(radius_sq > 0), atol=2e-12, rtol=0)
        laws.append(dict(mean=mean, support=atoms, probabilities=probs, top=top))
    shared = [np.sum(score * row["support"][0]) for row in laws]
    np.testing.assert_allclose(*shared, rtol=1e-12, atol=1e-12)
    return dict(
        w=w,
        variance_factor=var,
        average_variance=average,
        laws=laws,
        shared_score=shared[0],
        risk_lower=mass / 2,
        universal_lower=0.5 / (1 + bound),
    )


def score_count(game):
    """Minimum number of precomputed real linear scores at exact optimal energy.

    Applies to binary, truthful flags with arbitrary late postprocessing.
    Each extreme detector is affine in individual flags and their pair products.
    """
    k, ell = game.k, game.bad
    if game.eta == 1 or ell in (0, k):
        return 1
    if ell in (1, k - 1):
        return k
    return comb(k, 2)


def confirm_scores(plan, flags, alpha=0.1):
    """Check all maximal masks at the reported (finite precision) optimum."""
    g = plan.game
    frozen = Plan.fixed_score(g, alpha, plan.sigma)
    fixed = frozen.decode()
    record = fixed_witness(g, frozen.inputs, fixed.score, plan.sigma)
    for i, law in enumerate(record["laws"]):
        p = np.array([fixed.probability(y) for y in law["support"]])
        loss = law["probabilities"] @ abs(p - i)
        np.testing.assert_allclose(loss, alpha, rtol=0, atol=2e-12)
        law.update(decisions=p, error=loss)
    np.testing.assert_allclose(
        [record["risk_lower"], record["universal_lower"]], alpha, rtol=0, atol=2e-12
    )
    bank = np.stack([plan.decode(w).score.ravel() for w in flags])
    rank = int(np.linalg.matrix_rank(bank))
    if rank != score_count(g):
        raise ArithmeticError("Dimension of the optimal score span")
    return dict(
        fixed_energy=frozen.energy,
        witness=record,
        extreme_count=len(flags),
        score_rank=rank,
    )
