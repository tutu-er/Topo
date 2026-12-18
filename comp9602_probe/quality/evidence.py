"""Common-atom lower bounds in the complete observation space."""

import numpy as np


def common_atom(u, d, w0, w1, n, sigma=1):
    """Construct the two actual laws. They need not have equal atom masses."""
    k = len(u)
    shape = (k + n, u.shape[1])
    v0, v1 = [np.r_[1 / w, np.ones(n)][:, None] for w in (w0, w1)]
    v = (v0 + v1) / 2
    y0 = np.zeros(shape)
    y1 = np.zeros(shape)
    y0[:k] = d[:, None] * u / 2
    y1[:k] = u.sum(axis=0) - y0[:k]
    y1 -= np.sum((y1 - y0) / v, axis=0) / np.sum(1 / v)
    z = (y1 - y0) / v
    meet = y0 + v0 * z / 2
    np.testing.assert_allclose(meet, y1 - v1 * z / 2, atol=1e-12)
    laws = []
    for y, variance in ((y0, v0), (y1, v1)):
        dr = meet - y
        radius_sq = np.sum(dr**2 / variance) / sigma**2
        p = 1 / (1 + radius_sq)
        outside = y - dr / radius_sq
        probs = np.array([p, 1 - p])
        support = np.stack((meet, outside))
        noise = ((support - y) / np.sqrt(variance) / sigma).reshape(2, -1)
        np.testing.assert_allclose(probs @ noise, 0, atol=5e-13)
        spectrum = np.linalg.eigvalsh((noise.T * probs) @ noise)
        np.testing.assert_allclose(spectrum[-1], 1, atol=3e-12, rtol=0)
        np.testing.assert_allclose(spectrum[:-1], 0, atol=3e-12, rtol=0)
        laws.append(
            dict(mean=y, support=support, probabilities=probs, top=float(spectrum[-1]))
        )
    risk = 1 / sum(1 / law["probabilities"][0] for law in laws)
    f = np.sum(z * (y1 - y0))
    np.testing.assert_allclose(risk, 1 / (2 + f / (2 * sigma**2)), atol=1e-14, rtol=0)
    return dict(laws=laws, risk=risk, distance_sq=f)


def certify(plan, w0, w1, alpha=0.1):
    """Use a same-mask pair for tagged tests, a complementary pair for blind tests."""
    g = plan.game
    test = plan.decode(None if plan.blind else w0)
    if not plan.blind:
        np.testing.assert_array_equal(w0, w1)
    v, u = test.score, test.probe
    np.testing.assert_allclose(v.sum(axis=0), 0, atol=5e-13)
    np.testing.assert_allclose(np.diag(v[: g.k] @ u.T), 0, atol=5e-13)
    np.testing.assert_allclose(np.sum(v[: g.k] @ u.T), test.distance, atol=5e-13)
    for w in (w0, w1):
        np.testing.assert_allclose(
            np.sum(v**2 / np.r_[w, np.ones(g.n)][:, None]), 1, atol=5e-13
        )
    pair = common_atom(u, test.fit, w0, w1, g.n, plan.sigma)
    for h, law in enumerate(pair["laws"]):
        decisions = np.array([test.probability(y) for y in law["support"]])
        loss = law["probabilities"] @ abs(decisions - h)
        np.testing.assert_allclose(loss, alpha, atol=2e-12, rtol=0)
        law.update(decisions=decisions, error=loss)
    return dict(
        w0=w0,
        w1=w1,
        score=v,
        probe=u,
        d=test.fit,
        threshold=test.threshold,
        width=test.width,
        **pair,
    )


def unequal(game, plan, w):
    """A concentrated input verifies why the blind proof uses a harmonic bound."""
    u = np.zeros((game.k, 1))
    u[0, 0] = np.sqrt(plan.energy)
    d = plan.decode().fit
    pair = common_atom(u, d, w, w[::-1], game.n, plan.sigma)
    np.testing.assert_allclose(
        pair["distance_sq"], plan.decode().distance ** 2, rtol=2e-13
    )
    return dict(
        common_masses=[law["probabilities"][0] for law in pair["laws"]],
        risk=pair["risk"],
    )
