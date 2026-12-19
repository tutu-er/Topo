"""Data behind the six- and ten-home figures. Only NumPy is required."""

import numpy as np

from robust import _finish, balance, design, protect, risk, sorted_bound

BREAK = 5 / 12
D_STAR = 3 / (1 + np.sqrt(1.9))
RHO = 10 / 3


def case(k, ratio=2.0, tau=3.0):
    """Half of the k inside laterals cost more. Precision labels are hidden."""
    return np.repeat([1.0, tau], k // 2), np.repeat([ratio, 1.0], k // 2)


def compare(k, ratio=2.0, tau=3.0):
    sd, price = case(k, ratio, tau)
    mean = design(sd, price, mode="mean")
    robust = design(sd, price)
    # Reuse the unit-price readout directions, optimally adjusting every input.
    # At equal prices the balanced mean optimum is also minimax, including
    # at zero spread where other, asymmetric readouts can tie.
    W = design(sd, mode="mean").W
    reuse = _finish(W, price, "reuse", 0.0)
    avg_m, avg_r = (risk(plan.W, sd, mode="mean") for plan in (mean, robust))
    max_m, max_r, max_u = (risk(plan.W, sd) for plan in (mean, robust, reuse))
    return dict(
        homes=2 * (k + 1),
        k=k,
        ratio=ratio,
        tau=tau,
        mean_avg=avg_m,
        mean_worst=max_m,
        robust_avg=avg_r,
        robust_worst=max_r,
        reuse_worst=max_u,
        saving_pct=100 * (1 - max_r / max_m),
        premium_pct=100 * (avg_r / avg_m - 1),
        redesign_pct=100 * (1 - max_r / max_u),
    )


def price_curve(k):
    for r in np.unique(np.r_[np.linspace(1, 1.04, 41), np.linspace(1.05, 4.0, 296)]):
        yield compare(k, r)


def face(c):
    """Exact ten-home frontier segment at radius 5/12, parametrized by c_A=c_B."""
    if not 2 * D_STAR / 3 <= c <= 1:
        raise ValueError("Outside the exposed segment")
    cos2 = np.repeat([c, (D_STAR - c) / 2], 2)
    mixture = np.repeat([2 * RHO, RHO], 2)
    y = np.sqrt(cos2 * (1 - cos2)) * np.array([-1, 1, -1, 1])
    return _finish(
        np.column_stack((cos2, y)) / mixture[:, None], case(4)[1], "segment", RHO / D_STAR**2
    )


def capped(mean_limit=2.0):
    """Optimal worst risk for a mean cap on the straight frontier segment."""
    d = D_STAR
    c = 2 * d - 2 * d * d * (mean_limit * (3 - d) - 1) / 5
    plan = face(c)
    return plan._replace(method="capped", lower=(12 * plan.lower - 7 * mean_limit) / 5)


def frontier(k):
    """Efficient risks at the original caps, for changing protection radius."""
    sd, price = case(k)
    if k == 2:
        radii = np.r_[0.0, np.linspace((np.sqrt(138) - 6) / 12, np.sqrt(35) / 12, 81), 1.0]
    else:
        radii = np.r_[0.0, np.linspace((np.sqrt(14) - 3) / 4, BREAK, 81)[:-1]]
    for a in radii:
        q = protect(sd, price, a)
        yield point(sd, a, q, "arc")
    if k == 4:
        for c in np.linspace(1.0, 2 * D_STAR / 3, 51):
            yield point(sd, BREAK, face(c), "segment")
        yield point(sd, 1.0, design(sd, price), "plateau")


def point(sd, a, plan, part):
    mean = risk(plan.W, sd, mode="mean")
    worst = risk(plan.W, sd)
    value = (1 - a) * mean + a * worst
    np.testing.assert_allclose(value, plan.lower, atol=1e-10, rtol=0)
    return dict(k=len(sd), radius=a, part=part, avg=mean, worst=worst, support=value)


def bounds(ratio, steps=20):
    """Running bounds for the saturated ten-home design. Prices in [3,6]."""
    sd, price = case(4, ratio)
    v = sd**2
    L, H = 0.0, np.inf
    for j in range(steps + 1):
        a, (lo, hi) = balance(v, price, 1.0, j)
        mix = a * v.sum() / a.sum()
        assert 1 <= mix.min() <= mix.max() <= 9
        lb, _ = sorted_bound(mix, price, 1.0)
        ub = (1 + v.sum() / a.sum() ** 2) / np.sum((1 - a * a) / price)
        L, H = max(L, lb), min(H, ub)
        assert H >= L - 1e-12
        yield dict(
            ratio=ratio, iteration=j, lo=lo, hi=hi, lower=L, upper=H, gap=max(0.0, H / L - 1)
        )
