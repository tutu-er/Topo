"""Solve the meter-specific cone with a scalar search. No cone library on the fast path.

The outer threshold rho prices a loss of probe capacity. The inner level sigma
allocates the adverse budget. Only a gap in the recovered experiment triggers
the exact SDP. Inputs to Experiment are variances throughout.
"""

import numpy as np

from robust import _finish, _transverse


def fill(base, extra, cap, budget):
    """Fill q = clip(sigma*sqrt(extra), base, cap) by a sweep over 2k breakpoints."""
    if budget <= 0:
        return 0.0
    if ((cap - base) / extra).sum() <= budget:
        return np.inf
    root = np.sqrt(extra)
    points = np.r_[base / root, cap / root]
    order = points.argsort(kind="stable")
    level = points[order]
    slope = np.cumsum(np.r_[1 / root, -1 / root][order])
    amount = np.cumsum(slope[:-1] * np.diff(level))
    j = np.searchsorted(np.maximum.accumulate(amount), budget)
    if j == len(amount):  # all useful increases are consumed to working precision
        return level[-1]
    return level[j] + (budget - (amount[j - 1] if j else 0.0)) / slope[j]


def _at(case, rho):
    b, d, h = case.base, case.extra, case.count
    limit = rho * case.price
    cap = np.clip(limit, b, b + d)
    sigma = fill(b, d, cap, h)
    if h == 0:
        return sigma, b, (limit > b).astype(float)
    level = sigma * np.sqrt(d)
    q = np.clip(level, b, cap)
    c = np.where(limit > b + d, 1.0, np.minimum(1.0, limit / level) ** 2)
    return sigma, q, np.where(limit > b, c, 0.0)


def thresholds(case, steps=48):
    """Return the cone solution and a bracket on the cone value, before closing rows.

    At a jump of the derivative the left and right role vectors can differ.
    Interpolate them to attain the required scalar precision D. 'trace' gives
    lower/upper bounds on the *relaxation*, not necessarily on feasible trials.
    """
    if case.extra is None or not isinstance(steps, int) or steps < 1:
        raise ValueError("Provide meter-specific increments and positive steps.")
    p, b, d, g = 1 / case.price, case.base, case.extra, case.g
    lo, hi = 0.5 * min(b * p), 2 * max((b + d) * p)
    left, right = np.zeros(case.k), np.ones(case.k)
    lower, upper, trace = 0.0, np.inf, []
    for _ in range(steps):
        rho = np.sqrt(lo) * np.sqrt(hi)
        sigma, q, c = _at(case, rho)
        M = np.maximum(p, rho / q).sum()
        target = (M / rho) / (1 + np.sqrt(1 + g * M / rho))
        if (c / q).sum() <= target:
            lo, left = rho, c
        else:
            hi, right = rho, c

        # Repair the dual mixture for the bound. The primal trial below
        # uses only the roles and readout directions, never a revealed label.
        theta = np.clip((q - b) / d, 0, 1)
        theta *= min(1.0, case.count / max(theta.sum(), 1e-30))
        q = b + d * theta
        M = np.maximum(p, rho / q).sum()
        lower = max(lower, rho * ((1 + np.sqrt(1 + g * M / rho)) / M) ** 2)
        slope = ((right - left) / q).sum()
        if slope > 0:
            f = np.clip((target - (left / q).sum()) / slope, 0, 1)
            c = (1 - f) * left + f * right
        c = np.where(c < 1e-13, 0, np.where(c > 1 - 1e-13, 1, c))
        D, H = (c / q).sum(), p @ (1 - c)
        if D > 0 and H > 0:
            upper = min(upper, (g + case.support(c / q**2) / D**2) / H)
        trace.append((lower, upper))
        if hi / lo - 1 < 8 * np.finfo(float).eps:
            break
    if not (D > 0 and H > 0):
        raise ArithmeticError("Probe or measurement capacity vanished. Increase steps.")
    # At a kink interpolate the price-tied roles, then read the shock
    # cutoff back from the recovered powers (the sweep level can jump).
    if case.count:
        cut = np.sort(d * c / q**2)[-case.count]
        sigma = 1 / np.sqrt(cut) if cut > 0 else np.inf
    return dict(
        rho=rho,
        sigma=sigma,
        theta=theta,
        q=q,
        c=c,
        D=D,
        H=H,
        trace=np.asarray(trace),
        cone_lower=lower,
        cone_upper=upper,
    )


def direct_two(case, info=None):
    """Greedy two-trial construction, even when the transverse polygon is open.

    No SDP, sign enumeration or physical optimum needed. The measured loss
    bound uses feasible W and a dual lower bound, including at finite precision.
    The analytic rate uses the exact cone optimum, as checked in audit/rates.
    """
    if info is None:
        info = thresholds(case)
    c, q = info["c"], info["q"]
    y = np.sqrt(c * (1 - c)) / q
    residual = 0.0
    for i in np.argsort(-y, kind="stable"):
        if residual > 0:
            y[i] *= -1
        residual += y[i]
    W = np.column_stack((c / q, y))
    plan = _finish(W, case.price, "two from cone", info["cone_lower"])
    return plan, residual / (info["D"] * np.sqrt(info["H"]))


def _boundary(case, info, full):
    """Interpolate normalized moments from any feasible W to an open cone optimum."""
    s = full.W.sum(axis=0)
    W = full.W / np.linalg.norm(s)
    x0 = W @ W.sum(axis=0)
    y0 = np.linalg.norm(W - np.outer(x0, W.sum(axis=0)), axis=1)
    c, q, D = (info[k] for k in ("c", "q", "D"))
    x1, y1 = c / (D * q), np.sqrt(c * (1 - c)) / (D * q)
    j = y1.argmax()
    lo, hi = 0.0, 1.0
    for _ in range(56):
        a = (lo + hi) / 2
        # Mix x and z, evaluating z - x^2 without cancellation.
        y = np.sqrt((1 - a) * y0**2 + a * y1**2 + a * (1 - a) * (x0 - x1) ** 2)
        if 2 * y[j] > y.sum():
            hi = a
        else:
            lo = a
    y[j] *= -1
    return _finish(np.c_[(1 - a) * x0 + a * x1, y], case.price, "SDP boundary", full.lower)


def design(case, *, target=1e-7):
    """Return a physical Plan, the role thresholds and a checked relative gap."""
    info = thresholds(case)
    c, q, lower = info["c"], info["q"], info["cone_lower"]
    lengths = np.sqrt(c * (1 - c)) / q
    y = _transverse(lengths)
    info.update(closed=y is not None, sdp_status="unused", sdp_iterations=0)
    plan = None
    if y is not None:
        # Backtracking a polygon can leave roundoff on zero-length edges.
        # A nominally zero readout must stay zero when signs are folded.
        y[lengths == 0] = 0
        plan = _finish(np.column_stack((c / q, y)), case.price, "thresholds", lower)
    if plan is None or case.risk(plan.W) > lower * (1 + target):
        from conic import recover

        full = recover(case.base, case.price, case.g, True, case=case, details=info)
        if not info["closed"] and full.W.shape[1] > 2:
            two = _boundary(case, info, full)
            if case.risk(two.W) <= max(lower, full.lower) * (1 + target):
                full = two
        if plan is None or case.risk(full.W) < case.risk(plan.W):
            plan = full
        plan = plan._replace(lower=max(lower, full.lower))
    gap = case.risk(plan.W) / plan.lower - 1
    if not -1e-7 <= gap <= target:
        raise ArithmeticError(f"Unresolved physical gap {gap:.4g}")
    info.update(risk=case.risk(plan.W), gap=gap)
    return plan, info


def two_trials(plan, case):
    """Balance short transverse lists exactly. For >12 terms retain greedy signs.

    A small signed residual need not vanish. Reproject against the new sum,
    evaluate the actual risk, and never discard a better greedy construction.
    """
    from strategies import fold

    first = fold(plan, case.price)
    if plan.W.shape[1] <= 2:
        return first
    s = plan.W.sum(axis=0)
    e = s / np.linalg.norm(s)
    x = plan.W @ e
    y = np.linalg.norm(plan.W - np.outer(x, e), axis=1)
    active = np.flatnonzero(y > 1e-12 * np.linalg.norm(plan.W))
    if not 1 <= active.size <= 12:
        return first
    # Reversing all signs has no effect, so the first sign is positive.
    sign = np.ones((2 ** (active.size - 1), active.size))
    for j in range(1, active.size):
        sign[:, j] = 1 - 2 * ((np.arange(len(sign)) >> (j - 1)) & 1)
    y[active] *= sign[np.argmin(abs(sign @ y[active]))]
    second = _finish(np.c_[x, y], case.price, "balanced signs", plan.lower)
    return min(first, second, key=lambda p: case.risk(p.W))


if __name__ == "__main__":
    from allocation import Experiment
    from many import instance
    from single import half, single

    ten = Experiment([2, 2, 1, 1], np.ones(4), 1, np.full(4, 8.0), 2)
    for case in (ten, instance(32, 8, 96020, "shuffled")):
        joint, a = design(case)
        two, delta = direct_two(case, a)
        one, stats = single(case)
        polished = two_trials(joint, case)
        print(f"\n{case.k} inside meters. rho = {a['rho']:.8f}, sigma = {a['sigma']:.8f}")
        print("plan               trials   mean variance   worst variance")
        for label, plan in [
            ("fixed half", half(case)),
            ("single", one),
            ("greedy signs", two),
            ("balanced signs", polished),
            ("joint", joint),
        ]:
            print(
                f"{label:18s} {plan.W.shape[1]:4d}  {case.risk(plan.W, True):15.10f}"
                f"  {case.risk(plan.W):15.10f}"
            )
        print(
            f"single gap {stats['gap']:.2g}, joint gap {a['gap']:.2g}, greedy residual {delta:.6g}"
        )
        print("meter    c   theta    Delta*z")
        for i, (c, theta, w) in enumerate(zip(a["c"], a["theta"], joint.W)):
            print(f"{i + 1:3d}    {c:.3f} {theta:.3f}   {case.extra[i] * (w @ w):.9f}")
