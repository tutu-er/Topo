"""All one-trial reader sets, including non-prefix sets. NumPy only.

This benchmark is separate from the continuous joint design. For a chosen set
of readers its worst-case precision is a scalar concave maximization. Bound
an interval with an affine majorant, then split the interval or fix a reader.
A work limit returns the outstanding lower bound, never a false optimum.
"""

from heapq import heappop, heappush

import numpy as np

from robust import _finish
from roles import fill


def fixed(case, mask):
    """One-trial minimax plan on a prescribed set. Return sqrt(dual price) too."""
    read = np.asarray(mask, bool)
    if read.shape != (case.k,) or not read.any() or read.all():
        raise ValueError("Need both readers and movers.")
    w, s = read.astype(float), 0.0
    if case.extra is not None:
        b, d = case.base[read], case.extra[read]
        if case.count >= read.sum():
            w[read] = 1 / (b + d)
        elif not case.count:
            w[read] = 1 / b
        else:
            level = fill(b, d, b + d, case.count)
            w[read] = 1 / np.clip(level * np.sqrt(d), b, b + d)
            s = 1 / level
    return _finish(w[:, None], case.price, "one trial", 0.0), s


def half(case):
    """A fixed rule. No search over angles, weights or the number of readers."""
    order = np.argsort(case.mean / case.price, kind="stable")
    read = order[: case.k // 2]
    w = np.zeros(case.k)
    w[read] = 1 if case.extra is None else 1 / np.sqrt(case.extra[read])
    return _finish(w[:, None], case.price, "half", 0.0)


def _endpoint(p, g, state, f, offset):
    """D = sum_read f - offset. Relax membership at this endpoint to [0,1]."""
    read = state > 0
    free = np.flatnonzero(state == 0)
    order = free[np.argsort(p[free] / f[free], kind="stable")]
    D = np.cumsum(f[order]) + f[read].sum() - offset
    H = p[state < 0].sum() + np.r_[np.cumsum(p[order[:0:-1]])[::-1], 0.0]
    ratios = p[order] / f[order]
    # Find the first segment where the derivative of (g + 1/D)/H turns positive.
    stops = np.flatnonzero((D > 0) & (H <= ratios * D * (1 + g * D)))
    if len(stops):
        j = stops[0]
        read[order[:j]] = True
        prev_D = D[j] - f[order[j]]
        prev_H = H[j] + p[order[j]]
        if prev_D > 0 and prev_H <= ratios[j] * prev_D * (1 + g * prev_D):
            rho, branch = prev_H / (prev_D * (1 + g * prev_D)), None
        else:
            rho, branch = ratios[j], order[j]
    else:
        if D[-1] <= 0:
            return np.inf, read, None
        read[order] = True
        rho, branch = H[-1] / (D[-1] * (1 + g * D[-1])), None
    # Any rho>0 is valid, even with an inaccurate derivative or sort.
    score = rho * f - p
    M = p.sum() + score[state > 0].sum() + np.maximum(0, score[free]).sum() - rho * offset
    M += 5e-14 * (p.sum() + rho * f.sum())
    return rho * ((1 + np.sqrt(1 + g * M / rho)) / M) ** 2, read, branch


def single(case, *, tol=1e-8, limit=20000):
    """Search all disjoint one-trial assignments. Report a numerical bracket."""
    p, b, d = 1 / case.price, case.base, case.extra
    if tol <= 0 or limit < 1:
        raise ValueError("Need tol>0 and a positive work limit.")
    if d is None:
        # For an anonymous list equal readout weights are minimax. At each
        # cardinality the cheapest movers maximize H.
        order = np.argsort(p, kind="stable")
        j = np.arange(1, case.k)
        H = np.cumsum(p[order][::-1])[::-1][1:]
        V = (case.g + np.cumsum(np.sort(b)[::-1])[:-1] / j**2) / H
        read = np.zeros(case.k, bool)
        read[order[: 1 + V.argmin()]] = True
        plan, _ = fixed(case, read)
        return plan._replace(lower=V.min()), dict(nodes=0, masks=len(j), gap=0.0, complete=True)

    count = case.count
    if count == case.k or count == 0:
        b, count = (b + d if count else b), 0
    root = np.sqrt(d)
    end = np.max(root / b) if count else 0.0
    cost, best, anchor, queue, seen = np.inf, None, 0.0, [], set()

    def offer(mask):
        nonlocal cost, best, anchor
        key = mask.tobytes()
        if key in seen or not mask.any() or mask.all():
            return
        seen.add(key)
        plan, s = fixed(case, mask)
        value = case.risk(plan.W)
        if value < cost:
            cost, best, anchor = value, plan, s

    offer(half(case).W[:, 0] != 0)
    heappush(queue, (0.0, 0, 0.0, end, np.zeros(case.k, np.int8)))
    nodes, done = 0, np.inf
    while queue and nodes < limit and queue[0][0] * (1 + tol) < cost:
        old, _, a, bnd, state = heappop(queue)
        nodes += 1
        if not np.any(state == 0):
            offer(state > 0)
            continue
        mid = (a + bnd) / 2
        at = anchor if a <= anchor <= bnd and abs(mid - anchor) <= (bnd - a) * 0.35 else mid
        # f_i(y)=min_{0<=v<=1} 1/(b_i+d_i*v)+y*v.  A chosen v
        # upper bounds f_i over the whole interval y in [a^2,bnd^2].
        v = np.clip((root / at - b) / d, 0, 1) if at else np.zeros(case.k)
        inv = 1 / (b + d * v)
        lower, read, branch = min(
            (_endpoint(p, case.g, state, inv + s**2 * v, count * s**2) for s in (a, bnd)),
            key=lambda item: item[0],
        )
        lower = max(lower, old)
        if lower >= cost:
            continue
        offer(read)
        if branch is not None:
            read[branch] = True
            offer(read)
        if lower * (1 + tol) >= cost:
            done = min(done, lower)
            continue
        if bnd - a > end / (8 * case.k) or branch is None:
            if not a < mid < bnd:
                raise ArithmeticError("Numerical interval exhausted.")
            heappush(queue, (lower, nodes * 2, a, mid, state))
            heappush(queue, (lower, nodes * 2 + 1, mid, bnd, state))
        else:
            for choice in (-1, 1):
                child = state.copy()
                child[branch] = choice
                heappush(queue, (lower, nodes * 2 + int(choice > 0), a, bnd, child))
    lower = min(cost, done, queue[0][0] if queue else np.inf)
    gap = cost / lower - 1
    return best._replace(lower=lower), dict(
        nodes=nodes, masks=len(seen), gap=float(gap), complete=bool(gap <= tol)
    )


if __name__ == "__main__":
    from many import instance

    c = instance(32, 8, 96020, "shuffled")
    plan, info = single(c)
    print("readers", 1 + np.flatnonzero(plan.W[:, 0]))
    print(plan.lower, c.risk(plan.W), info)
