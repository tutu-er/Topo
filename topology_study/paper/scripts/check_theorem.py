"""Numerical check of the residual-separation theorem (Appendix A) on random small least-squares problems.

Checks, with exact bounded fits (every active set enumerated): the identity (a) for general, nested (F inside T0) and
redundant (T0 inside F) rivals; the bounds (a) and (b); 0 <= b_0 <= ||P_0 eps||^2 for true coefficients inside the box;
and that b_0 > 0 occurs, i.e. the unconstrained fit of the true tree can leave the box although the truth is inside it.
"""
import itertools

import numpy as np


def bounded(X, y, top):
    """min ||y - X t||^2 over 0 <= t <= top, by enumeration of the active sets."""
    k, best = X.shape[1], np.inf
    for s in itertools.product((0, 1, 2), repeat=k):          # 0: at 0, 1: free, 2: at top
        s = np.array(s)
        t = np.where(s == 2, top, 0.)
        if (s == 1).any():
            t[s == 1] = np.linalg.lstsq(X[:, s == 1], y-X @ t, rcond=None)[0]
        if (t >= -1e-12).all() and (t <= top+1e-12).all():
            best = min(best, float(((y-X @ t)**2).sum()))
    return best


def proj(X):
    return X @ np.linalg.pinv(X)


rng = np.random.default_rng(1)
worst, n, outside, near, slack = 0., 0, 0, 0, 0.
for trial in range(1500):
    N, c, a, b = 14, 2, int(rng.integers(0, 3)), int(rng.integers(0, 3))
    C, A, B = (rng.normal(size=(N, k)) for k in (c, a, b))
    X0, XF, top = np.hstack([C, A]), np.hstack([C, B]), 1.
    th = rng.uniform(0, 1, c+a)*(rng.random(c+a) > .3)        # true coefficients inside the box, some at its edge
    mu, eps = X0 @ th, .4*rng.normal(size=N)
    y = mu+eps
    P0, PF, PC = proj(X0), proj(XF), proj(C)
    r0, rF = bounded(X0, y, top), bounded(XF, y, top)
    b0, bF = r0-((y-P0 @ y)**2).sum(), rF-((y-PF @ y)**2).sum()
    q = mu-PF @ mu
    d = np.linalg.norm(q)
    xi = q @ eps/d if d > 1e-9 else 0.
    gain, lose = ((PF-PC) @ eps) @ ((PF-PC) @ eps), ((P0-PC) @ eps) @ ((P0-PC) @ eps)
    worst = max(worst, abs(rF-r0-(d*d+2*d*xi+lose-gain+bF-b0)))
    assert rF-r0 >= d*d-2*d*abs(xi)-gain-b0-1e-9
    assert -1e-9 <= b0 <= (P0 @ eps) @ (P0 @ eps)+1e-9
    outside += b0 > 1e-6
    if a == 0:                                                # F holds every line of T0
        assert -1e-9 <= r0-rF <= gain+b0+1e-9
        slack = max(slack, abs(r0-rF-gain-b0+bF))
    n += 1
print(f"{n} problems: identity (a) within {worst:.1e}; (b) with b_F within {slack:.1e}; "
      f"b_0 > 0 with a feasible truth in {outside}")
