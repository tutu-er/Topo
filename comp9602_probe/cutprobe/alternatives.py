"""Small conic design checks, controller groups and nonenumerative decoders.

Inputs to centered() are normalized commands, one vector per row.
The power baseline and units match report (1). All functions are local
to the course report. They do not change the original replay or simulator.
"""

import numpy as np


def _cones(P, u, linear, budget, constraints):
    """Require z <= linear - u^2/P, using the closed perspective at P=0."""
    import cvxpy as cp

    z = cp.Variable()
    d = linear - z
    constraints += [budget <= 1, cp.SOC(P + d, cp.vstack([2 * u, P - d]), axis=0)]
    return cp.Problem(cp.Maximize(z), constraints)


def _solution(model):
    import cvxpy as cp

    model.solve(solver="CLARABEL", tol_gap_abs=1e-9, tol_feas=1e-9, tol_gap_rel=1e-9)
    if model.status != cp.OPTIMAL:
        raise ArithmeticError(model.status)
    return float(model.value)


def cut_program(menu, caps=None):
    """One cone per unordered cut, optional bounds on x=(p,2w). Small menus only."""
    import cvxpy as cp

    n, k = menu.n, len(menu.solos)
    # Bit zero fixed to one, excluding the full set.
    count = 2 ** (n - 1) - 1
    # Bound the size of this diagnostic's two dense arrays, not the model size.
    if count * (n + menu.size) > 10_000_000:
        raise ValueError(
            "Large menu: generate cuts lazily instead of materializing every subset"
        )
    mask = np.arange(1, 2**n - 1, 2, dtype=np.int64)
    sides = (mask[:, None] >> np.arange(n)) & 1
    M = np.zeros((len(mask), menu.size))
    M[:, :k] = sides[:, menu.solos]
    for j, (a, b) in enumerate(menu.edges, k):
        M[:, j] = (sides[:, a] ^ sides[:, b]) / 2
    x = cp.Variable(menu.size, nonneg=True)
    bounds = []
    if caps is not None:
        limits = np.asarray(caps, dtype=float)
        if (
            limits.shape != (menu.size,)
            or not np.isfinite(limits).all()
            or min(limits) < 0
        ):
            raise ValueError("Use one finite nonnegative spending limit per action")
        bounds.append(x <= limits)
    # With no solo option this reduces to a finite LP.
    if not k:
        q = cp.Problem(cp.Maximize(cp.min(M @ x)), bounds + [cp.sum(x) <= 1])
        return q, x, mask, None
    u = M[:, :k] @ x[:k]
    model = _cones(cp.sum(x[:k]), u, M @ x, cp.sum(x), bounds)
    return model, x, mask, model.constraints[-1]


def all_cuts(menu, caps=None):
    """Numerical optimum and proposed budget shares on a small graph."""
    model, x, _, _ = cut_program(menu, caps)
    return _solution(model), x.value


def _sizes(sizes):
    n = np.asarray(sizes)
    if (
        n.ndim != 1
        or not np.issubdtype(n.dtype, np.integer)
        or min(n, default=0) < 1
        or sum(n) < 2
    ):
        raise ValueError("Use nonempty groups with at least two customers in total")
    return n.astype(float)


def grouped_plan(sizes):
    """Solve a partition of coordinators by a scalar bisection.

    Every member can act alone. Each group has an internal spanning
    cycle (one edge for two, none for one). No intergroup transfers.
    Returns guaranteed value, per-member solo costs, group transfer costs.
    The proof and upper bound appear in REVIEW.md.
    """
    n = _sizes(sizes)
    m = n.sum()
    if len(n) == 1:
        return 1 / m, np.zeros(1), np.ones(1)
    lo, hi = 0.0, 1.0
    for _ in range(60):
        q = (lo + hi) / 2
        x = np.maximum(1, q * n)
        if (x**2 / n).sum() > 2 * q * (x.sum() - 1):
            lo = q
        else:
            hi = q
    x = np.maximum(1, hi * n)
    X = x.sum()
    t = 1 / (m + 2 * hi)
    a = t * X * x / (n * (X - 1))
    b = t * (n - x) * (n * (X - 1) - x) / (n * (X - 1))
    return t, a, b


def controller_groups(sizes):
    """Disjoint controllers. All internal pairs and all solos are available.

    a[g] is the per-customer solo cost, b[g] the total transfer cost
    inside controller g. No labeled subsets, individual edges or
    signatures are built. Only singleton and whole-group cuts are needed.
    """
    import cvxpy as cp

    n = _sizes(sizes)
    a = cp.Variable(len(n), nonneg=True)
    b = cp.Variable(len(n), nonneg=True)
    P = n @ a
    constraints = [b[i] == 0 for i in range(len(n)) if n[i] == 1]
    mass, linear = a, a + cp.multiply(1 / n, b)
    if len(n) > 1:
        groups = cp.multiply(n, a)
        mass = cp.hstack([a, groups])
        linear = cp.hstack([linear, groups])
    val = _solution(_cones(P, mass, linear, P + cp.sum(b), constraints))
    return val, a.value, b.value


def uniform_profile(y):
    """Original clipped least squares for equal solos, one observation per slot.

    Input is one length-m vector y, only the m active normalized slots.
    Return a Boolean membership vector (flat = all False), or None on
    a tie within the replay tolerance. No candidate list or dense Gram.
    """
    y = np.asarray(y, dtype=float)
    if y.ndim != 1 or y.size < 2 or not np.isfinite(y).all():
        raise ValueError("Expected a finite normalized vector on at least two solos")
    m = y.size
    order = np.argsort(-y, kind="stable")
    v = (y[order] - y.mean()) / np.sqrt(m)
    k = np.arange(1, m, dtype=float)
    c = (k / m) * (1 - k / m)
    h = np.cumsum(v)[:-1]

    def score(dot, length):
        r = np.clip(dot / length, 1, 4)
        return 2 * r * dot - r * r * length

    gains = np.r_[0.0, score(h, c)]
    size = int(gains.argmax())
    best = gains[size]
    # The runner-up is a different size or swaps the two boundary readings.
    gains[size] = -np.inf
    second = gains.max()
    if size:
        alt = h[size - 1] - v[size - 1] + v[size]
        second = max(second, score(alt, c[size - 1]))
    if best - second <= 1.0e-11:
        return None
    subset = np.zeros(m, dtype=bool)
    subset[order[:size]] = True
    return subset


def centered(u):
    """Project out the common trunk without building a slot-by-slot projector."""
    u = np.asarray(u, dtype=float)
    g = u.sum(axis=1)
    gg = g @ g
    return u - np.outer(g, g @ u) / gg if gg > 0 else u.copy()


def cut_label(A, y):
    """One source-sink cut at unit line resistance. Return a minimizing mask.

    Empty and full are the same flat signal. On other exact ties a cut
    selects one minimizer. The small replay uses enumerated scores to
    count such ties explicitly rather than selecting either competitor.
    """
    import networkx as nx

    n = A.shape[1]
    c = -(A.T @ A)
    np.fill_diagonal(c, 0)
    if c.min() < -1e-11 or max(abs(A.sum(axis=1))) > 1e-10:
        raise ValueError("Expected centered profiles with Laplacian Gram matrix")
    source, sink = n, n + 1
    graph = nx.Graph()
    graph.add_nodes_from(range(n + 2))
    for i in range(n):
        for j in range(i):
            if c[i, j] > 0:
                graph.add_edge(i, j, capacity=float(c[i, j]))
    for i, h in enumerate(A.T @ y):
        if h:
            graph.add_edge(source if h > 0 else sink, i, capacity=2 * abs(float(h)))
    _, (side, _) = nx.minimum_cut(
        graph, source, sink, flow_func=nx.algorithms.flow.edmonds_karp
    )
    mask = sum(1 << i for i in side if i < n)
    return 0 if mask == (1 << n) - 1 else mask
