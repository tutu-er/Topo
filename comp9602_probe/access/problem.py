"""Reporting constraints and an exact observability test for the remote menu."""
from dataclasses import dataclass
from itertools import combinations

import numpy as np

from joint.panel import Graph, Panel, _table, bucket, explicit
from multi.algebra import family, menu, require
from multi.orbits import colours, pair_key


def aliases(groups, actions):
    """Group equal transfer codes and pulse codes modulo one trunk shift.

    The first pulse reading anchors all pulse coordinates. With no pulse
    there is no common shift. This requires the floor/endpoint condition.
    """
    actions = tuple(actions)
    classes = {}
    for s in groups:
        row, anchor = [], None
        for action in actions:
            for bit in action.code(s):
                if action.single:
                    if anchor is None:
                        anchor = bit
                    bit -= anchor
                row.append(bit)
        classes.setdefault(tuple(row), []).append(int(s))
    return [v for v in classes.values() if len(v) > 1]


@dataclass(frozen=True)
class Design:
    panel: Panel
    resources: np.ndarray   # signed integer rows R, Rw <= 0
    groups: tuple
    edge: np.ndarray       # compressed index for each original pair
    flip: np.ndarray       # whether its directed margins interchange
    limited: tuple

    def margins(self, values):
        """Expand the ordered forward and reverse thresholds without averaging."""
        src = np.asarray(values)
        n = self.panel.graph.p
        return np.r_[src[self.edge+n*self.flip], src[self.edge+n*(1-self.flip)]]


def design(d, lead, active, b=80, k=1, limited=(), cap=None, compress=True):
    """b in tenths of CNY, k in slots/trial, cap in restricted slots per 48.

    Preserve the actuator, proposal AND restricted-reader categories.
    Symmetry is optional. The LP additionally accepts an explicit Panel.
    """
    active, limited = tuple(sorted(set(active))), tuple(sorted(set(limited)))
    require(0 < b and 0 < k and all(0 <= t < d for t in limited), "Resource domain")
    require(3 <= d <= 20 and 0 <= lead < 1 << d and 2 <= lead.bit_count() < d,
            "Expected a nonempty proper proposed group")
    require((not limited and cap is None) or (limited and cap is not None and cap >= 0),
            "Supply both restricted readers and their allowance")
    groups = tuple(family(d, lead))
    actions = tuple(menu(d, active))
    if cap == 0:
        actions = tuple(a for a in actions if not set(a.read).intersection(limited))
    pairs = np.array(list(combinations(range(len(groups)), 2)))
    if not compress:
        p = explicit(groups, actions)
        edge = np.arange(len(pairs))
        flip = np.zeros_like(edge)
    else:
        cs = tuple(c+4*(j in limited) for j, c in enumerate(colours(d, lead, active)))
        blocks = [sum(1 << j for j, c in enumerate(cs) if c == t) for t in sorted(set(cs))]
        _, row = bucket(tuple((b & s).bit_count() for b in blocks) for s in groups)
        masks = np.asarray(groups)[pairs]
        keys, signs = zip(*(pair_key(int(s), int(t), blocks) for s, t in masks))
        reps, edge = bucket(keys)
        i, j = row[pairs[reps]].T
        graph = Graph(np.bincount(row), i, j, np.bincount(edge))
        p = _table(graph, masks[reps], actions, cs)
        flip = (np.asarray(signs) != np.asarray(signs)[reps][edge]).astype(int)
    rows = [p.price-b, p.meters-k]
    if limited and cap:
        count = np.array([len(set(a.read).intersection(limited)) for a in p.actions])
        idx = np.unique(p.cols, return_index=True)[1]
        require(np.array_equal(count[idx][p.cols], count), "Read access mixes incompatible actions")
        rows.append(48*count[idx]-cap)
    mat = np.array(rows, dtype=np.int64)
    require(np.array_equal(mat, rows) and np.all(mat[:, 0] < 0) and
            np.max(abs(mat)) < 1 << 20, "Use small integral resource units")
    return Design(p, mat, groups, edge, flip, limited)


def check_expansion(problem):
    """Check every coefficient using a separate uncompressed path implementation."""
    from multi.algebra import construct

    p, idx = problem.panel, problem.edge
    full = construct(problem.groups, p.actions)
    i, j, copies = p.graph.arcs()
    h, n = p.graph.H, p.graph.p
    species = i[idx+n*problem.flip]
    identity = np.full(h, -1, dtype=int)
    for (u, v), l, r in zip(full.pairs, species, j[idx+n*problem.flip]):
        require(identity[u] in (-1, l) and identity[v] in (-1, r), "Pair orientation")
        identity[u], identity[v] = l, r
    np.testing.assert_array_equal(np.bincount(identity), p.graph.size)
    directed = problem.margins(np.arange(2*n))
    arcs = np.r_[full.pairs[:, 0], full.pairs[:, 1]]
    for u in range(h):
        actual = np.bincount(directed[arcs == u], minlength=2*n)
        # A self-symmetric edge has two equivalent directions. Symmetrize
        # its two margins on expansion as required by the class permutation.
        for e in range(n):
            if p.graph.left[e] == p.graph.right[e]:
                require(actual[e]+actual[e+n] == 2*copies[e]*(p.graph.left[e] == identity[u]),
                        "Within-class degree")
            else:
                require(actual[e] == copies[e]*(i[e] == identity[u]) and
                        actual[e+n] == copies[e+n]*(j[e] == identity[u]), "Wrong incidence")
    for a in range(p.m):
        raw = np.flatnonzero(p.cols == a)
        np.testing.assert_array_equal(full.A[:, raw].sum(axis=1), p.sa[idx, a])
        np.testing.assert_array_equal(full.B[:, raw].sum(axis=1),
                                      (1-2*problem.flip)*p.sb[idx, a])
        require(np.all(full.C[raw] == p.sc[a]), "Trunk mismatch")
    return full
