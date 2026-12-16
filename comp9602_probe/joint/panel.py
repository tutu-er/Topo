"""Exactly compress a feeder comparison by label-preserving permutations.

An edge in this module is a comparison of hypotheses, never a feeder line.
Each row represents 'count' unordered pairs. Its coefficients are summed
over the original actions in each column. Only those actions are averaged.
"""
from dataclasses import dataclass, replace
from itertools import combinations, product
from math import comb

import numpy as np

from multi.algebra import Game, construct, family, menu, require
from multi.orbits import action_key, colours, pair_key


@dataclass(frozen=True)
class Graph:
    size: np.ndarray       # number of hypotheses per vertex class
    left: np.ndarray
    right: np.ndarray
    count: np.ndarray      # unordered pairs per edge class

    @property
    def n(self):
        return len(self.size)

    @property
    def H(self):
        return int(self.size.sum())

    @property
    def p(self):
        return len(self.count)

    def arcs(self):
        # A within-class edge contributes twice to the same risk sum.
        i = np.r_[self.left, self.right]
        j = np.r_[self.right, self.left]
        copies = np.tile(self.count, 2)/self.size[i]
        return i, j, copies

    def subset(self, ids):
        return Graph(self.size, self.left[ids], self.right[ids], self.count[ids])

    def check(self, complete=True):
        require(min(self.size) > 0 and self.H > 1 and min(self.count) > 0, "Empty class")
        i, j, m = self.arcs()
        require(min(i) >= 0 and max(i) < self.n and len(i) == len(j) == len(m) == 2*self.p, "Arcs")
        require(min(np.bincount(i, m, self.n)) >= 1., "Isolated hypothesis")
        require(np.all((m*(1+(i == j).astype(int))) % 1 == 0), "Nonintegral incidence")
        if complete:
            require(sum(map(int, self.count)) == comb(self.H, 2), "Number of pairs")
            require(np.all(np.bincount(i, m, self.n) == self.H-1), "Wrong degree")
            num = np.zeros((self.n, self.n), np.int64)
            np.add.at(num, (self.left, self.right), self.count)
            require(np.array_equal(num+num.T, np.outer(self.size, self.size)-np.diag(self.size)),
                    "Missing pairs across classes")
        return self


def bucket(keys):
    mapping, first, index = {}, [], []
    for j, key in enumerate(keys):
        if key not in mapping:
            mapping[key] = len(first)
            first.append(j)
        index.append(mapping[key])
    return np.array(first), np.array(index)


@dataclass(frozen=True)
class Panel:
    graph: Graph
    actions: tuple        # actual screened action menu
    cols: np.ndarray      # class for each original action
    mult: np.ndarray      # number of original actions in each class
    edge_masks: np.ndarray
    price: np.ndarray     # per trial in tenths of CNY
    meters: np.ndarray
    sa: np.ndarray        # three times sums over action classes
    sb: np.ndarray
    sc: np.ndarray
    A: np.ndarray
    B: np.ndarray
    C: np.ndarray

    feasible = Game.feasible

    @property
    def m(self):
        return len(self.price)

    def project(self, w):
        """Return F(w), a supporting row for every F, and the minimizing shift."""
        c = self.C @ w
        b = self.B @ w
        shift = np.clip(-b/c, -1., 1.) if c > 0 else np.zeros_like(b)
        rows = self.A + shift[:, None]*(2*self.B + shift[:, None]*self.C)
        return np.maximum(rows @ w, 0.), rows, shift

    def take(self, ids):
        ids = np.asarray(ids, dtype=int)
        return replace(self, graph=self.graph.subset(ids).check(False),
                       edge_masks=self.edge_masks[ids], sa=self.sa[ids], sb=self.sb[ids],
                       A=self.A[ids], B=self.B[ids])

    def expand(self, w):
        return (w/self.mult)[self.cols]

    def aggregate(self, w):
        return np.bincount(self.cols, w, self.m)


def _table(graph, masks, actions, colour=None):
    """Vectorized integer contrasts, including all signs of transfer comparisons."""
    graph.check()
    actions = tuple(actions)
    if colour is None:
        reps = cols = np.arange(len(actions))
    else:
        reps, cols = bucket(action_key(a, colour) for a in actions)
    mult = np.bincount(cols)
    price = np.array([a.price for a in actions], np.int64)
    m = np.array([len(a.read) for a in actions], np.int64)
    pulse = np.array([a.single for a in actions], np.int64)
    scale = 6//(1+m)
    require(np.all(price[reps][cols] == price) and np.all(m[reps][cols] == m), "Class cost")
    sc = scale[reps]*m[reps]*pulse[reps]
    codes = np.array([(a.up, a.down, *a.read, *([-1]*(2-len(a.read)))) for a in actions])
    def bit(x):
        return np.where(x >= 0, 1 << np.maximum(x, 0), 0)
    u, v, j, k = (bit(x) for x in codes.T)
    def flags(s):
        stem = ((s & u) != 0).astype(np.int16)-((s & v) != 0)
        return stem*((s & j) != 0), stem*((s & k) != 0)
    masks = np.asarray(masks, np.int64)
    sa = np.zeros((graph.p, len(reps)), np.int64)
    sb = np.zeros_like(sa)
    for start in range(0, graph.p, 64):
        ids = slice(start, start+64)
        x, y = flags(masks[ids, 0:1])
        r, t = flags(masks[ids, 1:2])
        x, y = x-r, y-t
        a = 6*(x*x+y*y)-scale*(x+y)**2
        b = pulse*scale*(x+y)
        if colour is None:
            sa[ids], sb[ids] = a, b
        else:
            for pos in range(len(a)):
                sa[start+pos] = np.bincount(cols, a[pos], len(reps))
                sb[start+pos] = np.bincount(cols, b[pos], len(reps))
    require(np.all(np.abs(sb) <= sc*mult) and np.all(sa >= 0), "Invalid projected coefficients")
    return Panel(graph, actions, cols, mult, masks, price[reps], m[reps], sa, sb, sc,
                 sa/(3*mult), sb/(3*mult), sc/3.)


def local(d, proposal, active, compressed=True):
    """Flat, initial proposal, and all one-lateral edits (all pairs at d=3)."""
    groups = family(d, proposal)
    actions = tuple(menu(d, active))
    if not compressed:
        return explicit(groups, actions)
    cs = colours(d, proposal, active)
    blocks = [sum(1 << j for j, c in enumerate(cs) if c == t) for t in range(4)]
    _, row = bucket(tuple((b & s).bit_count() for b in blocks) for s in groups)
    pairs = np.array(list(combinations(range(len(groups)), 2)))
    masks = np.asarray(groups)[pairs]
    reps, edge = bucket(pair_key(s, t, blocks)[0] for s, t in masks.tolist())
    i, j = row[pairs[reps]].T
    return _table(Graph(np.bincount(row), i, j, np.bincount(edge)), masks[reps], actions, cs)


def explicit(groups, actions):
    """Retain every action and pair. Also used to evaluate finite plans."""
    h = len(groups)
    i, j = np.triu_indices(h, 1)
    graph = Graph(np.ones(h, np.int64), i, j, np.ones(len(i), np.int64))
    return _table(graph, np.asarray(groups)[np.column_stack((i, j))], actions)


def full(d, active):
    """All valid memberships, without building the 8,333,403 x 4,423 array.

    Two colours (eligible or not) suffice. A tree class specifies its
    size in each colour. An unordered pair is determined up to permutations
    by both classes and the two intersection sizes.
    """
    require(3 <= d <= 20, "This routine uses the small feeder menu")
    colour = tuple(int(i in active) for i in range(d))
    blocks = [tuple(i for i, c in enumerate(colour) if c == v) for v in (0, 1)]
    n = list(map(len, blocks))
    nodes = [x for x in product(*(range(r+1) for r in n)) if sum(x) == 0 or 2 <= sum(x) < d]
    size = [comb(n[0], a)*comb(n[1], b) for a, b in nodes]
    masks, edges = [], []
    for i, a in enumerate(nodes):
        for j in range(i, len(nodes)):
            b = nodes[j]
            choices = [range(max(0, l+r-m), min(l, r)+1) for l, r, m in zip(a, b, n)]
            for inter in product(*choices):
                if i == j and inter == a:
                    continue
                times, s, t = size[i], 0, 0
                for ids, l, r, h in zip(blocks, a, b, inter):
                    times *= comb(l, h)*comb(len(ids)-l, r-h)
                    s += sum(1 << z for z in ids[:l])
                    t += sum(1 << z for z in ids[:h]+ids[l:l+r-h])
                require(i < j or times % 2 == 0, "Swap multiplicity")
                edges.append((i, j, times//(1+(i == j))))
                masks.append((s, t))
    graph = Graph(np.array(size), *np.asarray(edges, np.int64).T)
    return _table(graph, masks, menu(d, active), colour)


def independent_check(p, d, lead, active):
    """Compare every expanded orbit coefficient against the original path code."""
    g = construct(family(d, lead), menu(d, active))
    require(p.actions == g.actions, "Action order")
    masks = np.array(g.groups)[g.pairs]
    if p.graph.n == p.graph.H and p.m == len(g.actions):
        require(np.array_equal(g.A, p.sa) and np.array_equal(g.B, p.sb), "Direct path matrices")
        return
    cs = colours(d, lead, active)
    blocks = [sum(1 << j for j, c in enumerate(cs) if c == t) for t in range(4)]
    _, idx = bucket(pair_key(s, t, blocks)[0] for s, t in masks.tolist())
    for j in range(p.m):
        ids = np.flatnonzero(p.cols == j)
        require(np.all(g.A[:, ids].sum(1) == p.sa[idx, j]), "Orbit distance")
        require(np.all(np.abs(g.B[:, ids].sum(1)) == np.abs(p.sb[idx, j])), "Trunk coefficient")
        require(np.all(g.C[ids] == p.sc[j]), "Trunk weight")
    for pos, row in enumerate(idx):
        ids = np.flatnonzero(p.cols == 0)
        require(len(ids) == 1, "Idle action")
        multipliers = np.bincount(p.cols, weights=g.B[pos], minlength=p.m)
        require(np.array_equal(multipliers, p.sb[row]) or np.array_equal(multipliers, -p.sb[row]),
                "Inconsistent direction of a pair")
