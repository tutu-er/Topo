"""Root-preserving maximum agreement subtree (MAST) distance between two rooted meter topologies.

The MAST of two leaf-labelled rooted trees is an established tree comparison (M. Steel and T. Warnow, "Kaikoura tree
theorems: computing the maximum agreement subtree", Information Processing Letters 48(2):77-82, 1993; M. Farach and
M. Thorup, "Sparse dynamic programming for evolutionary-tree comparison", SIAM J. Computing 26(1):210-230, 1997). Here
it is applied to distribution-network topologies, with an auxiliary leaf that keeps the physical root (2026-12-03, the
user's specification).

A topology is a laminar family T of downstream meter sets over the meters V = {0, ..., n-1}. Every meter is a leaf and V
is the root (`sets.basis`), so the singletons and the root belong to every topology here. The restriction to S is
    T|_S = {C & S : C in T, C & S nonempty}  (duplicates merged),
and the meter deletion distance is
    D(T1, T2) = min |M| such that T1|_(V - M) = T2|_(V - M) = n - max |S| such that T1|_S = T2|_S.
Root preserving: each family gets the auxiliary leaf s0 = n and the root V + {s0}; the meters weigh 1 and s0 weighs n+1,
so every optimum keeps s0, and D = 2n + 1 - F(r1, r2) with F the dynamic programme below. Without s0, a meter set held
by one line in T1 and by no line in T2 could agree once restricted to that line alone; with s0 the line's cluster
stays distinct from the root and the difference counts.

Dynamic programme (Steel and Warnow's recurrence for rooted trees of any degree): F(u, v) is the largest retained weight
of an agreement subtree of the subtrees at u and v. Two leaves: w_i if both are meter i, 0 otherwise. Otherwise
    F(u, v) = max{ max_{a in ch(u)} F(a, v), max_{b in ch(v)} F(u, b), G(u, v) },
G(u, v) the maximum-weight bipartite matching of ch(u) and ch(v) with weights F(a, b), solved exactly
(scipy.optimize.linear_sum_assignment). Children hold disjoint meter sets, so matched pairs add without double counting.
No greedy or overlap-based pairing of lines is used.
"""
from __future__ import annotations

from itertools import combinations

import numpy as np
from scipy.optimize import linear_sum_assignment


def clusters(tree, n):
    """The topology's downstream sets over the n meters: each line C & V (labels outside V, such as the unmetered load
    n, dropped), sets of fewer than 2 meters dropped (they are leaves), V itself dropped (the root, which every
    topology has once non-meter labels are gone), duplicates merged. Raises ValueError if the result is not laminar."""
    V = frozenset(range(n))
    out = set()
    for C in tree:
        S = frozenset(i for i in C if 0 <= i < n)
        if len(S) >= 2 and S != V:
            out.add(S)
    family = sorted(out, key=len)
    for a, b in combinations(family, 2):
        if a & b and not (a <= b or b <= a):
            raise ValueError("not laminar: two downstream sets cross")
    return family


def _tree(family, n):
    """Nodes (frozensets; the meters' leaves, the auxiliary leaf {n}, the downstream sets, the root V + {n}), each
    node's children, in an order where every node comes after its children."""
    s0 = n
    root = frozenset(range(n)) | {s0}
    nodes = [frozenset([i]) for i in range(n)] + [frozenset([s0])] + list(family) + [root]
    inner = sorted([*family, root], key=len)
    children = {u: [] for u in nodes}
    for u in nodes:
        if u == root:
            continue
        parent = next(C for C in inner if u < C)
        children[parent].append(u)
    order = sorted(nodes, key=lambda u: (len(u), sorted(u)))
    return order, children, root


def agreement(t1, t2, n):
    """The root-preserving MAST of two topologies over n meters. Returns (distance, deleted meters, kept meters): the
    least number of meters to delete from both so that their restrictions agree, one optimal deletion set, and the
    meters kept (an optimal deletion set need not be unique)."""
    if n == 0:
        return 0, frozenset(), frozenset()
    s0 = n
    w = lambda i: n+1 if i == s0 else 1
    order1, ch1, r1 = _tree(clusters(t1, n), n)
    order2, ch2, r2 = _tree(clusters(t2, n), n)
    F, how = {}, {}
    for u in order1:
        for v in order2:
            common = u & v
            if not common:
                F[u, v], how[u, v] = 0, None
                continue
            if len(u) == 1 and len(v) == 1:          # two leaves with the same label
                (i,) = u
                F[u, v], how[u, v] = w(i), ("leaf", i)
                continue
            best, choice = 0, None
            for a in ch1[u]:
                if F[a, v] > best:
                    best, choice = F[a, v], ("down1", a)
            for b in ch2[v]:
                if F[u, b] > best:
                    best, choice = F[u, b], ("down2", b)
            if ch1[u] and ch2[v]:
                A, B = ch1[u], ch2[v]
                W = np.array([[F[a, b] for b in B] for a in A], dtype=float)
                if W.any():
                    rows, cols = linear_sum_assignment(W, maximize=True)
                    g = int(round(W[rows, cols].sum()))
                    if g > best:
                        best, choice = g, ("match", [(A[r], B[c]) for r, c in zip(rows, cols) if W[r, c] > 0])
            F[u, v], how[u, v] = best, choice

    def kept(u, v):
        choice = how[u, v]
        if choice is None:
            return set()
        if choice[0] == "leaf":
            return {choice[1]}
        if choice[0] == "down1":
            return kept(choice[1], v)
        if choice[0] == "down2":
            return kept(u, choice[1])
        out = set()
        for a, b in choice[1]:
            out |= kept(a, b)
        return out

    S = kept(r1, r2) - {s0}
    distance = 2*n+1-F[r1, r2]
    deleted = frozenset(range(n))-frozenset(S)
    assert len(deleted) == distance, "the deletion set must match the distance"
    return distance, deleted, frozenset(S)


def restriction(tree, n, S):
    """T|_S of the root-preserving augmented family (meters, s0 = n and the root V + {s0} added): the check that a
    deletion set is valid, and the exhaustive reference."""
    s0 = n
    family = [*clusters(tree, n), *(frozenset([i]) for i in range(n)), frozenset([s0]), frozenset(range(n)) | {s0}]
    keep = frozenset(S) | {s0}
    return frozenset(C & keep for C in family if C & keep)


def exhaustive(t1, t2, n):
    """The reference: deletion sets by increasing size, the first whose restrictions agree. Small n only."""
    V = range(n)
    for k in range(n+1):
        for M in combinations(V, k):
            S = frozenset(V)-frozenset(M)
            if restriction(t1, n, S) == restriction(t2, n, S):
                return k, frozenset(M)
    raise AssertionError("unreachable: deleting every meter always agrees")


def metrics(found, true, n):
    """The reported meter-level discrepancy: mast_distance, mast_deleted_meters (one optimal set), mast_size (meters
    kept) and mast_accuracy = 1 - distance / n. Not the share of meters whose connection is verified: the share that
    a largest common induced topology keeps."""
    d, deleted, kept = agreement(found, true, n)
    return dict(mast_distance=int(d), mast_deleted_meters=sorted(int(i) for i in deleted), mast_size=len(kept),
                mast_accuracy=1-d/n if n else 1.)
