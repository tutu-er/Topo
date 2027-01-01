"""How right a tree is, from its lines and the true ones over the n meters (an unmetered load is left out of both).

MAST accuracy is the accuracy: the share of customers left when the fewest are taken out so that the found and the true tree
agree on the rest. The transformer is a leaf of both trees and is never taken out (rooted maximum agreement subtree)."""
from __future__ import annotations

from scipy.optimize import linear_sum_assignment
import numpy as np

from ..identification.sets import canonical, grouping, junction_lines


def meter_sets(tree, n):
    """The tree's lines as sets of customers."""
    return canonical(g for g in (grouping(C, n) for C in tree) if g)


def _rooted(tree, n):
    """(every node, leaves first; {node: its children}; the root): the meters, the transformer as leaf n, the lines, the root."""
    root = frozenset(range(n+1))
    lines = sorted({frozenset(C) for C in tree if 2 <= len(C) < n}, key=len)
    nodes = [*(frozenset([i]) for i in range(n+1)), *lines, root]
    inner, children = [*lines, root], {u: [] for u in nodes}
    for u in nodes[:-1]:
        children[next(C for C in inner if u < C)].append(u)
    return sorted(nodes, key=lambda u: (len(u), sorted(u))), children, root


def agreement(found, true, n):
    """The number of customers of the largest common subtree."""
    order1, below1, root1 = _rooted(found, n)
    order2, below2, root2 = _rooted(true, n)
    best = {}
    for u in order1:
        for v in order2:
            if not u & v:
                best[u, v] = 0
            elif len(u) == len(v) == 1:
                best[u, v] = n+1 if n in u else 1                   # so heavy that it always stays
            else:
                value = max([0, *(best[a, v] for a in below1[u]), *(best[u, b] for b in below2[v])])
                if below1[u] and below2[v]:
                    W = np.array([[best[a, b] for b in below2[v]] for a in below1[u]], float)
                    rows, cols = linear_sum_assignment(W, maximize=True)
                    value = max(value, int(round(W[rows, cols].sum())))
                best[u, v] = value
    return best[root1, root2]-(n+1)


def accuracy(tree, case):
    """Counts, so that cases are pooled by adding: kept of n customers (MAST); right, those whose lines are all right, and of
    those behind a cabinet; the lines found, false and missed; the cabinet lines found; false junction lines; F1; exact."""
    n, got, true = case.n, set(meter_sets(tree, case.n)), set(case.true_lines)
    above = lambda lines, i: {C for C in lines if i in C}
    right = [above(got, i) == above(true, i) for i in range(n)]
    behind = sorted({i for C in case.cabinet_lines for i in C})
    return dict(n=n, kept=int(agreement(got, true, n)), right=sum(right), behind=len(behind),
                behind_right=sum(right[i] for i in behind), lines=len(true), found=len(got & true), false=len(got-true),
                missed=len(true-got), cabinets=len(case.cabinet_lines), cabinets_found=sum(C in got for C in case.cabinet_lines),
                false_junctions=sum(C not in true for C in junction_lines(got)),
                f1=2*len(got & true)/(len(got)+len(true)) if got or true else 1., exact=got == true)
