"""The test of one line of a tree at its node: does any tree that differs there by this line alone score nearly as well?"""
from __future__ import annotations

import math

from .. import config
from .model import Fitter
from .node_search import node_miqp, quick_union
from .sets import basis, canonical, children


def line_test(model, tree, line):
    """The line is taken out, so its children go to its parent node. The rivals are the tree without it and the tree with any
    other line at that node (the node MIQP with this line excluded: its bound speaks for all of them). With an unmetered
    load at the node, the line that differs by the load alone is no rival: that is the load's own question.
    Returns dict(gap_low: a lower bound of H(rival) - H(tree) over all rivals, without: the gap of the tree without the
    line, other: the best other line found or None, decided: gap_low >= M)."""
    tree, line, half = canonical(tree), tuple(line), model.N/2
    rest = canonical(C for C in tree if C != line)
    fam = canonical([*basis(model.leaves), *rest])
    parent = min((C for C in fam if set(line) < set(C)), key=len)
    kids = list(children(fam, model.leaves)[parent])
    h_tree = Fitter(model, tree).crit(tree)
    without = (Fitter(model, rest).crit(rest)-h_tree)*half
    chosen = frozenset(a for a, kid in enumerate(kids) if set(kid) <= set(line))
    load = next((a for a, kid in enumerate(kids) if tuple(kid) == (model.n,)), None) if model.leaves > model.n else None
    same = [chosen ^ {load}] if load is not None and 2 <= len(chosen ^ {load}) < len(kids) else []
    other, low = None, math.inf
    if len(kids) >= 3:
        start = quick_union(model, rest, kids, config.SEARCH_TOL, forbid=chosen)
        other, _, _, bound = node_miqp(model, rest, kids, config.TEST_SECONDS, start,
                                       exclude=[chosen, *same])
        if other is not None:
            value = Fitter(model, [*rest, other]).crit([*rest, other])
            sound = bound is not None and bound <= value+config.PRICING_TOL
            low = ((min(bound, value) if sound else -math.inf)-h_tree)*half
        else:
            low = -math.inf if bound is None else (bound-h_tree)*half
    low = min(without, low)
    return dict(gap_low=float(low), without=float(without), other=None if other is None else list(other),
                decided=bool(low >= config.M))
