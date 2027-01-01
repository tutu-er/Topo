"""An unmetered load: the power at the transformer that no meter reads. When its mean is at least config.GATE of the metered
power it is one more leaf (leaf n) of every tree, its flow known from the balance, and its place is found like a meter's."""
from __future__ import annotations

import math

from .. import config
from .model import Fitter
from .moves import best_moves
from .sets import canonical, lines_of


def with_load(groups, n):
    """The pool over n + 1 leaves: every group of meters without and with the load, the load beside each meter, and all
    meters without it (the load at the transformer)."""
    out = [tuple(range(n))]
    for G in groups:
        out += [tuple(G), (*G, n)]
    return lines_of(out+[(i, n) for i in range(n)], n+1)


def places(meter_tree, n):
    """Every place the load can have in a tree of meters: under one of its lines, under the root, at the transformer."""
    out = [lines_of([(*C, n) if D is not None and set(D) <= set(C) else C for C in meter_tree], n+1)
           for D in [*meter_tree, None]]
    return [*out, lines_of([*meter_tree, tuple(range(n))], n+1)]


def best_place(model, meter_tree):
    """The tree of meters with the load at its best place."""
    trees = places(meter_tree, model.n)
    fit = Fitter(model, [C for T in trees for C in T])
    return min(trees, key=fit.crit)


def place(model, tree):
    """Where the load is in a tree over n + 1 leaves (None: the model has no load): path, the meters of the lines that hold
    it, smallest first; gap, the least H any move of it costs; decided, whether that is at least config.PLACE_MARGIN."""
    if model.leaves == model.n:
        return None
    s, tree = model.n, canonical(tree)
    path = [[i for i in C if i != s] for C in sorted(tree, key=len) if s in C]
    best = best_moves(model, tree, which=[s]).get(s)
    gap = math.inf if best is None else float(best[0])
    return dict(path=path, gap=gap, decided=gap >= config.PLACE_MARGIN)
