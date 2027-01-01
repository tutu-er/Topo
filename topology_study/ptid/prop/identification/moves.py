"""Moves of one leaf (a meter, or the unmetered load) to another place of the tree, and the polish made of them."""
from __future__ import annotations

from .. import config
from .model import Fitter, score
from .sets import canonical, laminar


def move(tree, i, dest, leaves):
    """The tree with leaf i directly under the line `dest` (None: the root): i leaves every line, then joins every line that
    holds dest. Lines left with fewer than two leaves, or with all of them, go."""
    target = None if dest is None else set(dest)-{i}
    out = []
    for C in tree:
        s = set(C)-{i}
        if target is not None and target <= s:
            s.add(i)
        if 2 <= len(s) < leaves:
            out.append(s)
    return canonical(out)


def options(tree, i, leaves, cross=None):
    """[(dest, moved tree)]: the different trees that one move of leaf i makes. cross: a line; then only the moves that take
    i into it or out of it."""
    out = []
    for dest in [None, *tree]:
        if cross is not None and (i in cross) == (dest is not None and set(dest)-{i} <= set(cross)):
            continue
        moved = move(tree, i, dest, leaves)
        if moved != tree and laminar(moved) and all(moved != T for _, T in out):
            out.append((dest, moved))
    return out


def best_moves(model, tree, cross=None, which=None):
    """{leaf: (H of its best moved tree less the tree's, dest, moved tree)}. which: the leaves to try (None: all)."""
    tree = canonical(tree)
    h0, half = score(model, tree), model.N/2
    best = {}
    for i in (range(model.leaves) if which is None else which):
        cands = options(tree, i, model.leaves, cross)
        if cands:
            fit = Fitter(model, [C for _, T in cands for C in T])
            best[i] = min(((fit.crit(T)*half-h0, dest, T) for dest, T in cands), key=lambda x: x[0])
    return best


def polish(model, tree):
    """The best single move, again and again, while it lowers H by more than config.POLISH_MARGIN. (tree, the moves)."""
    tree, moves = canonical(tree), []
    for _ in range(model.leaves):
        best = min(best_moves(model, tree).items(), key=lambda kv: kv[1][0], default=None)
        if best is None or best[1][0] >= -config.POLISH_MARGIN:
            break
        i, (gap, dest, tree) = best
        moves.append(dict(leaf=i, dest=None if dest is None else list(dest), gain=-float(gap)))
    return tree, moves
