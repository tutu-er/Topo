"""Algorithm 1: the tree of lines with the lowest score H on the readings so far.

  first_tree   the model, the pool of lines that several builder trees hold, and the best tree over that pool
  search       passes of  line generation -> Re-selection -> swaps -> polish  until one changes nothing
  identify     both: the start tree of a probing day
The one search loop of the code: DUAL (probing/day_end.py) runs `search` twice, from the new first tree and from the day's
leader. Nothing follows the loop: no pruning, no step that removes a line for a small gain."""
from __future__ import annotations

from collections import Counter
import math

from .. import config
from . import solvelog
from .builders import builder_trees
from .load import best_place, with_load
from .model import Fitter, balance, model_of, score
from .moves import polish
from .node_search import best_new_line, swap_lines
from .sets import basis, canonical, children, lines_of
from .tree_search import solve


def first_tree(data, eta_hours=None):
    """The best tree over the pool. Returns (model, tree, dict(pool, status, bound, crit, closed, load))."""
    model, load = model_of(data, eta_hours=eta_hours)
    n = model.n
    u = balance(*(data[k] for k in ("P", "Q", "Y", "V0sq", "Ppcc", "Qpcc"))) if load else None
    trees = builder_trees(data["P"], data["Q"], data["Y"], data["V0sq"], u)
    votes = Counter(C for t in trees for C in set(t))
    pool, starts = canonical(C for C, k in votes.items() if k >= config.FIRST_VOTES), [frozenset(t) for t in trees]
    if load:
        pool, starts = with_load(pool, n), [frozenset(best_place(model, t)) for t in trees]
    with solvelog.stage("first_tree"):
        tree, info = solve(model, pool, list(dict.fromkeys(starts)), config.FIRST_SECONDS)
    return model, tree, dict(info, load=load, pool_lines=pool)


def children_at(model, tree, C):
    """The number of children of the node at which line C would be added to `tree`."""
    family = canonical([*basis(model.leaves), *lines_of(tree, model.leaves)])
    parent = min((v for v in family if set(C) < set(v)), key=len)
    return len(children(family, model.leaves)[parent])


def node_price(model, c):
    """What a new line found at a node with c children pays on top of beta (crit): NODE_GAMMA times the logarithm of the
    number of lines that could have been found there. It weighs the chance that the best of many lines fits noise."""
    return config.NODE_GAMMA*math.log(2**c-c-2)/(model.N/2) if c >= config.PRICED_FROM else 0.


def generate(model, tree):
    """Line generation: the best new line of all nodes, one at a time, at most MAX_NEW_LINES. Returns (the tree with them,
    {new line: its node's children when it was found})."""
    width = {}
    with solvelog.stage("generation"):
        line = best_new_line(model, tree)
        while line is not None and len(width) < config.MAX_NEW_LINES:
            width[line] = children_at(model, tree, line)
            tree = lines_of([*tree, line], model.leaves)
            line = best_new_line(model, tree)
    return tree, width


def reselect(model, tree, grown, width):
    """The Re-selection: the best tree over the lines of `tree` and the new ones, where each new line pays its node price. It
    replaces `tree` only when its score with those prices is lower. Returns (tree, the record of the solve)."""
    price = {C: node_price(model, c) for C, c in width.items()}
    with solvelog.stage("reselect"):
        chosen, info = solve(model, [*tree, *grown], list(dict.fromkeys([frozenset(tree), frozenset(grown)])),
                             config.RESELECT_SECONDS, price)
    fit = Fitter(model, [*tree, *grown], price)
    return chosen if fit.crit(chosen) < fit.crit(tree)-config.SEARCH_TOL else tree, info


def search(model, tree):
    """The search loop from `tree`. Returns (tree, [a record of each pass], "stable" or "pass limit")."""
    passes, lst = [], lambda T: [list(C) for C in T]
    tree = lines_of(tree, model.leaves)
    for k in range(config.MAX_PASSES):
        solvelog.set_pass(k)
        start = tree
        grown, width = generate(model, start)
        tree, info = reselect(model, start, grown, width)
        chosen, swaps = tree, []
        with solvelog.stage("swap"):
            for _ in range(config.SWAP_SWEEPS):
                tree, made = swap_lines(model, tree)
                swaps += made
                if not made:
                    break
        tree, moves = polish(model, tree)
        tree = lines_of(tree, model.leaves)
        passes.append(dict(new=[dict(line=list(C), children=c, kept=C in chosen) for C, c in width.items()],
                           dropped=lst(C for C in start if C not in chosen),
                           reselect=dict(status=info["status"], closed=info["closed"]), swaps=swaps, polish=moves,
                           H=score(model, tree)))
        if tree == start:
            break
    solvelog.set_pass(None)
    return tree, passes, "stable" if tree == start else "pass limit"


def identify(data, eta_hours=None):
    """Algorithm 1 on the readings. Returns (model, tree, dict(first, passes, stop, H))."""
    model, tree, first = first_tree(data, eta_hours)
    before = tree
    tree, passes, stop = search(model, tree)
    return model, tree, dict(first=dict(first, tree=[list(C) for C in before], pool_lines=len(first["pool_lines"])),
                             passes=passes, stop=stop, H=score(model, tree))
