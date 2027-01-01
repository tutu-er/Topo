"""The questions of a probing day: the trees one edit away from the working tree T that score within a question's target of
it. Each name says the edit; the line numbers are T's. `T` itself is the first entry.

  load to L3 / root     the unmetered load at another place
  L2 meter 5, L2 load   a leaf moved over line 2's boundary, to its best place
  L2 none / flip 3 / other    line 2 away; with one child more or fewer; the best other line of its node (junction lines)
  add 4 7               a new line over 2 to 4 single meters of one node, some of which can sell
  new at L1 / root      the best new line of a node with NEW_LINE_CHILDREN children or more
  led 0                 an earlier leader, when it is within reach again"""
from __future__ import annotations

from itertools import combinations

from .. import config
from ..identification.line_test import line_test
from ..identification.model import score
from ..identification.moves import best_moves, options
from ..identification.node_search import node_miqp, quick_union
from ..identification.sets import basis, canonical, children, junction_lines, laminar


def target(name):
    """The gap at which a question is answered."""
    return config.PLACE_MARGIN if name.startswith("load") else config.M


def line_edits(model, tree, L, other):
    """The edits of one line. other: also its node's best other line (a node MIQP)."""
    n = model.n
    out = {("load" if i == n else f"meter {i}"): T for i, (_, _, T) in best_moves(model, tree, cross=L).items()}
    rest = canonical(C for C in tree if C != L)
    fam = canonical([*basis(model.leaves), *rest])
    parent = min((C for C in fam if set(L) < set(C)), key=len)
    kids = list(children(fam, model.leaves)[parent])
    chosen = {a for a, kid in enumerate(kids) if set(kid) <= set(L)}
    out["none"] = rest
    for a in range(len(kids)):
        S = chosen ^ {a}
        if 2 <= len(S) < len(kids):
            out[f"flip {a}"] = canonical([*rest, tuple(sorted(i for b in S for i in kids[b]))])
    line = line_test(model, tree, L)["other"] if other else None
    if line is not None:
        out["other"] = canonical([*rest, tuple(line)])
    return out


def edits(model, tree, sellers):
    """Every one-edit tree with its name, in the order in which they are kept."""
    if model.leaves > model.n:
        for dest, T in options(tree, model.n, model.leaves):
            yield f"load to {'root' if dest is None else 'L'+str(tree.index(dest))}", canonical(T)
    junctions = set(junction_lines(tree))
    for c, L in enumerate(tree):
        for name, T in line_edits(model, tree, L, L in junctions).items():
            yield f"L{c} {name}", canonical(T)
    for kids in children(tree, model.leaves).values():
        singles = [k[0] for k in kids if len(k) == 1 and k[0] < model.n]
        for size in (2, 3, 4):
            for combo in combinations(singles, size):
                if len(combo) < len(kids) and any(sellers[i] for i in combo):
                    yield "add "+" ".join(map(str, combo)), canonical([*tree, combo])
    for v, kids in children(canonical([*basis(model.leaves), *tree]), model.leaves).items():
        if len(kids) >= config.NEW_LINE_CHILDREN:
            line, *_ = node_miqp(model, tree, list(kids), config.TEST_SECONDS,
                                 start=quick_union(model, tree, kids, config.SEARCH_TOL))
            if line is not None:
                yield "new at "+("root" if len(v) >= model.leaves else f"L{tree.index(v)}"), canonical([*tree, line])


def ask(model, tree, sellers, led=()):
    """{name: tree}: T and its questions. sellers: which meters can sell; led: the earlier leaders; one is a question when it
    is within reach of this tree, which it never is at the change itself (it is then at least M behind)."""
    tree = canonical(tree)
    if not laminar(tree):
        raise ValueError("questions from a crossing tree")
    trees, seen, h0 = {"T": tree}, {tree}, score(model, tree)
    for name, T in [*edits(model, tree, sellers), *((f"led {j}", canonical(T)) for j, T in enumerate(led))]:
        if T not in seen and laminar(T) and score(model, T)-h0 < target(name):
            seen.add(T)
            trees[name] = T
    return trees
