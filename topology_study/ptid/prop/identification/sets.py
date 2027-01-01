"""Lines and trees. A line is the sorted tuple of the leaves behind it; the leaves are the meters 0..n-1 and, when an
unmetered load is modelled, the load n. A tree is a tuple of lines of which no two cross."""
from __future__ import annotations

from itertools import combinations


def canonical(family):
    """The family's different members, sorted by size and then by their leaves."""
    return tuple(sorted({tuple(sorted(int(i) for i in C)) for C in family}, key=lambda C: (len(C), C)))


def basis(leaves):
    """What every tree holds: each leaf alone, and all leaves (the root)."""
    return canonical([*((i,) for i in range(leaves)), tuple(range(leaves))])


def compatible(C, D):
    """Whether two lines can be in one tree: disjoint, or one inside the other."""
    a, b = set(C), set(D)
    return not a & b or a <= b or b <= a


def laminar(family):
    """Whether no two lines cross."""
    S = [frozenset(C) for C in family]
    return all(compatible(a, b) for a, b in combinations(S, 2))


def is_line(C, leaves):
    return 1 < len(C) < leaves


def lines_of(family, leaves):
    """The family without the basis."""
    return canonical(C for C in family if is_line(C, leaves))


def children(family, leaves):
    """{node: its children} for every member of the family and the basis."""
    nodes = canonical([*family, *basis(leaves)])
    out = {}
    for v in nodes:
        inside = [C for C in nodes if set(C) < set(v)]
        out[v] = canonical(C for C in inside if not any(set(C) < set(D) for D in inside))
    return out


def unions(blocks):
    """Every union of at least two blocks and not all of them: the lines that could be added at a node."""
    k = len(blocks)
    return [tuple(sorted(i for b in c for i in b)) for size in range(2, k) for c in combinations(blocks, size)]


def crossing_map(lines):
    """{line: the lines it crosses}."""
    lines = canonical(lines)
    return {C: frozenset(D for D in lines if not compatible(C, D)) for C in lines}


def grouping(C, n):
    """The meters of a line over n + 1 leaves, or None when they are no line over the n meters."""
    M = tuple(i for i in C if i < n)
    return M if 1 < len(M) < n else None


def on_leaves(tree, leaves):
    """The tree on the first `leaves` leaves: without the load n where the model has none."""
    return canonical(C for C in (tuple(i for i in C if i < leaves) for C in tree) if 2 <= len(C) < leaves)


def junction_lines(tree):
    """The lines that hold two or more other lines of the tree: the ones a certificate is about."""
    tree = canonical(tree)
    return [L for L in tree if sum(set(C) < set(L) for C in tree) >= 2]
