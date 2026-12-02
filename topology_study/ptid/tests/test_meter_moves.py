"""Meter moves keep a tree a tree (2026-12-02: a meter moved into a sibling line inside a cabinet left the cabinet, so
the cabinet crossed that line; moves up to a line other than the root were missing). Polish, the one-meter check of the
certificate, and Algorithm 2's one-meter rivals all use these moves. Run from topology_study:
    python -m pytest -q ptid/tests/test_meter_moves.py"""
import random
from itertools import combinations

from ptid.method.sets import canonical
from ptid.runs.node_probe2 import meter_options, move


def laminar(tree):
    return all(not set(A) & set(B) or set(A) <= set(B) or set(B) <= set(A) for A, B in combinations(tree, 2))


def same(a, b):
    return set(map(tuple, canonical(a))) == set(map(tuple, canonical(b)))


def random_tree(rng, n):
    """A random tree over n meters: the meters split into 2-4 parts, each part a line with probability 0.7, recursively."""
    lines = []

    def split(S):
        if len(S) < 3:
            return
        rng.shuffle(S)
        k = rng.randint(2, min(4, len(S)))
        for j in range(k):
            part = sorted(S[j::k])
            if 2 <= len(part) < n and rng.random() < .7:
                lines.append(tuple(part))
            split(list(part))

    split(list(range(n)))
    return canonical(lines)


def test_a_meter_moved_into_a_sibling_stays_in_the_cabinet():
    tree = [(0, 1, 2, 3, 4), (0, 1)]
    assert same(move(tree, 2, (0, 1), 6), [(0, 1, 2, 3, 4), (0, 1, 2)])     # was (0, 1, 2) and (0, 1, 3, 4): crossing
    assert same(move(tree, 0, None, 6), [(1, 2, 3, 4)])                      # under the root: out of every line
    assert same(move(tree, 0, (0, 1, 2, 3, 4), 6), [(0, 1, 2, 3, 4)])       # up to the cabinet (the lateral dissolves)


def test_every_move_keeps_a_tree_and_ups_are_offered():
    rng = random.Random(3)
    for _ in range(60):
        n = rng.randint(5, 16)
        tree = random_tree(rng, n)
        assert laminar(tree)
        for i in range(n):
            options = meter_options(tree, i, n)
            for dest, T in options:
                assert laminar(T), (tree, i, dest, T)
                where = [set(C) for C in T if i in C]
                if dest is not None:                                  # i hangs directly from dest (taken without i)
                    assert set(dest)-{i} <= min(where, key=len), (tree, i, dest, T)
            got = [T for _, T in options]
            holding = sorted((C for C in tree if i in C), key=len)
            for P in holding[1:]:                                     # up to any line above i's own line
                up = move(tree, i, P, n)
                assert laminar(up) and (up == tree or up in got)


def test_the_load_moves_like_a_meter_and_the_trunk_stays():
    """With the unmetered load as leaf n (n + 1 leaves) a line may hold n leaves. The trunk (every meter, the load
    outside it, at the PCC) survives a meter's move; the load's own moves change its place (until 2026-12-02 the size
    limit was the number of meters, so every move dropped the trunk)."""
    n, leaves = 4, 5                                         # meters 0-3, the load is leaf 4
    tree = canonical([(0, 1, 2, 3), (0, 1), (2, 3)])         # trunk, two laterals; the load at the root (the PCC)
    assert same(move(tree, 0, (2, 3), leaves), [(0, 1, 2, 3), (0, 2, 3)])                # the trunk stays
    assert same(move(tree, 4, (2, 3), leaves), [(0, 1), (2, 3, 4)])     # inside the trunk: the trunk holds every leaf
    assert same(move(tree, 4, (0, 1), leaves), [(0, 1, 4), (2, 3)])
    places = {T for _, T in meter_options(tree, 4, leaves)}
    assert {canonical([(0, 1), (2, 3, 4)]), canonical([(0, 1, 4), (2, 3)]), canonical([(0, 1), (2, 3)])} <= places
    rng = random.Random(9)
    for _ in range(40):
        m = rng.randint(4, 12)
        tree = random_tree(rng, m+1)                         # a tree over m meters and the load (leaf m)
        for i in range(m+1):
            for dest, T in meter_options(tree, i, m+1):
                assert laminar(T) and all(2 <= len(C) < m+1 for C in T)


def test_moves_across_a_line_take_the_meter_in_or_out():
    """The certificate's one-meter check: every move offered with cross=L takes the meter into L or out of it, and
    every such move of the full list is offered."""
    rng = random.Random(5)
    for _ in range(40):
        n = rng.randint(6, 14)
        tree = random_tree(rng, n)
        for L in tree:
            for i in range(n):
                if len(set(L) | {i}) == n:
                    continue
                rest = set(L)-{i}
                inside = lambda T: len(rest) >= 2 and i in min((C for C in T if rest <= set(C)), key=len, default=())
                across = meter_options(tree, i, n, cross=L)
                for dest, T in across:
                    assert laminar(T) and inside(T) != (i in L), (tree, L, i, dest, T)
                every = [T for _, T in meter_options(tree, i, n) if inside(T) != (i in L)]
                assert sorted(map(str, every)) == sorted(str(T) for _, T in across), (tree, L, i)
