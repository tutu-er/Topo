"""The root-preserving MAST distance (ptid.method.mast), checked against exhaustive enumeration of deletion sets.
Run from topology_study:
    python -m pytest -q ptid/tests/test_mast.py"""
import random

import pytest

from ptid.method import mast


def check(t1, t2, n, expect=None):
    """Distance by the DP equals the exhaustive one; the returned deletion set is valid and of that size; symmetric."""
    d, deleted, kept = mast.agreement(t1, t2, n)
    k, _ = mast.exhaustive(t1, t2, n)
    assert d == k
    assert len(deleted) == d and kept == frozenset(range(n))-deleted
    assert mast.restriction(t1, n, kept) == mast.restriction(t2, n, kept)
    assert mast.agreement(t2, t1, n)[0] == d
    if expect is not None:
        assert d == expect
    return d, deleted


def test_identical_trees():
    T = [(0, 1, 2, 3, 4), (1, 2), (5, 6, 7)]
    assert check(T, T, 9, 0)[1] == frozenset()
    assert check([], [], 4, 0)[1] == frozenset()


def test_one_meter_moved_between_cabinets():
    truth = [(0, 1, 2, 3, 4), (5, 6, 7, 8, 9)]
    found = [(0, 1, 2, 3), (4, 5, 6, 7, 8, 9)]
    assert check(found, truth, 11, 1)[1] == frozenset({4})


def test_one_meter_removed_from_its_lateral():
    truth = [(0, 1, 2, 3, 4, 5), (1, 2, 3)]
    found = [(0, 1, 2, 3, 4, 5), (1, 2)]
    assert check(found, truth, 8, 1)[1] == frozenset({3})


def test_missing_and_additional_branching_node():
    """A line of k meters missing (or added) costs k - 1: the root keeps the line distinct from the root."""
    truth = [(0, 1, 2), (4, 5)]
    assert check([(4, 5)], truth, 7, 2)[0] == 2                 # the 3-meter line missing
    assert check(truth, [(4, 5)], 7, 2)[0] == 2                 # added
    assert check([(0, 1, 2, 3)], [], 6, 3)[0] == 3


def test_root_connectivity():
    """Two cabinets at the root against the same two cabinets behind one more line: deleting the two meters outside them
    is not enough, because the line still differs from the root (the auxiliary leaf s0)."""
    truth = [(0, 1, 2, 3), (4, 5, 6, 7)]
    found = [(0, 1, 2, 3), (4, 5, 6, 7), tuple(range(8))]
    assert check(found, truth, 10, 4)[0] == 4


def test_interacting_errors_and_non_binary_nodes():
    truth = [(0, 1, 2, 3, 4, 5), (0, 1, 2), (3, 4), (6, 7, 8, 9)]
    found = [(0, 1, 2, 3, 4, 6), (1, 2), (3, 4, 6), (5, 7, 8, 9)]
    check(found, truth, 11)
    star, deep = [], [(0, 1, 2, 3, 4, 5, 6), (0, 1, 2, 3, 4), (0, 1, 2)]
    check(star, deep, 8)
    check([(0, 1, 2, 3), (4, 5, 6, 7)], [(0, 1, 4, 5), (2, 3, 6, 7)], 9)


def test_non_meter_labels_and_input_checks():
    """The unmetered load (label n) is not a meter: lines that differ only by it agree; a line holding every meter is the
    root's meter set (it differs from the root only by where the unmetered load hangs); duplicates merge; crossing
    lines raise."""
    assert mast.agreement([(0, 1, 6)], [(0, 1)], 6)[0] == 0
    assert mast.agreement([tuple(range(6))], [], 6)[0] == 0
    assert mast.agreement([(0, 1), (1, 0), (0, 1)], [(0, 1)], 6)[0] == 0
    assert mast.agreement([(2, 6)], [], 6)[0] == 0               # one meter and the unmetered load: a leaf
    with pytest.raises(ValueError):
        mast.agreement([(0, 1, 2), (2, 3)], [], 6)


def test_metrics_fields():
    out = mast.metrics([(0, 1, 2, 3), (4, 5, 6, 7, 8, 9)], [(0, 1, 2, 3, 4), (5, 6, 7, 8, 9)], 10)
    assert out == dict(mast_distance=1, mast_deleted_meters=[4], mast_size=9, mast_accuracy=.9)


def random_tree(rng, labels):
    """A random laminar family on labels: each set splits into 2 to 4 parts, a part of two or more labels becomes a line
    with chance 0.7 and splits further either way."""
    out = []

    def split(S):
        if len(S) < 2:
            return
        k = rng.randint(2, min(4, len(S)))
        S = list(S)
        rng.shuffle(S)
        cuts = sorted(rng.sample(range(1, len(S)), k-1))
        for part in (S[a:b] for a, b in zip([0, *cuts], [*cuts, len(S)])):
            if len(part) >= 2 and rng.random() < .7:
                out.append(tuple(sorted(part)))
            split(part)

    split(list(labels))
    return out


def perturb(rng, T, n):
    """One or two edits: move a meter to another line or to the root, drop a line, or add the union of two siblings."""
    T = [set(C) for C in T]
    for _ in range(rng.randint(1, 2)):
        kind = rng.choice(("move", "drop", "add"))
        if kind == "move":
            i = rng.randrange(n)
            for C in T:
                C.discard(i)
            if T and rng.random() < .7:
                target = rng.choice(T)
                for C in T:
                    if target <= C:
                        C.add(i)
        elif kind == "drop" and T:
            T.pop(rng.randrange(len(T)))
        else:
            fam = mast.clusters([tuple(C) for C in T], n)
            tops = [C for C in fam if not any(C < D for D in fam)] + [frozenset([i]) for i in range(n)
                                                                         if not any(i in C for C in fam)]
            if len(tops) >= 3:
                a, b = rng.sample(tops, 2)
                T.append(set(a | b))
    return [tuple(sorted(C)) for C in T if len(C) >= 2]


@pytest.mark.parametrize("seed", range(300))
def test_random_small_trees_against_exhaustive(seed):
    rng = random.Random(seed)
    n = rng.randint(2, 9)
    T1 = random_tree(rng, range(n))
    T2 = perturb(rng, T1, n) if seed % 2 else random_tree(rng, range(n))
    d, _ = check(T1, T2, n)
    # line order and the order inside lines do not matter
    shuffled = [tuple(rng.sample(C, len(C))) for C in rng.sample(T1, len(T1))]
    assert mast.agreement(shuffled, T2, n)[0] == d
    # relabelling the meters in both trees changes nothing
    p = list(range(n))
    rng.shuffle(p)
    relabel = lambda T: [tuple(p[i] for i in C) for C in T]
    assert mast.agreement(relabel(T1), relabel(T2), n)[0] == d
