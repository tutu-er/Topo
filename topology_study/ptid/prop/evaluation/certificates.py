"""The certificates: which junction lines of the reported tree the data decide.

ELIGIBLE is every junction line of the reported tree: a line that holds two or more other lines of it. Lines are told apart by
the meters that they feed: with an unmetered load, a line with the load and the same line without it are one (the larger is
tested), and the line of all the meters is none. CERTIFIED is an eligible
line for which every rival scores worse by M: the trees without it, with any other line at its node, and with any one customer
moved over its boundary. The truth is used only afterwards: a certified line is correct when it is a true line, wrong when it
is not. Every eligible line is tested, so nothing is left 'not tested' or 'not verified' here; the counting of the older
stored runs, where that can happen, is in experiments/node_miqp/certificates and uses the same words."""
from __future__ import annotations

import math

from .. import config
from ..identification.line_test import line_test
from ..identification.moves import best_moves
from ..identification.sets import canonical, grouping, junction_lines


def certify(model, tree, line):
    """The test of one line: dict(line, node_gap, move_gap, certified), the gaps lower bounds in H."""
    node = line_test(model, tree, line)
    gap = min((g for g, _, _ in best_moves(model, tree, cross=tuple(line), which=range(model.n)).values()), default=math.inf)
    return dict(line=list(line), node_gap=node["gap_low"], move_gap=float(gap),
                certified=node["decided"] and bool(gap >= config.M))


def eligible(tree, n):
    """The junction lines of a tree of n meters."""
    line_of = {}
    for C in sorted(canonical(tree), key=len):
        if g := grouping(C, n):
            line_of[g] = C
    return [line_of[g] for g in junction_lines(line_of)]


def certificates(model, tree):
    """Every eligible line of the tree with its test."""
    tree = canonical(tree)
    return [certify(model, tree, L) for L in eligible(tree, model.n)]


def count(tests, case):
    """The tests of a tree against the truth."""
    true = set(case.true_lines)
    good = [grouping(tuple(t["line"]), case.n) in true for t in tests]
    return dict(eligible=len(tests), eligible_true=sum(good), certified=sum(t["certified"] for t in tests),
                correct=sum(t["certified"] and g for t, g in zip(tests, good)),
                wrong=sum(t["certified"] and not g for t, g in zip(tests, good)))
