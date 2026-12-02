"""Labels of meter groupings (draft v17, Definition 1, Lemma 1, eqs 6-8).

With the load as a leaf, one meter grouping M can appear as the line M or as M + load: the same grouping of meters,
with the load inside it or not. Labels and anchors are about groupings: flipping M means a tree with neither of the two.
(Where the load sits is reported separately, by its places and evidence.) Without the load, a grouping is a line.

Units: crit (see model.py); the draft's H = crit N / 2, so the margin m (half-BIC units) is m / (N / 2) in crit.
"""
from __future__ import annotations


def grouping(C, n):
    """The meter grouping that a line expresses (its meters), or None for a line with fewer than 2 or all n meters."""
    M = tuple(i for i in C if i < n)
    return M if 1 < len(M) < n else None
