"""N9, the identification ladder (experiments/node_miqp/README.md): on N8's 80 feeders, the share of root lines
identified by the basic method, by the proposed method, and by the proposed method with one probing day.

Rungs (same feeders, same 8-day history):
  best builder's tree   the best of the nine tree builders (volt_m), no certificate;
  basic                 Algorithm 1 without the node MIQP (N8 arm B), certified by its pool labels;
  proposed              with the node MIQP, the line swap and gamma = 0.5 (N8 arm D), certified by the node flip test;
  proposed + one day    D's tree, then one more day: passive (no order), greedy3 (N4's caps, 20 CNY per hour and 100
                        per day) or greedy6 (40 and 200), with N6's procedure (node_probe.day, unchanged).
Rungs 1-3 are N8's saved rows; only the last is run here.

The probing question is the root node of D's tree. When the tree's largest line contains other lines of the tree (a
line at a junction, not a lateral), it is taken out (flat = the rest; its parent is the root) and the question is which
union of the root's children it should be; otherwise flat = D's tree and the question is whether the root holds a
line. (Changed after a try on 3 feeders, before the run: the first rule, the largest line over half the meters,
missed a root-level line of exactly half the meters and asked at an inner node. The try's rows are not results.
Fixed after 34 rows: the code asked at the widest node of flat, which in 3 chain feeders was the inner root line
(more children than the root once the outer line is out); it now asks at the root, as written above, and those 3
rows were run again. Their outcomes were not looked at before the fix; the other rows are unchanged, since there the
widest node was the root.) The node MIQP and its flip test on flat with the
history (node_scan): a decided question (present or absent) is not probed and keeps D's outcome in every arm, as in
the method; an open one gets each arm's day, then node_scan again on all the data. The final tree is flat plus the
best union when it beats flat (no price when it replaces D's line; the extended price gamma ln(2^c - c - 2) when D's
tree had no line there). Every true root line in the final tree gets the node flip test on all the data (node_label).

Measures, over root lines with positive true evidence (as in N7 and N8): identified = in the final tree and decided
by its certificate; found = in the final tree. Wrong = a decided line over half the meters that is not a true line.

Registered before the run (2026-11-28, after N8, before any N9 row; N8's rows for rungs 1-3 were known: B's pool labels
certify 0 of 87 root lines, D's flip test 35):
  1. One probing day certifies more root lines than a passive day: greedy3 and greedy6 each against passive, two-sided
     sign test on the lines certified by one arm only, pooled over both layouts, p < 0.05.
  2. The certified share rises along the ladder: basic < proposed < proposed + greedy6.
  3. Probing adds no wrong decision: no arm decides a wrong line over half the meters, controls included, beyond the 2
     decided in N8 (those questions start decided, so they are not probed).
  4. The greedy days lose no root line: the found share after greedy3 and after greedy6 is at least D's.

Run from topology_study:
    python -m kernel.runs.node_ladder run --workers 8      # experiments/node_miqp/ladder.jsonl (resumable)
    python -m kernel.runs.node_ladder summary
"""
from __future__ import annotations
from math import log

from kernel.method.sets import basis, canonical, children

GAMMA, SECONDS = .5, 60.


def question(tree):
    """(flat, the line taken out or None): the tree's largest line leaves it when it contains another line of the
    tree. The largest line's parent is the root; the question is asked there (root_of)."""
    tree = canonical(tree)
    L = max(tree, key=lambda C: (len(C), C)) if tree else None
    if L is None or not any(set(C) < set(L) for C in tree):
        return tree, None
    return canonical(C for C in tree if C != L), L


def root_of(model, flat):
    """The root node of flat (all meters) and its children."""
    kids = children(canonical([*basis(model.leaves), *flat]), model.leaves)
    node = max(kids, key=len)
    return node, list(kids[node])


def final_tree(model, flat, scan, replaces, K=9, gamma=GAMMA, info=None):
    """flat plus the scan's best union when it beats flat by the price: 0 when it replaces D's line, else the
    wide-node price gamma ln(2^c - c - 2) of the root's c children when c > K (0 at a narrower root, as everywhere in
    Algorithm 1; until 2026-12-02 it was charged at every root). gamma: Settings.root_gamma in Algorithm 1's end steps
    (2026-12-13; until then always GAMMA). info: a dict that gets the decision's terms (phase N, logging only)."""
    if scan["line"] is None or scan["gain"] is None:
        if info is not None:
            info.update(line=None, gain=scan.get("gain"), need=None, children=None, added=False)
        return flat
    c = len(root_of(model, flat)[1])
    need = 0. if replaces or c <= K else gamma*log(2**c-c-2)
    if info is not None:
        info.update(line=list(scan["line"]), gain=float(scan["gain"]), need=float(need), children=c,
                    added=bool(scan["gain"] > need))
    return canonical([*flat, tuple(scan["line"])]) if scan["gain"] > need else flat
