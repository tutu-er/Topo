"""N5, root lines: the main case of the node MIQP (experiments/node_miqp/README.md).

A root line is a short line near the substation that carries many homes. When a search misses it, every lateral it
feeds hangs from the root junction, so that junction is the widest node of the tree: wider than enumeration's K = 9,
and only a search over its 2^c - c - 2 unions can put the line back. The tree builders work bottom up from noisy
pairwise statistics, so the top of the tree is where they err most; the node MIQP fits one more impedance with every
meter and hour, exactly, with a bound.

Feeders: L = 12, 16 or 20 laterals (0.03 to 0.05 ohm, 3 homes each) at the trunk end, and
  one:    a root line of r ohm (0.003 to 0.008, like the cable between a substation and its first cabinet) feeding 70%
          of the laterals; the rest leave the trunk end directly;
  chain:  the trunk continuing: a root line feeding 80% of the laterals and a second one inside it feeding 40% (two
          nested near-root lines, as on a radial trunk);
controls: the same laterals without a root line. The laterals behind each root line are drawn from the seed.

Per feeder:
  - each root line's true evidence (score of the true tree without it, minus the true tree's), its presence in the
    candidate pool of the nine builders and in each builder's tree;
  - node refinement from the laterals alone (the tree with the root lines removed): add the best paying line while
    one exists, at nodes of at most 9 children by enumeration and at wider ones by
      local0.5   a local search (the best pair of children, then one-child moves while one scores better);
      single0    the node MIQP (search.best_addition), the draft's price;
      single0.5  the node MIQP with the extended-BIC price, gamma 0.5;
    which root lines each arm recovers and which lines it adds wrongly;
  - the flip test of every added line at its node (node_study.node_label, node MIQP with the line excluded): decided
    or open. Only the node MIQP gives this bound; a local search can find a line but cannot certify it.

Predictions written before the run: root lines whose evidence is positive are found by the node MIQP more often than
by the local search and than any builder's tree, and the gap grows with the junction's width; some are in no builder's
tree; with gamma 0.5 the controls get no false line; no decided line is wrong.

Added after the first 37 rows (widths 12 and 16, r = 0.003 to 0.008): r = 0.0015 and 0.002 ohm. Those rows showed the
builders proposing almost every root line from 0.005 ohm on, and missing half of them at 0.003 ohm (relative length
about 0.04 of the root-to-meter resistance), where the node MIQP found all of them: the short near-root lines of the
earlier EU LV study (experiments/node_miqp/README.md, N5). The shorter levels test that regime; reported apart.

(An earlier version also had two sibling root lines side by side. There one line at a time adds their union first,
whatever the search, because the union of two lines whose loads move together stands in for both; that is a matter of
adding lines one at a time, not of finding them, and it is left out of the main case.)

Run from topology_study:
    python -m topo.runs.node_roots run --workers 8      # experiments/node_miqp/roots.jsonl (resumable)
    python -m topo.runs.node_roots summary
    python -m topo.runs.node_roots run --widths 12 --seeds 51 --r 0.005 --out roots_try.jsonl    # a quick look
"""
from __future__ import annotations
