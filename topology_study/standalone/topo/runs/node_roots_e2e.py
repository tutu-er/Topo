"""N7, root lines end to end: the earlier EU LV comparison with a known truth (experiments/node_miqp/README.md).

The EU LV study compared a whole-map method with the tree builders on lines near the root. Here Algorithm 1 itself
runs on N5's feeders with short root lines (r = 0.002 and 0.003 ohm, about 0.03 to 0.04 of the root-to-meter
resistance, carrying 70 to 80% of the homes), in two arms from one common first solve (same data, builder pool, warm
start and settings):
  B  node search by enumeration at nodes of at most K = 9 children only (wider nodes are skipped);
  D  the method: B plus the node MIQP at wider nodes, with the extended-BIC price (gamma 0.5).
D minus B is what the node MIQP adds. Each builder's own tree is the baseline of the EU LV table.

Version 1 (draft Algorithm 1, seeds 51-54; rows in roots_e2e_v1.jsonl): D = B on every root line (22 of 46 found
exactly, all already in the first solve; builders' trees 0 to 41%). Diagnosis after the run: every missed root line
was a near miss, a line of the tree one lateral too wide or too narrow (the root node then has 3 to 9 children, so
pricing never needs the node MIQP there); in 17 of 24 the true tree scores better (by up to 15.8), and swapping the
near miss for the true line lowers the score in 16, but adding the true line never pays its price, and pricing only
adds lines. Version 2 (this runner) therefore runs both arms with the line swap of identify.Settings.node_swap: each
tree line is removed and the best union of its parent's children put in its place when that lowers the score (same
number of lines, same node: no price enters). Without the line the root has 10 to 15 children, beyond K: B skips
those nodes, D solves them by the node MIQP. Version 2 runs fresh seeds 55-58 first, then the diagnosed seeds 51-54.

Feeders (node_roots.layout): 12 or 16 laterals of 3 homes; "one" root line feeding 70% of the laterals, or a "chain"
of two nested ones (80% and 40%); controls without a root line. Solver limits: node_pipeline.SHORT (tree MIQP 20 s,
flip tests 10 s, node MIQP 30 s), so that the run fits a day; --full for the protocol's limits. Each root line found
by D is also labelled by the node flip test at its node (node_study.node_label, 60 s, margin 4.6).

Recorded per feeder: each root line's true evidence, its presence in each builder's tree, in the pool, in the first
tree solve and in each arm's final tree with its labels; the swaps made; F1 of all meter groupings, extra lines.

Predictions written before version 2 (after the diagnosis): on the fresh seeds D finds more root lines than B, and
the lines found by D alone come from swaps by the node MIQP; D's root-line recall exceeds every builder's; no line
decided by the node flip test is wrong; D adds no line in controls.

Run from topology_study:
    python -m topo.runs.node_roots_e2e run --workers 8    # experiments/node_miqp/roots_e2e.jsonl (resumable)
    python -m topo.runs.node_roots_e2e summary
    python -m topo.runs.node_roots_e2e run --widths 12 --r 0.003 --seeds 55 --out roots_e2e_try.jsonl
"""
from __future__ import annotations
from dataclasses import replace


def settings(st):
    return {"B": replace(st, wide_node_miqp=False, node_swap=True), "D": replace(st, node_gamma=.5, node_swap=True)}
