"""N3, Algorithm 1 with and without the node MIQP, end to end (experiments/node_miqp/README.md).

Four arms run from one common first tree solve (same data, builder pool, warm start and settings):
  A  tree MIQP only (no node search);
  B  node search by enumeration at nodes of at most K = 9 children (wider nodes are skipped);
  C  the full method: enumeration up to K children, the node MIQP beyond;
  D  C with the extended-BIC price for lines found at nodes (Settings.node_gamma = 0.5).
The feeders have one junction of 12 or 16 blocks (wider than K), with or without a hidden shared segment. Recorded per
arm: the final tree, whether it contains the segment's grouping and the segment's label, F1 of the meter groupings,
extra (false) lines, node MIQP calls and time.

Settings (all arms): the protocol's 2 anchored rounds and up to 10 lines added per round; solver limits shortened so
that the run fits a working day on a shared machine: tree MIQP 20 s, flip tests 10 s, node MIQP 30 s, local search 2 s
per start. --full uses the protocol's limits (120 s tree MIQP and flips, 60 s node MIQP, 20 s local search per start;
several hours per feeder).

Run from topology_study:
    python -m topo.runs.node_pipeline run --workers 4     # experiments/node_miqp/pipeline.jsonl (resumable)
    python -m topo.runs.node_pipeline summary
"""
from __future__ import annotations
from topo.method.identify import Settings

SHORT = Settings(rounds=2, repairs=10, short_seconds=20, long_seconds=20, flip_seconds=10, node_seconds=30,
                 start_seconds=2, evidence=False)
FULL = Settings(rounds=2, repairs=10, evidence=False)          # the protocol's limits (identify.Settings defaults)
