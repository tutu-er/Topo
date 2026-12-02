"""N8, confirmation of the frozen method (experiments/node_miqp/README.md): N7 version 2 repeated on new seeds and a
second feeder layout, with nothing changed after the predictions below were written.

Registered before the run (2026-11-28, after N7 version 2): the method is identify.Settings with the line swap
(node_swap=True, swap_passes=3) and the extended-BIC price gamma = 0.5 at nodes wider than K = 9 children, which the
node MIQP solves (arm D); arm B is the same without the node MIQP (those nodes skipped). Solver limits
node_pipeline.SHORT, as in N7. The code per feeder is node_roots_e2e.one, unchanged. No setting is changed once the
run starts, and every row is reported.

Layouts (seeds 71-74, used by no earlier test):
  A  N7's layout: 12 or 16 laterals of 3 homes; one root line feeding 70% of the laterals, or a chain of two nested
     ones (80% and 40%); r = 0.002 and 0.003 ohm.
  B  a second layout: 14 or 18 laterals of 2 homes (without its root line the root holds up to 18 children, beyond
     N1's 16); one root line feeding 60% of the laterals, or a chain (75% and 35%); r = 0.003 and 0.0045 ohm, 1.5
     times A's, so that the root line's voltage drop (r times the homes behind it) is about A's. Fixed before any row.
  Controls without a root line in both (8 per layout).

Predictions (written before the run):
  1. Pooled over both layouts, D finds more root lines with positive true evidence than B (two-sided sign test on
     the lines found by one arm only, p < 0.05), and most lines found by D only come in by a swap the node MIQP made.
  2. In each layout, D's root-line recall exceeds every builder's tree and the pool of all nine builders' trees.
  3. No decided line is wrong: no extra line decided by the pool's labels, no extra line over half the meters in
     D's trees decided by the node flip test.
  4. No control tree of D has more lines than B's.
  5. Layout A repeats N7 version 2: D finds at least 60% of its root lines (76% on N7's fresh seeds), and in each
     layout D finds more lines than B on the lines found by one arm only.

Run from topology_study:
    python -m topo.runs.node_confirm run --workers 8      # experiments/node_miqp/confirm.jsonl (resumable)
    python -m topo.runs.node_confirm summary
"""
from __future__ import annotations
