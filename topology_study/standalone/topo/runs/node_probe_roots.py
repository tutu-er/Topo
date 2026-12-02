"""N6, probing a root line (experiments/node_miqp/README.md): N4's probing on the main case of N5.

Twelve laterals of 3 homes each; a short root line of r ohm from the trunk end feeds 7 to 10 of them (more than half,
drawn from the seed); controls have none. After an 8-day history the node MIQP at the root junction (12 children:
4082 unions, beyond enumeration) proposes the best union S* and its flip test decides it or leaves it open. Only an
open question is probed (as in the method): one extra day, hourly gates, the competing trees are the flat junction,
T + S* and every one-lateral change of S* (node_probe.hypotheses), orders chosen by eq. (15) with psi = 2000 CNY / 4.6.

Arms (paired: same loads and meter noise in every hour):
  passive   no order;
  greedy1   the draft's rule: one home per hour, caps 20 CNY per hour and 100 per day;
  greedy3   aggregated orders of up to 3 homes per hour, ranked by evidence per CNY, the same caps (N4's best arm);
  random3   random orders at as many homes in greedy3's hours;
  greedy6   up to 6 homes per hour with raised caps, 40 CNY per hour and 200 per day (more cost for more excitation);
  random6   random orders at as many homes in greedy6's hours, the same caps.
Homes that can respond: 40%, up to 3 kW either way (a battery or an EV charger through an aggregator); prices 1.2
CNY/kWh up, 4 CNY/kWh down; every tree's predicted voltages must stay in [0.96, 1.035] pu.

Settings varied (each with root lines of r = 0.004, 0.006, 0.008 ohm and controls):
  base         voltage noise 0.05% per reading, own load variation 0.10 (loads that move together);
  noisy        voltage noise 0.10% (a lower meter class);
  varied       own load variation 0.20 (more passive excitation).

Pilot (6 inputs, base setting, r = 0.003, 0.005, 0.008, seeds 61-62; not part of the results): at 0.003 ohm the root
line's true evidence was below zero (-2: with loads that move together there is nothing to find), at 0.005 about 7
and at 0.008 about 35; 5 of 6 were open after the history; greedy6 decided 2, greedy1 1, greedy3, random and passive
none. The levels were therefore moved to 0.004, 0.006 and 0.008 ohm.

Predictions written before the full run (after the pilot): aggregated orders decide more
root lines than passive operation and than random orders of the same cost, in every setting; raised caps decide more
again where the base caps run out; no arm decides a wrong line; noisy meters leave more open, varied loads fewer.

Run from topology_study:
    python -m topo.runs.node_probe_roots run --workers 8     # experiments/node_miqp/probe_roots.jsonl (resumable)
    python -m topo.runs.node_probe_roots summary
    python -m topo.runs.node_probe_roots run --settings base --r 0.005 --seeds 61 --out probe_roots_try.jsonl
"""
from __future__ import annotations
