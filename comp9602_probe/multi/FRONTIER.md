# Follow-up on the number of readings

This is an additional analysis after the 61- and 96-slot constructions
were validated. The fixed binary and local experiments remain unchanged.
The original N6 histories, the price limit of CNY 172.8 and the horizon
of 48 trials are fixed. A slot means a pair of windows at one remote
meter. A pulse may have one or two slots, as may a transfer.

* Keep all 16 N6 histories in the access count. In each of the four with
  at least 11 actuators, check all 4,083 possible trees by the original
  bounded fit and both trunk endpoints. Record failure of the historical
  cap separately from failure of the sufficient interval condition.
  A preliminary test with the old flat-tree parameters held fixed and
  a floor-resistance branch added passed both endpoint tests through
  group size four. It frequently failed on larger groups. The full test
  refits the historical nuisance parameters. No change of threshold or
  reselection of histories is allowed.
* For each integer slot limit from 0 through 96, bound the normalized
  optimum from above using the counts of pulses, transfers, readings
  and unanchored components. The proposed additional upper bounds can
  require four-lateral groups, so verify their historical premise. Keep
  a numerical gap if one remains. Generate feasible schedules without
  relying on simulation labels.
* Check each positive construction against all 8,333,403 unordered pairs
  of candidate trees, including those the history might rule out. A
  minimum over this larger family and the projected nuisance range gives
  a lower bound. An upper bound uses only explicitly witnessed trees.
  Cross-check the minimum by a second implementation and repeat on a
  clean export. Reuse a single relabeling only when all 11 required
  actuators are available and the full physical menu was screened.
* Use these controls to distinguish the first positive gap from the
  practically useful gain at the next reading. Retain the Gaussian
  accuracy limits and the AC findings of the original experiment.
