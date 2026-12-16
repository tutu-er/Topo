# Joint probe and meter scheduling | 16 December 2026

## Why extend the fixed pair

The earlier release at c4decd47 tested the flat junction against one
proposed group. In five of the eight N6 positive cases the proposal
missed the simulated group. All 260 primary optima also agreed with a
simple geometric formula to numerical tolerance. Keep those tests as the
binary baseline. This extension asks how to distribute paid actions AND
a limited number of synchronized remote readings when the proposed
membership can be wrong.

This is a development comparison on the same archive. Its simulated
labels were seen in the first study. Before this protocol we inspected
the available devices, the sizes of the misses, and the feasible trunk
ranges at the resistance floor for the small seed 21 and N6 seeds 61, 62
and 68. Those checks motivate testing a common interval. Do not use
labels, future noise, true line parameters or AC voltages to optimize a
schedule. Keep post-protocol corrections and unsuccessful cases visible.

## Inputs, actions and resources

* Use the exact locked Topo inputs, history models, original score,
  fixed noon operating point, boxes, noise model, tariff and device
  headroom documented in ../PROTOCOL.md. Use all eight six-home histories
  and all sixteen N6 histories from the recorded grid. No threshold or
  membership selection based on replay outcomes.
* Retain the original broad historical cap from the two initial fits,
  including the 4 milliohm target. Apply that same numerical cap to
  every new candidate in that history. The small family is flat plus
  each possible two-lateral group. The N6 local family is flat, the
  archived proposal and each valid one-lateral change, with 2 to d-1
  members among d laterals. This follows Topo's local rival construction
  without rescanning. Record any group eliminated by its fit.
* A single action increases a participating home by 3 kW. A transfer
  increases one and reduces another by 3 kW. Use the first eligible
  home on each lateral and take the lower index as the positive leg
  of each transfer. Report the first terminal on one or two other
  laterals, excluding both powered laterals. Idle costs nothing and
  uses no remote channel. A reading slot means one remote meter's pair
  of windows, each with K readings. The source is always available.
  The original study allowed a powered lateral to report. The new
  remote-only menu avoids its unknown service and lateral drops.
* Check each distinct physical intervention, including idle, on both
  resources and lossless transformer load. Use exact endpoint envelopes
  over the engineering boxes at all terminals and check the source.
  A pass over the superset proves a pass over every historical set.
  Resolve a failed sufficient test on the tighter sets or disclose it.
  Check all buses and apparent power in a separate AC simulation.
* Average CNY budgets are 1.8, 3.6, 8 and 15.6. Average reading budgets
  are 1 and 2, with an instantaneous maximum of 2. One slot on average
  permits two reporters in half the windows. Use the full crossing.
  A plan is a continuous design before mapping to N=48 trials.

## Theoretical tests and solution

* For a shared line at the resistance floor, seek two compatible
  impedance vectors for every local candidate with the trunk at 14
  and 18 milliohms. These settings straddle the 16 milliohm trunk rating.
  Their convex combinations can realize every required normalized trunk
  shift in [-1,1]. Check the compressed cones and boxes with integer
  arithmetic. If a common interval is unavailable at these two settings,
  search for another one by support optimization. If there is none, keep
  the projected score as a lower bound only and check the full problem
  separately. Include the earlier long-history case as a stress test.
* Test the closed-form worst distance derived by eliminating the trunk
  difference. Optimize the minimum over ALL candidate pairs. Use a
  cutting-plane LP with simultaneous separating cuts and exact checks
  of the returned allocation and LP dual. Target 2e-7 in units of G,
  the information of one ideal transfer observed at one remote meter.
  Cap at 150 iterations, retain timing, failures, bounds and witnesses.
  Independently solve a finite second-order cone model, check a subset
  of full history QCQPs and compare with the three-edge toy optimum.
  Probe the invalid exchange of minimization over a discrete pair and
  maximization over the design in that toy.
* Compare with the finite maximin LP obtained by keeping one fitted
  impedance per candidate, with a design for just the flat and proposed
  trees, and with balanced cheap probing. Use identical menus, costs,
  data and reading limits for every comparison. Apply deterministic
  nearest-count rounding under both resource caps. Keep the rounded
  plans and the true robust values even when zero. A separately labelled
  local improvement may be examined if rounding is destructive. Never
  interpret the continuous certificate as an integer certificate.
* Under complete participation, test the formula for all proper groups,
  flat included. Use small exhaustive instances and the 12-lateral case.
  Check the history conditions for the extremal pairs actually needed
  by the upper bound. Separately record which real N6 actuator layouts
  leave two or more laterals unpowered. For the 12-lateral integer
  problem test the predicted 61-slot threshold at N=48 and 172.8 CNY.
  Attempt a five-cycle construction using only eligible actuators. Check
  every signature over flat and all 4,082 groups. Count separately the
  virtual all-equipped and the actual resource cases. This is a test of
  positive separation, not of a prescribed statistical success rate.

## Replay

Use fresh streams keyed by 20261216 and 9602, shared across policies,
with 1,000 noise paths per history at the default b=3.6 and both
reading budgets. Include b=15.6 with two slots. Use K=60 and compare
K=1 and K=600 as hypothetical effective independent sample counts.
The primary declaration requires winning every closest-pair comparison
against the other hypotheses by more than 4.6. Otherwise abstain.
A zero-distance pair ties. Also record strict wins at threshold zero
as a secondary outcome. Report right, wrong and open counts only for
covered groupings and report declarations when the true grouping is
absent separately. Report coverage of the physical impedance separately
from membership of the actual topology. Retain both failed and successful
results. A new draw of meter errors does not create a new feeder.
