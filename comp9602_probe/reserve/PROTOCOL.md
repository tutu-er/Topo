# What is worth keeping in reserve?

The earlier access study treats a list of alternative trees, split decision
margins and a union bound. Here an engineer fixes two anchor laterals.
If the extra segment exists, the pulse is on it and the reference is off
it. All other memberships may change at once. Retain absence of the
segment. The new reporting contract is a scalar difference of paired
squared-voltage changes, with a fresh reference sample for each record.
Ordinary records may be erased. After receipt confirmations the operator
can recover lost records from a buffer by spending previously booked
protected capacity. Only the locations of erasures inform this choice.
No noisy values inform selection. Each record counts once and erasures
are independent of the values. The same record can be retransmitted.

## Development choices

This is a worked example on synthetic data, not a blind validation.
Pilot calculations explored whole trials, fixed repair counts, different
noise profiles and a continuous allocation. The whole-trial pilot assumed
every target had at least as many reports as the loss limit. A bound
intended to exclude shorter lists was inconclusive on some profiles.
Use a metering contract in individual records, give protected capacity
an explicit price and *prove* when every such list has to be long enough.
Run the unrestricted concentration formula only when even the largest
allowed protected window cannot support a single target at 95% success.
Keep a counterexample outside that range. No general optimum will be
claimed for other reporting contracts.

* Use the inherited 192-hour cases small-21-0, small-21-6, n6-61-0 and
  n6-61-4. Select the first controllable lateral inside and outside the
  old proposal. Treat the anchor condition as an extra input. Check it
  against simulated labels only during validation. The principal case
  is n6-61-4, with three additions to the proposal. Fix the same noon
  forecast and 48 matched +3 kW load pulses. Price these separately
  from the hypothetical reporting costs. Screen the unchanged and
  perturbed states, all terminals and the entire engineering box.
* At the common broad score cap, check a witness for each membership
  at 4 milliohms with zero added reactance. Holding the old coefficients
  fixed can fail. Refit the old branches by bounded least squares
  and recompute the score on uncompressed readings. If a floor
  witness is missing, the product formula still gives an achievable
  guarantee for a subset but the exact minimax proof no longer follows.
* Target 0.95 success on the **whole membership vector**. Ordinary cost
  is one per record. Loss limits 0, 2000 and 4000 records illustrate
  three regimes, with at most 2000 credits for protected recovery.
  Include fixed protection with no feedback and allow the cost ratio
  to vary. Examine 2, 4 and 8 on identical meters. Check the structural
  result with unequal target noise ratios 1, 1.5 and 2 (3, 4 and 3
  targets). These choices, including the fault sizes and prices, are
  illustrative, not measurements from Topo.
* The matched-meter solver uses one scalar bisection. Independently
  solve the convex constraints for unequal meters and as a check on
  symmetry. Verify each optimum by a feasible design and nonnegative
  supporting-plane weights, using rational Gaussian enclosures.
  Require a relative gap at most 1e-6. Any integer plan must pass a
  fresh direct probability check and respect the protected cap.
  Compare small problems with exhaustive erasure and repair choices.
  Include a case violating the reference or the independent-noise
  assumptions. Use the previous short two-tree experiment for the
  original cost-controlled point-fit and AC comparison. Distinguish
  the new nonlinear replay from both that control and the proof.
* Keep source and input hashes, versions, settings, iteration traces,
  elapsed times, failed assumptions and exact commands. Generate the
  two documents from the checked records and recheck in a clean copy.
  Only the English IEEE-format report is intended for submission.

## Follow-up on sampling capacity

After the cost comparison, check whether its quotas actually fit a
limited sampling window. Keep all fitted inputs, loss limits, pulses
and prices. The fixed comparator can also retransmit missing records,
but must assign credits to targets in advance. Count fresh disjoint
time pairs per trial. Recovery uses cached values, so it consumes no
new time pair. Calculate the lowest whole rate under full sharing,
dedication and no recovery. For each, require an infeasible continuous
relaxation at one fewer slot and a feasible integer schedule at the
boundary. Also show a three-second sampling grid over one hour.
That grid is an illustration chosen after observing the 1,167-slot
plan. The rate boundaries are derived independently of this choice.
