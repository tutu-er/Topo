# Designing a probe and a decision for a target accuracy

## Question and comparison

The distance criterion at revision fbc45348 optimizes the most
confusable pair. The two different 96-slot constructions in that
edition had equal minimum distances and different finite-sample bounds.
Their incidence counts, coverage and replay results were known before
this follow-up. The design question here is how much measurement
precision is required for a 95% correct declaration on **every**
historically plausible tree. Both probe assignments and asymmetric
decision thresholds are decision variables. The statistical model is
conditional on the observed history, with the true tree and impedances
in the sets, predetermined interventions and independent Gaussian
paired measurements with the same covariance under every tree. All
failures include abstentions. A nonzero rejection margin is not required
in the new primary problem. Report its implications for omitted trees.

* Keep the 24 development histories, disjoint reporter and actuator
  roles, prices, 48 trial horizon, common cap, screening rules, and
  four by two resource grid from [the previous experiment](../multi/PROTOCOL.md).
  Use all 192 local designs. Keep the families fixed, even where the
  actual membership was missed. Use the four eligible full-list N6
  cases as a separate scale check. Count the twelve remaining full-list
  cases as structurally blind when the witnesses are present. The local
  and full lists answer different questions. The same access and
  membership pattern can produce identical normalized designs.
* Use real K (effective independent samples per window) for continuous
  design. With fractions w and exposures x=K w, solve for the least K
  such that the sum of Gaussian error tails against all rivals is at
  most 0.05 for each possible tree. Combine the two directional margins
  on each pair through its worst whitened separation. Examine 0.01
  and 0.10 as secondary error targets. Do not use AC outcomes to set
  resources, risk levels or candidate eligibility.
* Compare the original maximin-distance design, equal-threshold tests
  and the joint optimization. Apply optimized thresholds also to the
  distance designs to separate the contribution of the probe mix.
  Seek a bound for **every** distance-optimal design on the same menu
  to exclude solver tie breaking. Compare optimized normal-tail
  requirements with a simple worst-pair union bound and the previous
  positive rejection guard only when labeled. Do not present a reduction
  in a sufficient bound as a reduction in the unknown optimal error.
* Separate three questions. Is the convex sufficient program solved
  to a known tolerance? What lower bound on the samples of *any* rule
  follows from considering tree subgraphs of the comparison graph?
  How do feasible 48-trial schedules perform on nonlinear AC data?
  Use the same data, screen and objective on both sides of each
  optimization comparison. Rounding and replay do not certify the
  continuous optimum.

## Intended checks

1. Verify the common least-favorable representatives simultaneously
   for all pairs. Check the analytic reduction against an original-set
   solve. Recover the binary answer and a hand-checkable asymmetric
   example. Check equality of orbit and unreduced calculations and
   every resource inequality.
2. Derive the convex program, threshold balance equations, a search
   over exposure or design fractions and a global supporting bound
   valid for imperfect inner solves. Test an independently modeled
   reference and reconstruct primal and dual bounds from saved data.
   Target relative width at most 0.1% on the local continuous grid.
   Retain any weaker intervals, numerical failures and time limits.
   Check the star and tree necessary conditions separately from the
   sufficient all-pairs condition.
3. Measure paired computation times with single-thread linear algebra,
   reporting what enters each timing. For representative designs show
   convergence, active resource prices, the gap to the statistical
   converse and changes to physical assignments. Include a case with
   little or no improvement.
4. Produce feasible integer schedules at b=3.6 CNY and k=1,2. Compare
   to the original 48-trial plans on the same resource domain. For
   a secondary fixed-K AC replay use fresh paired meter noise paths
   shared by policies and operating points K=60 and K=600, separating
   histories with an omitted true tree. Retain the earlier experiment
   and its unfavorable outcomes. Include a matched Gaussian check at
   a design precision, keeping conditional probabilities distinct
   from AC observations.
5. Use a fresh export to reproduce numerical results and regenerate
   the report figures. Log software versions, inputs, feasibility,
   times, failures, tests, and deviations. Preserve the earlier
   submissions separately. This follow-up uses simulated feeders,
   with no prospective field evaluation or global priority claim.
