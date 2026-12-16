# Follow-up on finite-sample identification

This analysis was prompted by the weakness of the closest-pair upper
bound on worst-case accuracy. The earlier 60.84% at 61 slots uses two
trees and ignores the other 4,081. Exploratory calculations with a common
flat-tree reference gave a much smaller ceiling. Preserve the original
designs, the AC data and the Gaussian assumptions. This is a mathematical
follow-up on the existing 48-trial schedules, not an independent test set.

* Assume independent equal-covariance Gaussian observations and the
  full set of 4,083 trees passing the historical endpoints. The latter
  holds in four of the sixteen N6 histories. Each feasible hypothesis
  includes its entire compatible parameter set. A correct decision is
  the declaration of exactly the true tree. Abstaining counts as failure.
* Put the flat trunk at 18 milliohms. Every group can choose the floor
  and its own trunk in 14–18 milliohms to reach its closest distance
  to this common flat distribution. Lower-bound the probability occupied
  by each possible declaration under the flat distribution. Their sum
  cannot exceed one. Include the flat tree itself. Solve for accuracy.
* Establish a necessary convex constraint on design weights at any
  requested success probability up to Phi(2). Relax availability, then
  prove a universal bound by averaging over candidate sizes. Also
  check a stronger bound using integer counts for the 66 two-lateral
  groups. Verify both with direct enumeration and conservative rounding.
* For every positive point in the slot sweep, use the recorded schedule.
  Compare the binary and many-tree upper bounds for 1, 60, 600 and
  2,146 samples per window. Compute a necessary sample count for 95%
  worst-case accuracy and a sufficient count for the declared rule with
  margin 4.6. For sufficiency sum separate tail probabilities per true
  tree using its actual pairwise distances. Retain the earlier coarser
  bounds for comparison. Preserve the distinction between upper bounds,
  sufficient conditions and measured success rates.
* Verify the formulas by a second implementation and repeat from a
  clean export. Add operating-point counts and root residuals to the
  test results. No new AC labels or changes of probe assignments enter
  this analysis.

The proof uses the hypothesis-testing converse idea of Polyanskiy,
Poor and Verdú. See [reading notes](READING.md).
