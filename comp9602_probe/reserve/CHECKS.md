# What the bounds cover

## Observation model and two decisions

The action is fixed. A supplies a 3 kW step for one hour on each of
48 repetitions of the same paired experiment. Read only one time-matched
contrast per record. Each comparison takes two readings on the target
and two on C at disjoint pre/post times. The reference is the same
physical device, with different noise draws. The 48 pulses and trial
bill are fixed. Allocations are metering volumes accumulated across the
pulses. They can vary independently of the number of trials.

Ordinary volume and recovery rights cost 1 and p per unit. Both are
purchased before the delivery report. Every retransmission restores
exactly one erased record. Retransmissions cannot fail, starting
data are buffered, timestamps allow matching and the gateway sees the
loss pattern before choosing recoveries. No second measurement of
a recovered record is credited. Tariffs, capacity and loss limits
are experimental assumptions. The fixed comparator has the same
buffer but dedicates each credit to a particular stream in advance.
If any ordinary list is shorter than L, wiping it leaves less than
the single-bit requirement. Otherwise all losses may hit one site.
Buying one more ordinary record at that site in place of a dedicated
credit weakly improves every vertex without increasing cost. This
conversion can require more fresh samples, so it applies to the
cost comparison when the sampling window is unrestricted.

The broad history gate and engineering bounds come from the binary
control. The reference score is the better of the two fits on the
archived proposal and flat feeder. The box uses 60/30 milliohms for
old R/X maxima and 4 to 16 / 0 to 8 on the new edge. The 4 milliohm
floor specifies detectable lines. It is a scenario parameter, not an
estimate. For each membership calculate a feasible witness at 4/0,
using the full historical residual and one extra line penalty.
The output files store the old-branch coefficients in the order of
`probe.model.build(inputs,4).trees[0].family`, first resistance, then
reactance. The fixed added coefficients are 0.01 and zero after scaling.

## Checks and decisions that could have changed the conclusion

1. An initial whole-trial experiment with a limited number of successful
   replacements could not rule out a short list for every scenario.
   The report uses individual records and proves a sufficient
   cap condition. With the two short lists (2600,5000) and 3000 credits
   the illegal concentration bound predicts 92.03% against an attainable
   95.60%. The program rejects inputs outside its established range.
2. On N6 with the extra line, 500 positive-word or flat witnesses miss
   the broad threshold if the original coefficients are frozen. Simply
   clipping an unconstrained refit was also insufficient. Bounded least
   squares on the original columns gives 1024/1024 feasible witnesses.
   A second audit on the 1023 negative words plus the same flat label
   supports the unknown-reference experiment. Both signed alternatives
   on the flat six-home history also pass the gate. A nonzero
   unactuated group explains the zero contrast in the blind-pair test.
3. An initial outer approximation linearized complete risk rows. On the
   ten-target zero-loss controls it failed to close the gap in 120
   iterations. Separating the 2r scalar epigraphs removes this issue.
   The final implementation uses dual simplex with 1e-9 primal and dual
   tolerances and 30 seconds per LP. An unknown numerical status allows
   one interior-point retry of the identical LP. No retry was needed.
   The maximum iteration counts are 70 scalar steps and 80 LP rounds.
   The measured seconds in `solutions.json.gz` cover those routines
   only. Offline screening, validation and certificates are separate.
4. A lower bound uses any nonnegative combination of valid tangents,
   rounded outwards and normalized to keep every ordinary coefficient
   at most one. If the reserve coefficient exceeds p, charge the
   difference at the cap. A feasible upper witness rounds the reserve
   upward to a millionth of a record, clips at U and adds two
   millionths beyond the rounded ordinary volumes. It is verified at
   every vertex by multiplying lower normal probabilities. The normal
   integral and density enclosures use the earlier rational series.
   Negative logarithms use positive terms in the tail probability and
   a geometric remainder for the upper endpoint. These checks address
   the decision model once the physical inputs are fixed. The history
   fits themselves are numerical with large reported score margins.
5. For an integer candidate at a matched site the proof evaluates a
   supporting inequality at the rounded center, retaining its exact
   intercept, including any slack. Rational slopes and intercepts make
   the test valid even away from a binding point. Within one period
   of reserves, the strongest endpoint in each class for a potential
   counterexample is checked. At price 8, budget 65399 is excluded with
   surplus above 0.19. All eight matched integer plans are certified.
   Four heterogeneous plans are feasible roundings. Their continuous
   certificates do not imply exact integer optimality.
6. The signed extension retains a fixed pulse at A, admits C on either
   side, and never assumes that a sign is known in advance. Adding
   ceil(log(2)/c) records suffices for every stream independently.
   Additional records use fresh disjoint windows. Uniformly paying
   this overhead is an upper bound. The lower bound uses the original
   set of maps. The union of the two signed families shares its flat
   label. Mixed decisions count as failures.
7. Four nonlinear checks use the measured data model of the locked
   simulator, one preassigned first shortest stream with 4000 erasures,
   and seeds [20261217, feeder seed, homes, extra milliohms]. AC cases
   do not select the plan. The simulator parameters and membership pass
   the separate score checks in all four examples. Independent paths
   within a case vary magnitude noise, with fixed operating point and
   meter gains. The independent Gaussian design omits these fixed
   gains. Different gains, drift between windows, loss depending on
   voltage, or reusing exactly one C reading can invalidate its risk.
   With a shared reference the covariance between two contrasts would
   include both reference errors. The product proof would need revision.

## Comparing feasible sampling rates

Let the gateway have K fresh, disjoint time pairs per trial. Aggregate
quota at most 48K is necessary and sufficient to schedule the records.
The first part follows by counting. The cyclic schedule in feeder.py
has column sums differing by at most one, proving sufficiency. The
three-second illustration assumes a one-hour baseline and one-hour
perturbed window. It requires independent noise even at this spacing.

If each meter has preassigned credits, the residual erasure is the
positive part of the erasures minus its credits. Its risk is convex
in the erasure vector. Each worst case can concentrate all losses in
one stream. The resulting constraints are jointly convex in quotas
and credits. Averaging over permutations shows that with equal meters
the best real allocation uses equal quotas and equal credit shares.
With 2,000 credits this restores 200 on the damaged stream for a
dedicated plan and 2,000 for a pool.

| Access | Minimum K | Best equal quota at K − 1 | Upper success there | Feasible whole quota at K | Lower success there |
| --- | ---: | ---: | ---: | ---: | ---: |
| None | 1,363 | 6,537.6 | 0.949919 | 6,542 | 0.950084 |
| Preassigned | 1,334 | 6,398.4 | 0.949922 | 6,403 | 0.950094 |
| Pooled | 1,142 | 5,476.8 | 0.949915 | 5,481 | 0.950065 |

At K = 1,200 a full schedule has 5,760 records per target. The
preassigned relaxation has success at most 0.918577. With a pool,
1,307 credits give at most 0.949997. With 1,308 credits the same
schedule guarantees at least 0.950013 at a price-four total of 62,832.
The optimal total of 62,697 uses 371 more credits but 1,619 fewer
ordinary records. This distinguishes the minimum reserve at a fixed
sampling rate from the least expensive combination. The figures in
this section are rounded outwards. The full bounds and counts are
in `evidence/summary.json` under `aux.sampling`.

## Finding records in the local ZIP

* `evidence/summary.json` has the 12 settings, intervals, integer
  counts, witness summaries, signed extension and shorter-list failure.
  `evidence/solutions.json.gz` holds traces, centers and supporting
  prices. Trace entries are lower and upper costs followed by residual
  loss and price for bisection, or maximum violation and simplex
  iterations for each LP. All physical input files are hashed.
* `evidence/*.json.gz` named after feeders contain the complete
  history witness matrices, current and proposed membership, voltage
  screens, integer schedules and AC decisions. Target columns have the
  order in `network.targets`. The last volume in a plan is the shared
  reserve. The loss pattern is independent of the measured values.
* `baseline/pair` retains the original absolute-gap cutting-plane
  program, its independent dual reference, zero-signal check, six
  budget-matched designs and paired AC outcomes. The B,C pair uses
  60 samples per window. The log likelihood ratio is based on the
  nearest feasible Gaussian means, with absolute guard 4.6.
  `baseline/policy.json` retains the two fractions explained in
  the guide. The older controls have different observation contracts.
  Their raw objective values cannot be compared to packet costs.
* `baseline/pair/toy.json` contains the original scalar example.
  The synthetic two-action quadratic gives 0.25 at equal weights and
  the coincident-response case gives zero. Both are enclosed by the
  reported bounds.
