# Evidence and limits

## Inputs and decisions

The [input description](../joint/CHECKS.md) gives the two synthetic
histories, screening cap, units, per-action prices, control headroom,
extreme voltages, binary reference and replay draws. It also records a
different implementation used as an independent check. The current
algorithm and its iteration counts are described below.

The basic signal is a change in the squared source-to-terminal voltage
drop. Positive active load increases the drop. The power base is
200 kVA and the impedance base 0.8 ohm. The coefficient includes the
factor two. The fixed 3 kW step gives a normalized signal 0.00015 at
4 milliohms. The paired covariance includes source noise, even when
two remote meters report simultaneously. One reading pays for both
windows. K controls variance per window. It does not change the number
of trials or the hourly tariff. Both N and K are fixed across meters
when used. The main continuous relaxation allows fractions of trials
and real K. The integer checks use 48 whole trials and integer K.

The 192-hour histories use seeds 21 and 61 on flat trees. The earlier
N6 proposal and the fitting model come from Topo. No archived probe
purchase decision or success count enters the design. The six-home
menu has two actuators, three laterals and eight actions including
idle. The N6 menu has 12 laterals, 36 homes and 1,618 actions. The
proposed set is {0,1,3,9,10,11}, index mask 3595. Controls can use
{0,1,2,3,7,8,10}. The reporting caps and the third actuator in the
six-home counterexample are hypothetical changes to access.

Only one additional common branch is admitted at a known junction.
Unchanged laterals report. No device is moved. The proof of the
closed score uses positive disputed resistance, the checked trunk
endpoints and the specified pulse and transfer menu. The solver stops
if the required historical endpoints fail. The general quadratic
oracle remains available for comparison in [multi](../multi/experiment.py)
and [probe](../probe/oracle.py). The visibility result for all
memberships assumes all remote pulse readings are available.
All 120 actuator subsets for three through six laterals were checked.
For N6, another 26 candidate groups were checked against the original
score cap. They have no actuator and pass both endpoint tests, with
minimum slack above 58.34. These groups are outside the 14-label study.

## Which optimization is solved?

For one impedance pair used throughout a design the squared distance
in units of noise is $EKF_p(w)$, twice the worst-case total KL under
the fixed-covariance independent Gaussian model. The cost substitution
$x=Kw$ moves the unknown common precision inside $F_p$. Placing a
supporting hyperplane between closest Gaussian means gives a pairwise
test. Summing its one-sided normal tail bounds across rivals gives a
sufficient risk constraint. Every retained tree has its own row.
The continuous global bounds apply to this program.

For two trees the margins are both $Q^{-1}(0.05)$, so maximizing the
worst distance or KL gives the same design. In [the original game](../report/algorithm.tex)
the LP maximizes separation and its relaxation gives an upper bound.
The adverse convex QCQP supplies a feasible cut and a lower bound on
the value of a tested mix. The finite minimax reference dualizes only
the price-constrained simplex. In the present LP the objective minimizes
K. Relaxing constraints therefore gives a **lower** bound on K.

The sufficient program can be conservative. At (8,1) on six homes,
nine double pulses per actuator, twelve transfers and eighteen idle
trials need 134.57129 samples before rounding, under the sum of tails.
The separate [overlap calculation](../joint/notes/integer.tex) in
`baseline/summary.json`, `example.risk`, proves this plan works at
134 by counting overlapping losses more accurately. This distinction
also applies to the N6 integer claims. They optimize the stated
sufficient program only.

## One LP and two witnesses

[lp.py](lp.py) uses SciPy 1.15.3 with the bundled HiGHS 1.8.0,
feasibility tolerances 1e-9, a 30-second cap per call and at most
70 LP rounds. The LP rescales x by $E/(2u)^2$ and error allowances
by $1/\epsilon$. Costs use tenths of CNY. Symmetry is optional and
preserves actuation, proposed membership and restricted-reader status.
[problem.py](problem.py) checks every expanded action coefficient,
pair orientation and row multiplicity using a separate path calculation.
The fixed-plan checks in [joint.proof](../joint/proof.py) are reference
calculations, outside the iterative LP.

The raw numerical stopping test is a relative gap of 1e-6.
[bounds.py](bounds.py) checks the following facts independently.

1. The plan uses rational fractions. Recover exact perspective scores
   from integer action coefficients. Bound each normal tail above and
   every resource use exactly. Compute an upper sample requirement from
   the largest ratio of squared margin sum to score times E.
2. Use arbitrary nonnegative multipliers on the stored resource rows and
   on valid distance and tail tangents. Rebuild the rows using rational
   shifts, slopes, intercepts and outward enclosures from
   [normal](../joint/proof.py). Eliminate the allowances by charging the
   highest price per unit of risk in each row. This uses the row's true
   multiplicities.
3. A remaining margin coefficient need not vanish. Evaluate its adverse
   endpoint on an interval containing the entire optimal set, using
   $a\ge Q^{-1}(\epsilon)$ and $a^2\le EU\max A$. For tied margins add
   both coefficients first. The resulting inequality has a constant
   on one side and a linear combination of exposures on the other.
   Divide the constant by the largest exposure coefficient, including
   the normalization E. This supplies L even for imprecise LP weights.

The figures use running floating-point estimates. Final intervals
use the separate primal and dual witnesses. There were 28 main solves
and four additional pairing checks, with 3 to 11 LP rounds. All final
relative widths are below 1e-6, against the acceptance limit 3e-6.
In round 10 of the N6 joint problem with lateral 4 capped at four
reports, dual simplex returned model status Unknown. The same LP was
solved with HiGHS IPM. No test was dropped. Six original-set QCQP
checks with Clarabel returned three Solved and three AlmostSolved.
All six independently bounded intervals contained the analytic score
with maximum width below 5.86e-6. No claim of exact arithmetic rests on
these solver status codes. The four uncapped Joint intervals overlap
the previous independent bounds. The stationary six-home midpoint
mix removes sensitivity of its retuned K to the last LP digits.

## Access and whole trials

Each passive edit agrees with the proposal on all actions not reading
that lateral. A budget below the number of such edits therefore makes
a whole plan impossible. The limiting problem in the paper keeps all
ordinary matches simultaneously within each pair. It requires positive
other budgets, a finite menu including idle, compact impedance sets,
continuous signal differences and separability with the full menu.

For q=r and one or two additions, [examples.py](examples.py) gives
whole plans and small log score offsets. The margins equal
$d/2+(\xi_i-\xi_j)/d$. Normal tails are enclosed on all 91 comparisons.
For the mixture of edit signs and the triple, [pairing.py](pairing.py)
checks the extremal scores comparison by comparison on all 1,618
actions, then bounds K on the affected three or four labels. With
three readings and three edits there can be at most one paired trial.
The three possible pairings differ only by a relabeling of the ideal
four-label scores. A design pairing none has no larger score in any
comparison. All whole-plan upper bounds use the full 14 labels.

| Passive edits | Restricted cap | Lower requirement used | Whole K | CNY | Total reports |
|---|---:|---:|---:|---:|---:|
| +4 | 1 | >1561 | 1562 | 98.4 | 48 |
| +4,+5 | 2 | >1884 | 1885 | 91.2 | 44 |
| +4,-9 | 2 | >1927 | 1928 | 106.8 | 46 |
| +4,-9 forced together | 2 | >2217 | 2218 | 91.2 | 44 |
| +4,+5,+6 | 3 | >2108.95 | 2109 | 99.6 | 42 |

The LP optimum in the last row without integrality is approximately
2083.31. Rounding K alone gives 2084 and misses 25 samples. The two
joint readings for additions and the two separate readings for
opposite edits exploit the given common source covariance. Without
that covariance the pairing term in (14) would vanish.

## Where to inspect the numbers

Paths are relative to the top of the local reproducibility package.
The software record includes Python and solver versions. The numerical
kernels use one thread. Times are wall seconds from perf_counter.
`solver_s` covers LP construction, cuts, solves, retries and plan
repair. `check_s` covers witness generation and checking. Total study
time also covers history construction, direct comparisons and expansion
checks. No speed ranking is inferred from one run.

* `baseline/pair/` contains the toy problem, coincident case, two
  histories, three layouts, original minimax control and replay paths.
  The ±4.6 guarded AC comparison is separate from the 5% constraints.
  On the BC layout each policy costs 172.8 CNY. Both see the same
  1,000 paths on each simulated tree. Outcomes are 1,769 / 0 / 231
  correct / wrong / undecided versus 770 / 0 / 1,230 for the fitted
  point design. The flat case contributes 770 correct under each.
* `baseline/calculations.json.gz` and `baseline/summary.json` give the
  independent comparison. `baseline/policy.json` includes the two
  resource-face stationary points and marginal directions.
* `evidence/summary.json` contains the 14 primary rows, 28 continuous
  intervals, two whole schedules, two q=0 checks and analytic examples.
  `evidence/records.json.gz` has 53 source hashes, traces, rational
  witnesses, the N6 visibility check and six QCQP records.
* `evidence/pairing.json.gz` contains 55 hashes, four more continuous
  runs and three additional whole schedules including the forced pair.
  `rows[*].integer.order` indexes the uncompressed menu starting at 0.
  The forward margins precede reverse margins, in lexicographic order
  of unordered pairs, scaled by Q from `joint.proof`. To recover
  original fractions, expand `proof.plan.counts / WEIGHT` with the
  Panel used by the corresponding design. WEIGHT is in `multi.solve`.

## Reading and course connections

Comparisons use full-text sections, with locations in the
[binary](../READING.md), [multi-tree](../multi/READING.md) and
[joint](../joint/READING.md) reading records. For the additional
Cavraro and Kekatos paper on [graph algorithms](https://engineering.purdue.edu/~kekatos/papers/L-CSS-2018.pdf),
see Section V, Assumption 2 and Algorithm 2 on partial observations,
and Section VI, equation (18) on probing duration. These results
address noiseless recovery and estimation under partial access.
This project asks how acquiring readings at designated locations
affects finite per-candidate risk when the common line parameters are
uncertain. The comparison covers these papers and does not establish
a universal priority claim.

The Fall 2026 COMP9602 references are lecture 3 pp. 26–27 and
lecture 6 pp. 7–8 on perspectives and epigraphs, lectures 7–8 on
duality, lecture 9 pp. 7–10 on optimality conditions, and lecture 15
pp. 3–7 on cutting planes. The access limit and signed pairing bound
are derived in the report for this model. The LP and its checker
do not require a Farkas subroutine.
