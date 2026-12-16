# Fixed-pair probe experiment | 2026-12-16

## Question and scope

Which metered branches and paid actions can resolve one disputed common
segment when each connection can refit its impedances to the same history?
Compare a continuous maximin design with a design that freezes each fit.
The experiment uses synthetic balanced feeders. It does not search for a
whole tree. The 48 hourly order problems in Topo have a different objective.

The case grid and evaluation rules below precede the new numerical runs.
The archived N6 summary, starting lines and historical gains have been
inspected. The archive is development material, not a blind test.
Keep any amendments and numerical failures alongside the results.

## Fixed inputs

* Use Topo 65a72617c7cb2cd28b4e9846888ee585bdc62353, the specified node
  study, not a moving remote tip. Reuse its support ordering, AC simulator,
  meter errors, history transformation, penalty, 12:00 forecast, tariffs
  and N6 participant generator. Check against the archived starts and the
  original bounded fitter on the original [0,2] box before imposing the
  new engineering bounds. Retain the joint residual constraint in every
  safety screen, comparison and reference problem.
* First check a scalar two-action problem with a known solution and a
  coincident-response control. Start the feeder runs with the first small
  absent/present pair. Then run all small cases and the archived sample.
* Small: three known laterals A,B,C of two homes each. Candidate H1 adds
  one segment feeding A and B. Seeds 21-24, each with zero and 6 milliohm
  simulation variants, 192 hours and N6 base variability and voltage noise.
  These are fresh uses of the generator. Use the first terminal of each
  lateral. A and C have independent bidirectional 3 kW devices.
* N6: take **all** base-setting seeds 61-68 at 0 and 4 milliohms. The
  16 starting questions were open among many alternative unions. Use
  only the archived starting line as H1 and the contracted tree as H0.
  Choose the lowest participating terminal inside (A) and outside (C),
  and the first terminal on a different inside lateral (B). Keep cases
  with missing resources, infeasible sets or a missed true union visible.
  Simulation labels, true impedances, future loads and replay noise are
  unavailable to the planner. Do not count missed unions as correct
  binary decisions.
* Model active demand as positive. Base 0.4 kV, 0.2 MVA. Historical
  fits are box-constrained least squares. Use 60 and 30 milliohms as
  R and X ceilings, leaving room above the generator's 50 and 20
  milliohm lateral maxima. For the short disputed line use the 16 and 8
  milliohm trunk ratings as ceilings. Target at least 4 milliohms of
  resistance (smallest positive N6 level). Vary this floor on small seed
  21 over 0, 2, 4 and 6 milliohms. At zero check a common witness.
* Use the better of the two constrained scores as reference. Compare
  Topo's decision tolerance 4.6 to a deliberately broader allowance of
  one extra line charge plus half the 95th percentile of a chi-square
  with the dimension of H1. The latter is a scale for the cost of
  refitting in ideal Gaussian regression. Neither tolerance has a
  calibrated coverage interpretation here. Use the broad sets for the
  main small comparison. Record both on N6 and for the small controls.
* At the same-hour historical mean, screen idle, +3 kW at A, +3 kW at C,
  and a balanced +3 at A with -3 at C. The last device may export.
  A window is independently reset. Charge only the hour of intervention
  at 1.2/4 CNY per added/removed kWh. No consecutive state constraints.
  Test terminal squared-voltage extrema over both sets, including the
  baseline, against [0.96,1.035] pu with the Topo noise buffer. Use the
  absolute linear prediction at the specified physical loads. Verify
  apparent transformer load (200 kVA, lossless screen) and also check
  the corresponding AC states. Exclude failed actions before design.
* Read B alone, B with C, or all three on the small grid. Compare B and
  B,C on N6. Use 48 pairs. Budgets per trial in CNY are 1.8, 3.6,
  5, 8, and 15.6 in the small main grid, 3.6 in the additional cases.
  A reading window averages 60 independent noisy samples at a fixed
  load, a hypothetical faster meter. Repeat the comparison with one
  sample at 3.6. The common source contributes to covariance.

## Algorithms and evaluation

1. Start with the constrained fit. Solve restricted LPs with HiGHS.
   Use repaired LP dual upper bounds and fixed-weight convex quadratic
   subproblems with conic history constraints. Validate feasible cuts,
   use dual lower bounds including stationarity residuals, retain the
   best feasible design, stop at absolute gap 1e-6 per pair or 150
   iterations. Log every iteration and any solver failure. Compare
   against an independently modelled minimax/budget-dual program.
2. Solve the one-scenario LP at the fitted impedances for the point
   policy. Use the same budget, menu, history, worst-case evaluator and
   rounding rule. Round to the nearest feasible count vector in squared
   Euclidean distance, ties by lower spend then lexicographic order.
   Re-evaluate both continuous and integer designs. A continuous bound
   does not certify integer optimality.
3. Freeze the designs. For each rounded plan use the same decision rule:
   the log likelihood contrast of the closest joint response pair under
   the design covariance. Choose H1 above 4.6, H0 below -4.6 and abstain
   otherwise, including coincident responses. Run 1,000 independent noise
   paths per setting with common random numbers across policies. Use
   Topo AC power flow, the fixed meter gains, independent multiplicative
   errors on baseline and perturbed magnitudes, shared source readings
   and fresh streams keyed by 20261216. Check the exact physical
   coefficients against the sets after planning. Count right/wrong/open
   on covered topologies and record choices separately on mismatches.
   Distinguish noisy Monte Carlo repeats from independent feeders.
4. Record versions, hashes, measured wall times, solver tolerances,
   certificate intervals, raw counts and statuses. Re-run the recorded
   commands before delivery. Validate report numbers from the retained
   run, compile and inspect all PDF pages.

### Diagnostic addendum before the grid run

The first six-home pair showed an overlap under a single fitted-optimal
action. The primary closest-pair rule then abstains for every path. To
separate the effect of the allocation from the choice of decision rule,
also score both plans at their two historical fits on the **same** AC
observations. This is an exploratory check, never used to select plans,
budgets, meters or thresholds. Keep the original closest-pair analysis
primary. The numerical tie rule abstains for total separation below 1e-8.
Check a proposed analytical upper witness against each actual history
constraint. A failed witness test does not rule out other witnesses.

### Numerical addendum after the first small grid

On seed 21 with a 6 milliohm simulation and a zero design floor, three
Clarabel-only separation runs reached 150 iterations even though the model
audit had already exhibited identical responses. The remaining gaps were
1.013e-6, 2.030e-6 and 2.793e-6. The development runs remain archived.
Use that explicit common pair when it passes the exact box, history and
all-action zero tests. Its zero vector of cone multipliers certifies zero
for every design. The initial fitted cut and the independent reference are
unchanged. In an exact tie on the best lower bound, keep the cheaper plan.
The stopping tolerance and iteration limit are unchanged.
