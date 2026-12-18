# Evidence for the two-probe experiment

From the directory containing `silent/`, run `python -m silent.study rerun`,
then `python -m silent.paper rerun` to rebuild the graphics and the numbers.
The study writes timing to a separate file. It measures one call to
`solve` for each input. It excludes data, rational checks, references and plotting.
The number of bisections is the machine-independent performance measure.

* `summary.csv` reports eight settings. Energies are divided by the
  contrast variance cap. The nominal plan applies the same signal at every
  interior meter and still gets the best decision rule for its actual uncertainty.
  The fixed pair uses the explicit balanced contrast with the wide-case
  energy split, also with a fresh optimal detector for every row.
  The column `saving_pct` uses the better of those two fixed inputs.
  `single` optimizes the probe and the test over all single trials.
  `saved_vs_single_pct` uses this stronger benchmark, with numerical
  zeros reported as 0. Three single-trial values reach the unrestricted
  optimum at the displayed precision, four use disjoint supports, and
  the ten-home 7.5% case uses a one-variable ratio bound. See `single.py`.
  The main method takes no halvings on four common levels and one
  endpoint. The other three cost 34, 35 and 35 halvings.
* `designs.json` gives probes, detectors, independently fitted distances,
  decision probabilities and adverse laws. `unit_probe` has unit energy.
  `decision.probe` is scaled to meet the target at noise scale one.
  The conditional errors for the two adverse laws include the private draw.
  `one_trial` stores the separate energy interval, squared gap, unit
  factors and direct least-squares refit for each one-trial comparator.
* `trace.csv` starts with the initial bracket at step zero. Distance and energy
  bounds use outward rounding. `energy_lower` and `energy_upper` use the best
  bounds through each step. Some costs for earlier steps are loose.
* `history.json` contains the 40 corner checks, the zero-floor overlap and
  two endpoints of a feasible segment with a known source-voltage offset.
  The key `common_offset_known_slacks` leaves the main trunk resistance
  unknown. A direct observation of the entire trunk drop changes the model.
* `decision.json` compares the two tests at means −2 and 2, variance at most one.
  A 481-point distribution LP puts mass on the two contact points for the
  private rule. With a hard threshold that declares zero on ties,
  the positive class reaches 20% and the negative class reaches about
  19.22% on this grid. The worst of the two is 20%. The analytical
  proof covers the entire real line.
* `environment.json` records normalized input hashes and software versions.
  Across two primary runs, all six files agreed byte for byte.

## Numerical exceptions and independent checks

All 24 primary conic solves reported `optimal` with tolerances of 1e-8.
In a separate `python -m silent.study rerun-tight --strict` run at 1e-9,
Clarabel returned `optimal_inaccurate` twice. The nuclear-norm program for
ten homes at 5% differed from the constructed unit gap by about 3.24e-9.
The spectral history program for ten homes without extra calibration
differed by about 5e-11. The conic objectives serve only as cross-checks.
The reported enclosures instead use rational witnesses checked at every
iteration against the input boxes and the inner history box.

A development check exposed an unstable zero slope when two upper bounds
differed by one floating-point step at a repeated singular value. The
largest component of the support vector equals the tied-set slope in
exact arithmetic. Using that component and checking the recovered gap
resolves the case. `test_coincident_singular_values` keeps it in the suite.
