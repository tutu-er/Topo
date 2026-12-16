# Validation record

## 1. History, units and screening

Run from this folder in the environment in requirements.txt.

    python -B prepare.py
    python -B -m pytest -q tests/test_model.py
    python -B -m probe.audit --legacy --out runs/development/audit.json

The optional --legacy cross-check invokes the original Gurobi-backed
Fitter. Without this flag both constrained fits and old-box fits use SciPy.
The GUI, unversioned working files and remote branch tip are never inputs.
The same 19 inputs were recovered from Git and from the specified checkout
with matching SHA-256 digests after LF normalization.

Development check: four tests passed. The six model settings comprised seed
21 with and without the segment at floors 0 and 4 milliohms, plus N6 seed
61 at 0 and 4 milliohms physical resistance with floor 4. At the original
bounds the largest absolute score difference from Topo over 12 fits was
7.74e-12 or less. The two archived gains agreed within 1.84e-11. The
maximum absolute entry difference from the fitted active sensitivity was
5.56e-17 or less. The active step of 3 kW is 0.015 pu. A 4 milliohm segment
contributes 0.010 to the model coefficient and 0.00015 pu squared to the
cross-lateral contrast. Both zero-floor controls admitted one pair of
parameters giving exactly zero discrepancy at all six terminals on all
four actions.

All 24 individual action checks (six menus, four actions each) passed
at the broad caps. Among 1,536 scalar voltage optimizations, 1,138 had status
Solved and 398 AlmostSolved. An independently checked interval enclosed each
extremum within 1.61e-12 pu squared, so no acceptance relied on that status.
The enclosing band across these six settings was [1.00425, 1.02144] pu.
The tight 4.6 gate rejected the positive-floor small pair. The archive's
N6 seed 61 positive starting union missed the simulated group. Neither
category is counted as a successful discrimination.

## 2. Solver, schedules and replay

    python -B -m probe.run --suite pair --legacy --out runs/pair
    python -B -m probe.run --suite all --legacy --out runs/grid
    python -B verify.py runs/grid
    python -B -m pytest -q

All 12 unit tests passed on the stage-two implementation. The scalar game
enclosed 0.25 in [0.2499999395, 0.2500004760] after 11 iterations.
Both pure actions had upper bounds below 3e-11. The overlap control had
upper bound 2.97e-11 or less. The first small grid's three stalled
zero-floor runs and resolution are documented in PROTOCOL.md.

The corrected grid covered 24 histories, 54 history/floor checks and
260 designs. Fourteen checks excluded one candidate by score, two lacked
one participating device and 38 passed. All 1,414 LP/separation iterations
were checked from stored witnesses. The maximum terminal game gap was
9.957e-7 or less. The separately formulated reference had 227 optimal
and 33 optimal_inaccurate statuses. The raw reference values missed the
cutting intervals by at most 2.92e-10. The upper bound obtained by
repairing its scenario and intercept exceeded the constructive formula
by at most 8.97e-10. No reference status was used to stop cutting.

The recorded checks cover all 14,688 terminal extrema and 152 AC states.
All saved scores were regenerated from the two policies and two detectors
over 1,000 paths per setting. This checks reproducibility under the model,
not independence across settings. A single feeder supplies all those
paths, layouts and budgets for its history. The evaluation does not infer
population success from the number of noise draws.

## 3. History sensitivity

    python -B stress.py --out runs/stress.json
    python -B stress.py --out runs/stress-repeat.json --compare runs/stress.json

The first validation attempt encountered an array comparison in the
certificate reader. Using elementwise equality for stored lists and
in-memory arrays fixed the check. Both complete runs then agreed on all
eight settings, plans, bounds and decisions. Thirteen tests passed after
adding a check of the historical prefixes, supported trunk range and
coverage. The two 3,072-hour cases are a counterexample to extrapolating
the equal split. Their physical parameters exceed the score caps by
27.61 and 30.54 units even though both topologies pass the historical
fit gate. No rule was retuned to fix this.

## 4. Independent implementation check

    python -B independent.py runs/grid --stress runs/stress.json --out runs/independent.json

This optional check requires a Gurobi licence that covers the expanded
quadratic models. It re-forms each score from the original Topo Gram
matrix, uses milliohms as variables, sums path memberships directly,
and inverts the rank-one noise correction analytically. It never uses
the separation model, its matrix of whitened differences, or its cuts.

The first unscaled Gram formulation stopped suboptimally on four long
history settings, with deviations up to 1.79e-4. Explicit residual
variables and a column-scaled Cholesky factor resolved that issue.
On the full grid the first scaled attempt gave 252 optimal statuses,
11 suboptimal and 5 numerical failures. The recorded status-driven
retry policy changes numeric focus and presolve and uses barrier
tolerances 1e-9 then 1e-8. Fifteen cases needed one retry and one needed
two. All 268 eventually reported optimal. The largest distance outside
the cutting interval was below 1.55e-8. The primary interval check is
independent of these numerical statuses. Both preliminary result files
and all final retries are retained in the local experiment archive.

## 5. Matched power-flow control

    python -B -m pytest -q
    python -B stress.py --linear --out runs/control.json
    python -B independent.py runs/grid --stress runs/stress.json --control runs/control.json --out runs/check276.json

All 15 tests passed. The linear controls reproduce the meter streams and
the expected gain-free shared drop at the four inside terminals. Both
short and long controls contain their physical impedance. The lower
endpoint of the trunk difference moves from about -4.99 to -1.28
milliohms for either simulated topology. At a floor of 4 milliohms that
crosses the sufficient threshold -2 for buying only the A step with a
B-only readout. The same change of plan occurs with AC and linear
historical voltages. All eight new reference solves agree to within
the original tolerance. The maximum Gurobi distance outside the
intervals over all 276 settings remains below 1.55e-8.

## 6. Reproduction and additional checks

The archived grid and both follow-ups were run from an export of
d616517ec2e333f96d21934983aafa4ed6c68e64. A second grid compared the
screens and all 260 designs, including the schedules and the two sets
of AC decisions. The largest difference in bounds or reference values
was zero. Both follow-ups reproduced their histories, plans, bounds and
primary decisions. The final primary run took 114.74 s, including data
construction, the old fitter audit, screening, solving, AC replay and
logging. Separate verification, follow-ups, the direct Gurobi comparison
and typesetting are outside that time.

After seeing the screen times we checked whether any action required
the tighter history constraints to pass the voltage test. This additional
calculation did not change any menu, design, decision rule or reported
timing. Starting from the original noon readings, box_check.py sums
power on each path and takes the lower or upper coefficient on every
branch according to the flow sign. It uses rational arithmetic for
means, signed actions, engineering limits and voltage comparisons.
The 14,688 box extrema enclosed the corresponding conic endpoints up
to 1e-10 pu squared of outward rounding. Terminal magnitudes stayed in
[0.9790, 1.0237] pu, at least 0.0101 pu inside the buffered limits.
The source, devices, prices and capacities also passed. This
conservative check can accept actions cheaply at these operating points.
A box violation alone would call for the tighter conic test.

Two new tests cover reverse active flows, the noon average and reactive
flows. All 17 tests passed. After a clean build, check_pdf.py checks
class and log messages, numbering, the 10 generated table rows, fonts,
text margins, links and page rasters. Visual review covers all five
pages separately from those checks.
