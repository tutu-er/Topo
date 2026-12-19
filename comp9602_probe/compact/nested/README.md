# Robust probe design for nested feeder lines

Use this directory by itself. All meters return voltages. A column of `U` is a signed change in active power. The design is chosen before the status and gain of any line are known. A zero on an optional line contracts it, a positive gain belongs to [1,4], and each private gain can be any nonnegative real. The goal is the minimum quadratic cost of separating all distinct contractions by one whitened distance unit. One shared gain vector per hypothesis applies to the entire sequence. The number of trials is free.

## Quick start

For a direct translation of equation (6), run `python example.py` with NumPy, CVXPY and Clarabel. The file defines the complete ten-home input, forms three matrix inequalities, recovers four probes, and rechecks their cost from the raw observation columns. The output spends about 4.104751 for unit distance. Different factors of the same matrix give equivalent experiments.

The core algorithm in the paper uses NumPy only. Run `python design.py` in this directory. In Python the same calculation is

```python
import numpy as np
from cases import benchmark
from design import solve
from readout import decoder

net = benchmark("depth3")
r = solve(net, tol=1e-7)
assert r.converged
U = net.inputs(r.X) * np.sqrt(r.upper)
W, whiten = decoder(net, U)
print(r.lower, r.upper, r.steps)
# Replace this simulated voltage record with measured reference differences.
theta = np.r_[[1.4, 0, 3, 0, 1, 2, 0], np.ones(net.k)]
Y = (net.A * theta) @ (net.A.T @ U)
estimate = W.T @ whiten(Y)
print(estimate > 0.5)
```

`r.X` has trace one in price coordinates. `net.inputs(r.X)` spends one, and multiplying by the square root of `r.upper` enforces unit separation. A measured matrix must use the same row order, units and sign as `U`. The decision is guaranteed when the Frobenius norm of the whitened error over all trials is strictly below 1/2 at that scale. No probability model is required. A step cap returns `converged=False` and the best bounds so far.

For new inputs construct `design.Feeder(groups, price, covariance)`. The groups are distinct sets of at least two **zero-based** row indices. Any two must be nested or disjoint. Prices are positive and the noise matrix must be positive definite. The proof allows all such matrices. The rational checks below use the stated six-decimal inputs and common-reference covariance. Scaling all probes by a common factor multiplies squared separation and spend by its square. A hard limit on columns or discrete changes requires a new recovery analysis.

## Reproduce the tables and plots

Tested with CPython 3.10.20 on Windows. In a fresh environment install `python -m pip install -r requirements.txt`. For reproducible single-threaded runs set `OPENBLAS_NUM_THREADS=1` and `MKL_NUM_THREADS=1` before starting Python. On PowerShell use `$env:OPENBLAS_NUM_THREADS='1'` and `$env:MKL_NUM_THREADS='1'`. Run the commands in order, with assertions enabled.

```bash
python example.py
python design.py
python checks.py
python study.py
python nominal.py
python readout.py
python enumerate_pairs.py
python certify.py
python shares.py
python intervals.py
python replay.py
python overlap.py
python figures.py
```

* `cases.py` defines all nine deterministic inputs. The six- and ten-home layouts use the pairs and meter choices in Topo seed 21, revision `65a72617`. The extra nested lines, intervals, prices and noise are assumptions. The 32 interior meters have eight additional reference meters. The ordered price vector is a six-decimal geometric grid from 1 to 9. A permutation from NumPy's default generator with seed 96020 gives the variance vector. The next permutation gives the shuffled-price control. Each matrix has an added common-reference term.
* `checks.py` tests derivatives, raw responses, exact small cases, 30 all-pair checks, the width counterexample, an iteration limit and invalid group inputs. `study.py` runs the NumPy barrier and an independent CVXPY/Clarabel block formulation in `reference.py`. The tolerance in the study is 1e-7. The one-file demo uses 1e-6.
* `nominal.py` compares with designs for known gains of one. It tests every nonzero ternary difference up to sign, including multi-line changes. An outer bound uses just the single changes. The best robust design within each nominal cap is bracketed by a feasible design and a supporting inequality.
* `readout.py` proposes shorter plans, recomputes their decoder from raw responses and tests both signs of a stress direction. `enumerate_pairs.py` fits the full boxes for every tree pair at the unshortened robust and nominal plans. `certify.py` verifies conservative bounds for the two headline cases using rational arithmetic on exported data. `figures.py` reads the tables and writes each figure in PDF, SVG and 600 dpi PNG.
* The matrices and reference calculations fit small to medium inputs. The full dense Newton solve has order k^6 arithmetic per step. Only the optional checks enumerate trees or ternary codes. The 31-line experiment uses neither enumeration.

## Read the output

All rows in `results` use one-based line and meter numbers. `summary.csv` reports effort at a target distance of one. The `average` column is the *maximum* variance at a unit-spend mean-optimal plan. The corresponding means are `mean_min` and `mean_full`. Differences below the numerical bounds count as ties. `newton.csv` and `trace.csv` give the final intervals and running envelopes. `block.csv` gives independent checks. Its `dnn` row optimizes a positive semidefinite, entrywise nonnegative relaxation. Only its lower bound applies to physically same-sign probes. `two` optimizes all pairs. `hybrid` also optimizes mixtures of three directions on every group. Both are optimized controls.

`lines.csv` gives variances for each target and normalized weights of the best lower-bound witness. `probes.csv` gives full unit-spend Cholesky plans padded with trailing zeros. `ten_short.csv` and `depth3_short.csv` give shorter physical directions before scaling. Normalize by their actual priced norm and multiply by the square root of `short_hi`. The latter plan has five columns and six exactly silent rows. The rank cutoff alone gives no guarantee.

`nominal.csv` reports both objectives and the trade-off for each cap in percent. `pairs.csv` records the direct minimum over boxes. `witness.json` and `support.json` supply proposals for `certify.py`. The rational results in `certified.csv` use lower and upper bounds rounded out to nine decimal places. The design identifies admissible contractions of the specified hierarchy. Individual power and voltage constraints are outside its feasible set.

## How much protection can one percent buy?

Run `python overlap.py` for a self-contained comparison that takes a few minutes. The 32-meter input retains its variances, eight references, gain ranges and both price orders. There are two successive uncertain lines. The parent covers all 32 meters. A group of g meters branches off before the child. For g in {4, 8, 16}, remove each consecutive non-overlapping block in turn, starting at meter 1. Both price orders give 16, 8 and 4 settings respectively. These are structured sensitivity cases chosen after exploration, not a sample of real networks or all subsets.

At unit spend let N be the effort for unit separation with every present shared gain fixed at one. Let R be the effort when both hypotheses may refit their gains. Private gains refit throughout. R(eta) denotes the minimum R under N <= (1 + eta) N*, with N* the minimum nominal effort. Every design may use all signed directions. A 1% allowance means eta = 0.01. With two lines the four ternary contrasts up to sign are enforced in the SDP. With the reduced information matrix [[a,c],[c,b]], put L = max(a,b), z = abs(c)/L. Then 1/R = min(a,b) - L z^2 and 1/N - 1/R = L min(z, 1-z)^2. This second quantity is a loss of squared separation for a fixed design. It is distinct from the savings after redesign.

* `overlap_plans.csv` contains the two endpoints and four capped plans per input. It records the reduced matrix, the best cancellation z, the squared-distance loss, solver status, any mixing weight and independent checks of all six pairs at both widths. The script checks all proposals by rational inequalities, including the three flagged by Clarabel in the recorded run. One required a 0.000142 mixture towards the nominal design to respect the cap. A feasible uncapped solution is reused when it already meets the cap.
* `overlap.csv` gives 112 rows. `Rstar` is the uncapped robust optimum, `Rcap` the optimum for `allowance_pct` and `Rnom_lower` a lower bound on R for **every** exact nominal minimizer. The last bound evaluates the same supporting inequalities at zero allowance. It does not require a numerical solver to resolve ties. For the two-sided cost bounds [l,u], savings are bounded below by 100(1 - u_new/l_old) and above by 100(1 - l_new/u_old).
* `vs_exact_lo` compares the returned capped plan with every exact nominal minimizer. `vs_tight` compares R(eta) with the best protected R(0.001). `full_save` compares uncapped R* with R(eta). `premium` is the percentage nominal cost increase of the returned uncapped design. None measures classification accuracy.
* `overlap_summary.csv` takes medians **after** computing paired percentages. The two `above_10` columns count the cases above 10% for `full_save` only. At 28 common meters, the median lower bound for `vs_exact` at 1% is 11.52%. The median against the optimized 0.1% comparator is 9.78%, falling to 1.97% and 0.22% at 24 and 16 common meters. The uncapped design costs a median 8.18% more than N* at 28 common meters.

## Can one budget split serve two modes?

Run `python shares.py` after `study.py`. This diagnostic asks whether the shares can be fixed before learning if coordinated trials are allowed. The operator chooses the signs and overall scale after learning the mode. For a price-weighted Gram matrix X of trace one, deleting its off-diagonal entries gives the solo design with the same shares. Use one copy of the block SDP (13) for each matrix. Minimize the larger of their effort ratios to the separate optima. This tests every possible allocation, including all ties.

For each set of test columns write a for the sum of squared target entries and H for the adjoint of their summed outer products. At unit spend the sum of a/effort for the two sets is at most the largest eigenvalue of H_full plus the diagonal part of H_solo. Replacing the two separate optimum costs by upper bounds gives a lower bound on the best common ratio. An actual allocation and lower bounds for the separate optima give the other side. `shares.json` stores the plan and two sets of directions. `shares.csv` gives the checked intervals in rational arithmetic. The additional cost is about 0.0067% in the ten-home example and 9.4144% in the seven-line example. This comparison applies only to fixing the shares before the mode is known.

## Optional nonlinear validation

`python replay.py` needs only NumPy, `operating.json` and the stored designs. It solves the constant-power radial AC equations in terminal coordinates. The fixed noon loads, trunk and private branch impedances, reference voltage and meter biases come from the same seed-21 Topo cases. Each additional line has 4 or 16 milliohms of resistance and reactance equal to 40% of that resistance. The stress grid includes 0 for a contraction. The grid weights are a test convention. They give no empirical prior for feeder states.

For each column, apply both polarities with a common unit budget for the average of the two costs. This doubles the cost of a whole physical run relative to a single polarity for every method. Six homes have two columns, including an idle column for the single-input plan. Ten homes have four. Each signed observation is half the difference of voltage squares, with the reference subtracted. For each polarity average 1,800 squared readings under fixed fractional meter bias and independent relative Gaussian errors of standard deviation 0.0005. The exact normal and chi-square decomposition avoids materializing individual readings. The seed sequence is [20261219, k]. Methods share random draws within each setting, and every method uses its own minimum-norm readout and the same 0.5 threshold. Declare success only if every bit matches. There is no abstention option.

`results/replay.csv` gives 2,000 repetitions per gain vector, the largest noiseless gain error, the smallest signed threshold margin with fixed meter bias, minimum and maximum AC voltages, and peak apparent input power. `only_robust` and `only_other` count paired disagreements in correctness. The optional `audit_topo.py` is a repository utility. It checks the saved operating points against the locked simulator and the archived single-line responses and compares all 114 settings against a separate radial sweep. It uses the original Topo vendor snapshot and `quality/ac_inputs.json`, so the standalone reproduction omits it. No loads, branch impedances or replay outputs enter `solve`.

## Optional interval check

The main code assumes [1, 4] and needs no enumeration. The lower bound in `certify.py` survives whenever every retained direction, divided by its target component, can be realized by one toggle. Discarding normalized weights below 1e-6, recomputing the bound and rounding the required widths up by 0.001 increments gives `widths` and `narrow_rel_hi` in `certified.csv`. They apply to the normalized, rationally rechecked full plans. Smaller widths call for another check.

`intervals.py` handles any vector of nonnegative widths in the present ranges [1, 1 + width]. With r widths below one, at most m - r + (3^r - 1)/2 boxes suffice. If no narrow line toggles, keep its bounded difference and use one test per wide line. If a narrow line toggles, orient the first such change positively and enumerate only the narrow sign choices. Each wide difference then fills an interval. For each convex box the SDP chooses a linear separating vector. At a closest difference d, the vector Fd/(d'Fd) gives the converse by first-order optimality. The number of boxes can be large when many widths are small. The program re-evaluates each of the six ten-home plans on all 28 original pairs and projects dual suggestions into the test boxes before computing a lower bound. The results are in `results/intervals.csv`.
