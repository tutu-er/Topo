# Robust probe design for nested feeder lines

Use this directory by itself. All meters return voltages. A column of `U` is a signed change in active power. The design is chosen before the status and gain of any line are known. A zero on an optional line contracts it, a positive gain belongs to [1,4], and each private gain can be any nonnegative real. The goal is the minimum quadratic cost of separating all distinct contractions by one whitened distance unit. One shared gain vector per hypothesis applies to the entire sequence. The number of trials is free.

## Quick start

The core uses NumPy only. Run `python design.py` in this directory. In Python the same calculation is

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

For new inputs construct `design.Feeder(groups, price, covariance)`. The groups are distinct sets of at least two **zero-based** row indices. Any two must be nested or disjoint. Prices are positive and the noise matrix must be positive definite. The proof allows all such matrices. The exact-number audit below is specific to the stated two inputs. Scaling all probes by a common factor multiplies squared separation and spend by its square. A hard limit on columns or discrete changes requires a new recovery analysis.

## Reproduce the tables and plots

Tested with CPython 3.10.20 on Windows. In a fresh environment install `python -m pip install -r requirements.txt`. For reproducible single-threaded runs set `OPENBLAS_NUM_THREADS=1` and `MKL_NUM_THREADS=1` before starting Python. On PowerShell use `$env:OPENBLAS_NUM_THREADS='1'` and `$env:MKL_NUM_THREADS='1'`. Run the commands in order, with assertions enabled.

```bash
python checks.py
python study.py
python nominal.py
python readout.py
python enumerate_pairs.py
python certify.py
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

`nominal.csv` reports both objectives and the trade-off for each cap in percent. `pairs.csv` records the direct minimum over boxes. `witness.json` and `support.json` supply proposals for `certify.py`. The rational results in `certified.csv` use lower and upper bounds rounded out to nine decimal places. The saved probes identify admissible contractions of the specified hierarchy. They have no individual power or voltage constraints and have not been screened by an AC power flow.
