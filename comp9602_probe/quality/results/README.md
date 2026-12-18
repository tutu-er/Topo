# Reading the experiment

Each row uses the same unit gain for a 4 mΩ edge, the same historical fits and the same 10% conditional error target. The quality caps are a sensitivity grid chosen for this exercise. No frequencies of meter failures were fitted. The headline comparison allows half of the inside meters to have a standard deviation up to three times the reference bound. The optimizer is run again at every cap.

| File | Contents |
|---|---|
| [summary.csv](summary.csv) | Ten cases. Energies are divided by the squared noise scale. Each saving is 100 times one minus the ratio of the tagged energy to the named alternative. Roundoff at equality is displayed as zero. |
| [trace.csv](trace.csv) | Fractional correlation endpoints, the dual mixture weight, and decimal displays of exact running lower and upper bounds on squared distance at unit energy. Step 0 is the initial interval. |
| [designs.json](designs.json) | Rational endpoint witnesses, energy intervals rounded outward, controls, raw refits, conic diagnostics and complete two-point distributions. Repeated mask permutations are checked in memory. One representative is saved. |
| [budgets.csv](budgets.csv) | Analytic sensitivity to the number of degraded meters for two to five inside meters. These are abstract games. Only the two cases with 2 and 4 inside meters use the archived feeder histories. |
| [history.json](history.json) | File digests, calibration centers, feasible-box slacks, candidate fit scores and a zero-edge check. The common-offset-known fields are ancillary checks inherited from the data reader. |
| [decision.json](decision.json) | Grid probability LPs and Gaussian integrations for the normalized decision rule. |
| [ac.csv](ac.csv) | Outcomes at the same energy and number of trials, separated by true tree. Includes the range covering all terminal voltages at the fixed operating point in the outer linear boxes. |
| [environment.json](environment.json) | Software versions, grid, stopping rules and tolerances. |

## What competes with what

* **Tagged** optimizes the input before the flag vector is known, then computes a different detector for each observed vector. **Blind** also optimizes the input and the detector but never sees those flags. The latter comparison measures the value of information. Its exact result uses a complementary pair of masks.
* **Single** optimizes over every signed input direction but can only repeat that direction. **Diagonal** is optimal among inputs with orthogonal rows by permutation averaging. Both read the flags. Columns can be split or rotated without changing the energy model.
* **Old pair** uses the clean optimum with a common column and one balanced contrast. **Retuned pair** optimizes the split within those two directions after accounting for quality uncertainty. It is a restricted family. **Old dense** spreads the clean contrast energy over the entire contrast space. Each receives a newly fitted detector for the actual mask. **Equal** excites only the sum. Its two closest means coincide, so the required energy is recorded as null.
* **Point** in the AC file chooses a nearly optimal input for the two historical point fits with the same uncertainty in quality. A dual eigenvalue check bounds the numerical loss from keeping one input direction to less than $2\times10^{-9}$ in squared distance. The two-tree fit in `point.collision` verifies, by rational arithmetic, that the chosen directions can be masked exactly by other parameters passing the same history gates.

## Numerical checks

At each cap the program solves four unrestricted semidefinite programs (SDPs) and two direct history refits. The SDPs use all extremal masks or all distinct pairs of masks for the common-atom bound. The cases with unit cap have one mask. Every SDP uses a full symmetric matrix with free entries, with either 4 or 30 as the local difference bound. The history programs use the original QR data for each tree and a free common shift in each trial. They verify the tagged optimum for a representative bad set and the blind bound for a complementary pair. Least-squares refits also check each control at every extremal mask in the small instances. The maximum absolute error in these refits was below $10^{-14}$.

In the primary run with a Clarabel tolerance of $10^{-8}$, 59 of 60 checks returned `optimal`. The inner tagged SDP at ten homes and cap 4 returned `optimal_inaccurate` with absolute error $1.05\times10^{-8}$ or less. SCS returned `optimal` within $1.2\times10^{-9}$ for this same SDP. Across the 60 checks the largest difference was below $3.4\times10^{-8}$. At tolerance $10^{-9}$ five tagged checks returned reduced accuracy. These were the inner SDP at six homes and cap 4, the inner SDP at ten homes and caps 2, 3 and 4, and its outer counterpart at cap 3. All five alternate SCS checks agreed within $1.2\times10^{-9}$. The solver objectives are diagnostics. The design interval uses exact rational evaluation at the bracket endpoints, independent of these solver statuses.

The timed part of `quality.study` starts just before the reduced solve and stops at its return. It omits import, data checks, conic validation, writing and AC replay. A second column includes each case's checks. Machine-dependent `time.csv` is emitted by each run and excluded from the stable comparison. The iteration count is the hardware-independent figure of merit.

## AC replay

The file [ac_inputs.json](../ac_inputs.json) contains fixed AC voltages and the operating point from the pinned simulator, plus checks for the candidate trees. Noise is generated separately. At hour 12 the H0 and H1 power flows use the same base injections and 0 or 4 mΩ respectively. This replay assumes availability of the first device on each inside lateral with ±3 kW room. It checks both signs of all k columns. The linear outer-box check holds the source voltage at the forecast. The statistical model allows a free common shift for testing.

Each command has 1,800 independent noisy magnitude readings per sign. The mean of their squares uses a normal draw for the sample mean and an independent chi-square draw for the remaining sum of squares. The normal standard deviation is 0.0005 p.u. times the announced multiplier. The simulator's constant meter gains are retained. The paired change uses both signs and the signal unit $1.5\times10^{-4}$. The normalization $\sigma=2(1.02)^2(0.0005)/(\sqrt{3600}\cdot1.5\times10^{-4})=0.1156$ is a planning scale. This nonlinear observation model falls outside the moment-game proof.

Each label and mask has 2,000 draws. The NumPy seed sequence is `[20261218, homes, label, mask_index]`. Methods use the same Gaussian, chi-square and uniform variates within a draw. The last variate realizes the private decision probability. Each observation therefore receives a binary label. The columns `method_only` and `tagged_only` count paired errors in just one method. The sum of `paired_count_variance` over the two true labels, square-rooted and divided by the total draw count, gives the Monte Carlo standard error of the paired rate difference, stratified by label and mask. It measures simulation noise for these fixed inputs. It does not measure variation across feeders.
