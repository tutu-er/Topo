# Calculation record for the five-page report

## Reproduce the reported examples

Follow [the commands](README.md) from the project root. The full local
package includes the short run in `evidence/`. Its main calculation
record contains 44 LF-normalized source hashes and both feeder histories.
`pair/manifest.json` holds the original binary software hashes, random
seed, solver versions and timing convention. `policy.json` is recomputed
by the plotting script. Pass a new folder to `joint.course` to preserve
the old results. Each call to `--check` verifies the stored feasible
allocations, risk bounds, support coefficients, LP prices and histories.
The plot generator reads the recorded iterations directly.

## Physical inputs

* [The original proposal and simulator](../source_lock.json) provide
  predetermined lateral groups and simulated loads. No archived probe
  purchase or replay score enters the optimization. The first example
  uses seed 21 and two homes per lateral. A and C can act, B is the
  third party, and AB is the proposed group. The N6 history uses seed
  61 and 12 three-home laterals. It admits seven control locations.
  Start from group bit mask 3595, add the flat tree and all 12 valid
  single-lateral edits. Both main histories were generated on flat
  trees. The separate binary control also uses a line of 6 mΩ.
* The centered history has 192 hourly means, four snapshots per hour,
  fixed gain errors and fresh noise. Fitting uses the same weights as
  Topo including the source channel. Positive active power means
  consumption. A squared-drop impedance coefficient is twice the physical
  impedance divided by 0.8 Ω. The old lines use R in [0,60] and X in
  [0,30] mΩ, covering the simulator's 50 and 20 mΩ maxima. The disputed
  line uses R in [4,16] and X in [0,8] mΩ. The floor is the smallest
  positive N6 target, and the upper limits are the trunk ratings. A
  smaller actual resistance can invalidate the guarantee.
* The penalty per partial shared line is 5.08925 for six homes and
  6.88101 for N6. The score cap adds one penalty plus half a 0.95
  chi-square quantile with 22 or 100 fitted components to the better
  of the initial two penalized fits. The allowances are 22.05147 and
  69.05207. These are screening choices. The narrower legacy allowance
  of 4.6 excluded one candidate in each binary history. The decision
  threshold of 4.6 used in AC replay has a different purpose.
* At the 4 mΩ extra-line floor each tree admits both 14 and 18 mΩ
  on the old trunk, so convexity gives the whole interval. All 36
  endpoint witnesses for the 4 and 14 trees passed the historical
  constraints. Minimum slack in score units was above 16 and 61,
  respectively. When either endpoint is unavailable,
  (5) still lower bounds the distance under the stated model. The short
  run stops if even one required endpoint is missing.
* Actions use one hour at the historical mean noon operating point.
  A 3 kW increase costs 3.6 CNY. Adding a 3 kW decrease costs another
  12 CNY. Each control device has the required headroom. A reporter is
  the first meter on a selected lateral. Both readings in a paired
  observation use the same meter. In the main comparison the controller
  cannot read a lateral it changes. A slot pays for a remote meter in
  both windows. The source reports separately.
* [The screen](../multi/feeders.py) checks base and changed load,
  200 kVA capacity and terminal extrema on the entire impedance boxes
  for every eligible group, a superset of all historical sets. The
  nominal [0.96,1.035] pu band is tightened by a noise allowance at
  both ends before each check.
  Computed enclosures, rounded out, were [1.00895,1.02157] and
  [0.97667,1.02154] pu. These are linearized voltage checks.

## Global bounds, work and comparison

For each positive design the inner problem uses one scalar root per
tree and a common linear system, with the last potential fixed to zero.
The outer LP uses SciPy 1.15.3 HiGHS dual simplex, feasibility tolerance
`1e-9` and a 30 s per-solve cap. The QP uses Clarabel 0.11.1, tolerance
`1e-11`, 150 iterations and a 15 s cap. Negative curvature of the
reciprocal square root of required precision gives a positive
semidefinite QP cost. The step must improve this reciprocal by
at least `1e-4` times its predicted first-order improvement. At most ten
halvings follow the full step. A periodic LP visit every 12 steps and
the LP fallback keep the exact method global. The main comparison caps
outer iterations at 250.

Let $u=Q^{-1}(\epsilon)$ and $s=1/\sqrt{EK}$. The code uses
$R=(2us)^2=(4u^2/E)V$ so binary rates coincide with the normalized
distance score. Relative gaps are independent of this scale. The
LP dual gives an upper rate bound. Feasible margins and resource
weights give a lower rate bound. The conversion to sample counts
reverses the interval endpoints. The displayed curves use the running
floating-point estimates. [The verifier](proof.py) reconstructs the
final interval using rational witnesses with outward bounds on the
Gaussian tails and densities. It uses the more general cut (19)
to handle inner error. A feasible worst-impedance trial alone supplies
a cut and an upper estimate on the inner minimum.

The maximin initialization uses tolerance `1e-6`. The distance and
midpoint controls used for sample counts use `2e-7` and `5e-5`,
respectively. The three joint methods use a common relative rate
target of `2e-6` against the lower bound. Table I counts outer LP
solutions after initialization. The recorded elapsed times below use
one run with single-thread numerical kernels. Each includes a fresh
maximin initialization, the decision updates, LPs, QPs and line search.
History construction, screening, separate verification, plotting and
AC simulation are excluded. Use iteration counts for comparison.

| Homes | (CNY, slots) | Initial LPs | LP / physical / full | Full sample interval, rounded out | Time in ms, LP / physical / full |
|---|---|---:|---|---|---|
| 6 | (3.6, 2) | 2 | 1 / 1 / 1 | [91.16402, 91.16404] | 5.70 / 5.10 / 4.76 |
| 6 | (8, 1) | 5 | 19 / 6 / 3 | [134.55873, 134.55874] | 47.57 / 27.90 / 13.87 |
| 36 | (3.6, 2) | 2 | 74 / 32 / 4 | [281.00855, 281.00894] | 262.89 / 197.98 / 19.29 |
| 36 | (8, 1) | 1 | 33 / 16 / 4 | [377.18799, 377.18805] | 105.07 / 106.08 / 23.21 |

The four full-step intervals have relative widths below 1.37e-6.
All twelve runs reached the requested numerical tolerance.
The first case needs no change after retuning the thresholds.
[An independent CVXPY formulation](reference.py) uses explicit margins,
two cone constraints per edge and successive tangents to the normal
tail. The initial spacing is 0.14, with at most six conic solves per
case. The nominal and repaired results agree with the full method's
upper sample estimates to within 2.05e-6 relatively. Of 21 conic solves,
19 returned optimal and two returned optimal_inaccurate in the first N6
setting. The final certificates do not use those solver objectives.

## Whole trials and the meaning of 95%

Table I uses fractional trial counts, effective independent samples
and a sufficient union bound. A smaller worst distance can help if
several close comparisons consume the same risk budget. On six homes
at 8 CNY per trial and one slot, retuning the distance design takes
138.67 samples and the joint solution takes 134.56. Both use the same
resource limits. With 48 trials and a cap of 384 CNY the two rounded
plans spend 196.8 and 252 CNY. The rounded joint design satisfies (8)
with 135 samples. [A sharper check](example.py) in the companion
accounts for overlapping failure events. It proves 134 samples
sufficient and 133 impossible for any fixed plan on this menu.
The optimal integer distance plan requires 139. These last statements
apply to independent Gaussian samples, fixed actions and the retained
four-tree family. A different feeder, a missing true tree, correlated
windows or an omitted nuisance parameter can change the result.

## Original two-tree checks

[The solver](../probe/solve.py) keeps the full historical quadratic
sets and one shared impedance vector per tree over all trials. The
master LP maximizes per-trial worst KL. The restricted master dual
bounds it above. The best certified inner lower bound over visited
allocations bounds it below. An admissible impedance pair generates
a valid cut. The absolute stopping gap is `1e-6`, cap 150. A separate
minimax reference minimizes the LP intercept plus price times average
budget over the historical sets. Its inequalities upper bound each
action KL by intercept plus price times that action's cost.
[The binary derivation](../report/algorithm.tex) gives the details.

The two-action quadratic check enclosed 1/4 after 11 iterations.
Both pure actions have value zero. The coincident case had upper
bound below 3e-11. For seed 21, three fixed layouts and both true
trees, all six designs reached the absolute tolerance. The largest
gap was below 8.30e-7. The independent reference values and both
sets of schedules are recorded per design.

The BC check fixes its reporters even when C acts. At 60 samples
per window, the robust plan buys 48 pulses at A for 172.8 CNY in
both histories. Its worst total KL is 7.48315. The point-fit plan
chooses A in the flat history and C in the line history. In the latter
the same oracle gives an upper bound of 1e-24 for total KL. The closest-pair
detector uses the midpoint likelihood score, threshold ±4.6, and
abstains for negligible total separation. The simulated AC voltages
include noise on magnitudes, squared after adding gain errors. Seed
20261216 is combined with the case dimensions, feeder seed, line
value and K. Each plan sees the same 1,000 independent noise paths per
history. Cases, layouts and plans reuse draws within a history.

| Simulated truth | Robust correct / wrong / undecided | Point-fit correct / wrong / undecided |
|---|---|---|
| Flat | 770 / 0 / 230 | 770 / 0 / 230 |
| 6 mΩ line | 999 / 0 / 1 | 0 / 0 / 1,000 |

These two binary simulations exercise nonlinear power flow. They
use a different guard and candidate family from the joint program.
The short run has no failed jobs, unresolved timeouts or missing
inputs. Earlier stress tests including omitted trees remain documented
in the [previous study](../multi/README.md) and [binary checks](../CHECKS.md).
