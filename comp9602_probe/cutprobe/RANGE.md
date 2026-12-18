# Priced signals for robust subset identification

## Scope and decisions

Treat a membership question motivated by one reporting lateral as a game.
The measurements are arbitrary real rows with no row limit. Charge the sum
of the column energies times positive prices. One scalar background and
one independent gain in [1,1+d] for each member may be refitted under
each label. A fit must hold across all rows. The game includes all
proper subsets, including the empty set. The goal is the lowest cost
giving at least one unit of squared separation. With budget B, the best
guaranteed squared separation is B divided by this minimum.

The algorithm in [rangegame.py](rangegame.py) bounds the optimal cost
for d >= 1/2 to a specified relative tolerance.
For these widths equal energy wins exactly when the two cheapest prices
sum to at least the average price. The single-premium formula is valid at
every width. For general prices with d < 1/2, the all-label SDP in
[range_check.py](range_check.py) remains available for small instances.
An explicit four-node path in the tests shows why one cannot use the
wide-box reduction blindly.

The six- and ten-home examples preserve the Topo lateral groups, history
and one reporting home from [feeder.py](feeder.py). Input source and
checksums are locked by [source_lock.json](../source_lock.json). The
192 simulated hours, seed 21 and 4 milliohm witnesses give three and
fifteen surviving labels. The noon forecast P_i on the chosen control of
each non-reporting lateral gives the dimensionless example price
(max P / P_i)^2. This charges a common fraction of the forecast equally.
Prices are modeling choices. A single shared line has a common gain.
Independent gains, free offsets and unrestricted signal lengths define a
different game. The AC replays and limited calendars in [OVERLAP.md](OVERLAP.md)
belong to the earlier experiment.

## Design of the checks

1. Use the 13 fixed price lists in `CASES` and the two history-derived
   lists in [range_inputs.csv](results/range_inputs.csv). Each list
   has 2 to 10 entries. Run the same update from uniform weights and
   from the positive part of c_i+c_j-mean(c) floored at 10^-6 mean(c).
   Stop at a relative gap of 10^-6, cap 100,000 iterations. Use the best
   cost bound from the current or earlier single design and from the
   averaged designs, and the largest lower bound. Only the history
   simulator uses a seed. No random start, sampling or rounding of rows.
2. Read all floats in each final certificate as exact dyadic rationals.
   Check that the final relative gap is at most 1/10^6. Save the dual
   mixture, witness matrix, unscaled primal conductances and rational
   scaling. Record cost bounds in [range_wide.csv](results/range_wide.csv).
   The rounded floats in [range_pairs.csv](results/range_pairs.csv) give
   the cost-scaled design and adversarial mixture for the price start.
3. Compare the upper cost to a separate SDP with one matrix inequality
   per unordered pair, then to the original label-box SDP for all inputs
   with m <= 4 at d = 1. Use CVXPY 1.7.5 and Clarabel 0.11.1 with
   absolute, relative and feasibility tolerances of 10^-8. Require optimal
   status, relative cost difference below 2 x 10^-6 and residual above
   -2 x 10^-6. The solver statuses and residuals are numerical checks.
4. For the 12 small price lists, refit every label pair under both
   starts, including a separate bounded gain for each repeated member.
   The 1,944 fits on cost-scaled designs must give a minimum squared
   separation within 10^-10 of one per design. Independently verify the
   common-gain cut identity on the same signals using exact fractions.
5. At (1,1,1,16) test the analytic formula on eight widths including 0,
   1/3, 1/2, 1 and 3. Refit both the best equal design and the analytic
   unrestricted solution. The d = 1 full SDP is shared between this
   check and the wide-box comparison, giving 15 + 12 + 7 = 34 SDP runs.
   See [range_widths.csv](results/range_widths.csv). The premium 16
   makes sqrt(1+3p) equal to 7 and gives hand-checkable fractions.

## Independent label-box program

Let f be a difference before adding the background. For two binary
vectors S,T its center and radius are a=(1+d/2)(S-T) and r=d(S+T)/2.
After removing the background the Gram matrix X kills the all-ones
vector. For each distinct pair introduce a free vector v and impose

    [X   v] >= 0    (positive semidefinite),
    [v'  1]
    a'v - r'|v| >= 1.

These inequalities imply f'Xf >= (v'f)^2 >= 1 for the whole box.
Conversely let f0 minimize f'Xf in the box and suppose the value is at
least one. First-order optimality gives f0'Xf >= f0'Xf0 for every f.
Taking v=Xf0/sqrt(f0'Xf0) satisfies both inequalities by Cauchy-Schwarz.
This check uses no oscillation lemma or graph assumption. An orthonormal
Helmert basis removes the known null direction in both SDPs.

## Rational endpoints and numerical limitations

For g returned by the solver, ground one node, invert its Laplacian
minor by rational arithmetic and compute the largest resistance R.
The cost of R L(g) is a rigorous upper bound. For any trial matrix A
and nonnegative weights w, form

    E = A L(w) A' - C + 11' / sum_i(1/c_i),
    eta = max_i sum_j |E_ij| / min_i c_i.

This gives A L(w) A' <= (1+eta) C. Test each necessary inequality
X >= b_e b_e' on A b_e, multiply by w_e and sum. A rigorous lower
bound follows as sum_e w_e (b_e' A b_e)^2 / (1+eta). The witness A is
the numerical C^(1/2) M^(-1/2) C^(1/2) with inversion on the contrast
space. Its exact optimality is unnecessary. The final rational intervals
can be tighter than the last plotted floating bounds. Only final
intervals are certified with rationals. The input prices in that proof
are the supplied binary64 values.

Two pilot runs stopped on nearly degenerate least-squares faces. The
first setting stopped on relative cost change while an optimality
residual was about 6.7 x 10^-7. A tighter tolerance alone still left a
first-order gap of 1.5 x 10^-7 on a reference factor. The retained
checker bounds the improvement over the box by the linearization and
uses coordinate minimization until that bound is below 10^-11. The
boundary-price example is now a regression test. The pilots supply no
table entries. All 30 final designs reached the tolerance. No status
or input is discarded. The caps and floating-point checks reject loss
of a positive eigenvalue, conductance or pair weight.

## A smaller width suffices for the optimum

The reduction is exact on the **whole feasible set** from d = 1 on.
The optimal cost itself becomes constant at a threshold no larger than
1/2. With X the optimal unit-separation Gram matrix of the reduced SDP,
let R be its resistance matrix. Order players from cheapest to most
expensive. The threshold is half the resistance between the second
and third most expensive players. For two players it is zero.

To see the ordering, let Z be X's pseudoinverse. The optimal design
and its dual give Laplacians X and H = X C X. The first graph is
complete. Every positive edge of H has R = 1. Take i at least as
expensive as j, and a potential v = Z(e_i-e_j) shifted to zero at j.
At i the value is R_ij, and at k it is (R_ij + R_jk - R_ik)/2.
If the largest interior value (at k) exceeded half the endpoint drop,
the averaging equation Xv = e_i-e_j would require a larger edge to i
than to j. But R_ik < R_jk <= 1 removes k-i from H. Thus (Hv)_k is
nonnegative, contradicting (X C (e_i-e_j))_k < 0. This orders the
resistances. When k-j belongs to H, the interior value at k must
equal half the endpoint drop. The same argument then gives at least
as much H weight to k-i as to k-j. Hence the costliest player has a
positive H edge to every other player.

For an H edge orient the costlier endpoint high. Its largest interior
value is at most the stated threshold. Indeed, on edges from the most
expensive vertex the interior values are half the corresponding
resistances among the other players. If H has any remaining edge,
the threshold is already 1/2. These profiles are realizable under the
subset model and certify the optimum exactly. Below the threshold the
edge between the costliest two has no tight profile in either orientation.
The missing edge is essential because the off-diagonal entries of H
uniquely determine the multipliers after transforming the active
outer products by X. The paper gives the separation argument.

### Numerical enclosure of the threshold

The exact threshold uses the optimum, so an approximate edge estimate
alone cannot certify it. Let V be a feasible scaled graph of cost B, A
its pseudoinverse and L a certified lower bound. Since tr(H A) <= J,
where J is the optimum and the dual edge weights sum to J,

    tr(C (V-X) A (V-X)) = B - 2 J + tr(H A) <= B-L.

For a contrast b, the resistance error is b' A (X-V) Z b. The vector
Z b has range at most one. Shift it by a constant so every magnitude
is at most 1/2. Cauchy-Schwarz and b' A b <= 1 now bound the absolute
resistance error by sqrt((B-L) sum_i 1/c_i) / 2. The threshold error
is at most half of this quantity.

Run `python -B -m cutprobe.saturation` to reproduce the
[separate width record](results/range_saturation.json). The
[enclosure](saturation.py) uses rational endpoints and rounds the error
radius outward by integer square root. For (1,2,3,16), the same solver
with floating stopping tolerance 1e-13 takes 78 iterations. The proof
uses the final exact cost interval, independently of that stopping
tolerance. It places the transition strictly between 0.45702 and 0.45703.
Two additional all-label reference SDPs at widths 0.45 and 0.46 give
32.55103 and 32.56865. These two checks are separate from the 34
references and the iteration totals in the original study. The same
algorithm works at d >= 1/2 with no price-specific threshold calculation.
At smaller d an enclosure can tell if the wide solution still applies.
For general prices below the transition the full label model remains
exponential.

### Where equality stops

For the same four prices, the first width transition is exactly 3/8.
The sorted price test passes at this value with its first inequality
tight. Every prefix threshold is increasing in u = min(d,1/2), as shown
on page 16 of the Chinese notes. Thus equality fails at every larger
width. At 0.45 its cost is 2200/67, exceeding the full optimum by about
0.28479. This is a different comparison from the gap to the wide cost.
[Tests](../tests/test_cutprobe_saturation.py) check the endpoint identity,
monotonicity with rational inputs, and the original all-label problem
at 3/8 in addition to the two recorded reference values.

## Reproduction

From the `comp9602_probe` directory, follow [README.md](README.md).
`range_study` refuses to overwrite a run. Each successful folder has
an environment record, versioned source hashes, the numerical record,
five CSV files and timings. The CLI uses one numerical thread. A
`--compare` run repeats the history, solves, all-label checks, rational
certificates and tables. The comparison excludes machine details and
elapsed times. `--check` replays the iteration, certificates and tables
using stored histories and reference results. Exact replay depends on
the locked numerical environment. When porting, compare tolerances and
certificate validity before comparing files byte for byte.

Timings use `perf_counter`. Each iterative time includes logging but
excludes rational certification. Each SDP time includes model setup
and solve but excludes subsequent fitting. Total time includes input
creation, first validation and result generation. The paper compares
iteration counts. Solver steps and spectral updates have different
costs.
