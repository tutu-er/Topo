# Flynn et al. (2023) as a passive baseline: implementation spec (P0, D21)

Written 2026-12-18, before any Flynn code or row. Purpose: an implementer can build the baseline from this file alone.
Amended after the first seed-81 rows (Section 13 lists every change with its date and reason; the text below is
corrected in place where Section 13 says so).
D21 (EXPERIMENTS.md, "D21's baseline set decided") adds Park, Deka & Chertkov (2018) and Flynn, Pengwah, Razzaghi &
Andrew (2023) to RNJ and RG as passive baselines. Each is reported "original" (the publication's defaults) and, where
it has a tuning parameter, "calibrated" by D21's protocol (seeds 81-83 only, one value per observation length 8, 6,
5 passive days, fixed and committed before any seed 84-86 row). Truth-selected rows are never deployable.

Arms defined here:

- `flynn`     the published algorithm as published, with its own estimate of the transformer (root) voltage;
- `flynn_v0`  labelled sensitivity: identical, except that our known PCC voltage replaces the estimate (Section 9);
- `flynn` / `flynn_v0` calibrated: the tuning parameters of Section 8 fixed on seeds 81-83 per length.

## 1. Sources and what each one is

Key used below. "R" marks an element that no open text fixes: our reconstruction, chosen to be the simplest rule
consistent with the sources, and listed again in Section 12.

| key | work | full text | read |
|---|---|---|---|
| F23 | C. Flynn (Minerva record; Fang's reference lists print "D. Flynn"), A. B. Pengwah, R. Razzaghi, L. L. H. Andrew, "An improved algorithm for topology identification of distribution networks using smart meter data and its application for fault detection", IEEE Trans. Smart Grid 14(5):3850-3861, 2023, doi 10.1109/TSG.2023.3239650 | NOT open. Minerva Access record https://hdl.handle.net/11343/338981 says the item is not available from the repository; IEEE closed; no arXiv copy found | abstract only |
| P22 | A. B. Pengwah, L. Fang, R. Razzaghi, L. L. H. Andrew, "Topology identification of radial distribution networks using smart meter data", IEEE Systems Journal 16(4):5708-5719, 2022, doi 10.1109/JSYST.2021.3128175 (IEEE Xplore 9641748) | NOT open. Pengwah's Monash PhD thesis (doi 10.26180/24201963.v1) is restricted (embargo, request only); no arXiv copy found | abstract only |
| FG24 | L. Fang, A. B. Pengwah, L. L. H. Andrew, R. Razzaghi, M. A. Munoz, "Three-phase voltage sensitivity estimation and its application to topology identification in low-voltage distribution networks", Int. J. Electr. Power Energy Syst. 158:109949, 2024, doi 10.1016/j.ijepes.2024.109949 | open, CC BY; Minerva Access https://hdl.handle.net/11343/345151 | in full; Sections 1.1, 2, 3 and 4.1-4.2 closely (its refs [27] = P22, [28] = F23) |
| FT26 | L. Fang, "Low-Voltage Distribution Network Topology and Parameter Estimation Using Smart Meter Data Only", PhD thesis, The University of Melbourne, 2026 | open; Minerva Access https://hdl.handle.net/11343/374682 (bitstream https://minerva-access.unimelb.edu.au/server/api/core/bitstreams/25062583-8afa-44dc-b937-6d7db8bab5f3/content) | Sections 2.2.5, 2.4.6-2.4.9, 2.5.1, 2.5.3, 2.5.4 (Algorithm 1 = P22's grouping), 3.2.1-3.2.3, 3.5, 3.6, 4.2, 4.3, 4.5.3.3, 5.5, 5.7 (its refs [2] = F23, [3] = P22) |
| DK23 | D. Deka, V. Kekatos, G. Cavraro, "Learning distribution grid topologies: a tutorial", arXiv 2206.10837 | open | cites P22 only as an instance of recursive grouping; no detail |

FG24 and FT26 are by co-authors of F23 and P22 and describe both methods (FT26 Sections 2.5.1 and 2.5.4 are
dedicated descriptions; FG24 benchmarks against them with its own implementation of F23). Fang's own improvements
(three-phase model, phase-angle estimation, the "enhanced" grouping, the features F_RI, F_XR, the candidate cap as
Fang's addition) are NOT part of this baseline and are named below only to keep them apart.

## 2. Measurement model and preprocessing

Network (FT26 2.2.5; FG24 2.1): radial, single-phase, root s = LV transformer, metered customers 1..N at the
leaves, unmetered junctions inside; no current is injected at unmetered nodes. Then

    V_s,t - V_i,t = sum_j S_ij I_j,t                                     (FT26 eq. 2.9/2.12; FG24 eq. 1-2)

with S_ij the impedance of the part shared by the paths s->i and s->j (S symmetric, S_ii = path impedance s->i;
FT26 eq. 2.34). Since the relation is linear it holds for differences between two time steps (FT26 eq. 2.10-2.11;
FG24 eq. 3):

    dV_s,t - dV_i,t = sum_j S_ij dI_j,t,      dx_t = x_(t+1) - x_t,  t = 1..T-1.

F23 uses this differenced input (FT26 4.5.3.3 credits it for F23's robustness to correlated noise). FT26 eq. 2.10
defines the difference between two time steps; that they are consecutive samples is R (FG24 eq. 3 speaks of
pairwise differences without naming the pairs).

Smart-meter channels: |V|, |I|, power factor with lead/lag and import/export, giving the angle theta_p = theta_i -
theta_v (FG24 eq. 5). P22 and F23 approximate the unknown voltage angle by zero, so theta_i = theta_p (FT26 2.5.1).
F23 fits only the in-phase (real) part of the equation ("Proj" in FG24's terms; FG24 footnote 5 says F23 was
written as a complex equation but implemented as Proj). With theta_v = 0 the in-phase equation is (FG24 eq. 6 with
the angle set to 0):

    V_s,t - |V_i,t| = sum_j ( R_ij a_j,t + X_ij b_j,t ),   a = |I| cos theta_p,  b = -|I| sin theta_p,

R = Re S >= 0 (resistance), X = Im S >= 0 (reactance), b > 0 for a lagging (inductive) load. P22 writes S with a
negative sign (FT26 4.2 remark); this spec uses the positive convention throughout and flips P22's inequalities.
FG24 footnote 2 says the lead/lag and import/export handling was miscalculated in P22 and F23; the published error is
not described, so it cannot be reproduced: we use the physically correct signs (Section 7 derives a, b from signed P,
Q).

No other preprocessing is described (no demeaning, filtering or outlier removal; FT26 2.4.7 notes P22 and F23 are
sensitive to impulse-like events, consistent with no filtering). Sampling interval of F23's data: not stated in the
open texts (FG24 4.1 and FT26 4.3.1 take five minutes, 288 samples per day, as typical; FT26 5.7.5 ran F23 on
real one-week windows at 48 and at 288 samples per day).

## 3. Sensitivity and transformer-voltage estimation (one convex program)

Unknowns: R, X symmetric N x N; delta in R^(T-1), delta_t = dV_s,t (the transformer-voltage increments). Residual
for meter i and step t:

    e_t,i = delta_t - dU_t,i - sum_j ( da_t,j R_ji + db_t,j X_ji ),   U = |V|.

Objective of F23 (FT26 eq. 2.41, P22's objective eq. 2.40 with the transformer voltage made unknown):

    minimise  || e ||_F + alpha || delta ||_2                                               (F)

The second term is the regularisation of the transformer voltage: it penalises the consecutive differences
V_s,t+1 - V_s,t (FG24 4.1 and FT26 4.3.1 describe F23's estimate as a fit with an alpha-weighted penalty on these
differences and use alpha = 0.01 when running F23; FT26 2.5.1 gives alpha of about 0.01 as the best-performing
value). Norms as written in FT26 eq. 2.41: unsquared Frobenius / Euclidean norms (a second-order-cone program,
solved by Gurobi). Both terms are voltages, so alpha is dimensionless and the same value applies in per unit.

Constraints (FT26 2.5.1: F23 keeps P22's eq. 2.35-2.37 and drops the weaker 2.38-2.39), for all meters i, j:

    (C1) R_ij >= 0,  X_ij >= 0                                    (FT26 eq. 2.35; FG24 eq. 14)
    (C2) R_ii >= R_ij,  X_ii >= X_ij   (i != j)                   (FT26 eq. 2.36; FG24 eq. 16)
    (C3) R_ii + R_jj - 2 R_ij >= 0,  same for X   (i < j)         (FT26 eq. 2.37; FG24 eq. 18)
    symmetry R_ij = R_ji, X_ij = X_ji by parametrisation           (FG24 eq. 15; S defined by shared paths)

(C3) is implied by (C2) (the sum of the two C2 rows (i, j) and (j, i) under symmetry). Amended (Section 13): its rows
are not passed to the solver; the feasible set and the minimiser are the same. NOT in F23: P22's negative
semi-definiteness of the doubly centred distance matrix (FT26 eq. 2.38) and triangle inequalities (eq. 2.39); Fang's
bound on the transformer-voltage level (FG24 eq. 19).

Identifiability (FT26 5.5, Theorem 5.1, shown there in general; for this real-part model it is immediate): adding
c to every entry of R and c * sum_j da_t,j to delta_t leaves every e_t,i unchanged (likewise for X with db). So the
data fix R and X only up to a common offset; the offset is set by the penalty alpha ||delta|| and bounded below by
(C1). Meter-to-meter distances D_ij (Section 4) do not depend on the offset; the root distances D_si = R_ii do.
Corrected (Section 13; the first text said the offset leaves the meter groups unchanged, which is false): every
grouping decision that involves s reads the offset. With R + c, Tpar(x under s) = |D_xs - mean_k (D_xk - D_sk)| moves
by 2c while the meter-pair tests do not move, so with the offset at the (C1) bound (zero trunk; seed 81: min R about
1e-11 of the median root depth) the parent-under-s test is small and the grouping hangs many meters directly under s.
The trees of `flynn` therefore depend on how the penalty and (C1) set an unidentifiable quantity, and part of the
difference between `flynn` and `flynn_v0` (where the measured V0 sets the offset) is the offset, not only the
transformer-voltage information. Every row records min R / median depth and, for the first candidate, the number of
decisions that hang a node directly under s (`first_par_under_s`). FT26 2.5.4's pair rule (Section 5.1) chooses the
pair without reading the offset (Lambda_xs = 2 range_k R_xk) but its relation test for a pair with s still reads it.

## 4. Distances

Nodes of the distance matrix: s and the N meters (FT26 eq. 2.14; FG24 eq. 17):

    D_ss = 0,  D_si = S_ii,  D_ij = S_ii + S_jj - 2 S_ij,

computed separately for the real part (Dr from R) and the imaginary part (Dx from X).

## 5. Recursive grouping with backtracking (candidate library)

Structure: P22's algorithm as given in FT26 Algorithm 1 (Section 2.5.4) with F23's three restrictions (FT26 2.5.4,
last paragraph). Decisions use the real part Dr only (FT26 2.5.4; FG24 3 says P22 and F23 grouped on the real part of
the sensitivities); Dx is carried along with the same update formulas (FT26 2.5.4: F23 keeps every updated distance
positive in its real and its imaginary part).

Node types: s (the root; may only be a parent, never a child or a sibling), meters (leaves; may only be children;
F23 restriction 1: two meters are never parent and child), hidden junctions (created by sibling joins; either).
Corrected (Section 13): FG24 3.1 and FT26 3.2.1 state a smaller invalid set, "a leaf is a parent, or the LV
transformer node is a child"; s never being a sibling is R (FT26 Fig. 3.1, its recursive-grouping example, merges s
and a leaf as siblings, step 4). Under the arms' pair rule allowing s-sibling joins changed no tree on the reviewer's
checks (A1_0, N0_0 and the 50 exact-metric trees); the labelled sensitivity rule LAMBDA allows them (Section 5.1).

State: active set K (roots of the subtrees built so far), initially {s} and all meters (|K| = N + 1; FT26 2.5.3 step
1, FG24 Fig. 1); Dr, Dx over all nodes; the edge list; the decision log. Hidden nodes are numbered -2, -3, ... in
creation order; s is -1; meters 0..N-1 (our builders' convention).

### 5.1 One decision (while |K| > 2)

For every unordered pair {i, j} of K, witnesses k in K \ {i, j} (FT26 eq. 2.45, 2.47):

    Phi_ijk = Dr_ik - Dr_jk
    Tsib_ij = max_k Phi_ijk - min_k Phi_ijk                  (sibling test; = Lambda_ij of FT26 eq. 2.45)
    m_ij    = mean_k Phi_ijk
    Tpar(i under j) = | Dr_ij - m_ij |,   Tpar(j under i) = | Dr_ij + m_ij |

Tpar follows FT26 eq. 2.47 (Dr_ij minus the mean of Phi); the explicit orientation and the absolute value are R (FT26
2.5.4 decides the child from the sign of Phi and from which node is a leaf; for i a child of j, Phi_ijk = +Dr_ij for
every k, so i is the child when m_ij > 0. FG24 3.2 states the opposite sign, which contradicts its own eq. 22; the
noiseless unit tests of Section 10 settle it). A relation is valid by the node types above; an invalid relation has
T = +inf, and Tpar_ij is the smaller of its valid orientations.

Choice, the arms' rule GLOBAL (R): among all valid decisions (SIB {i, j} with T = Tsib_ij; PAR (c under p) with T =
Tpar) take the smallest by the key (T, involves s, PAR before SIB, i, j). Within one pair this is FT26's rule (eq.
2.47 text): parent-child when Tpar <= Tsib, siblings otherwise. Across pairs it is the rule of FT26 3.2.1 (the
smallest error over all valid decisions).

Corrected sources (Section 13). No single source passage describes GLOBAL as built:
- FT26 3.2.1 ends its global rule with "Up to this point, the algorithm is the same as [27], [2]". In FT26's list
  [2] is F23 and [27] is Park et al. 2020 (which uses a threshold, not this rule; FG24, whose [27] is P22, has the same
  paragraph without that sentence, so the thesis citation may be a renumbering slip). That paragraph's errors are
  FG24/FT26's |Phi| forms (eq. 3.2-3.3, a 1/|K| mean), which the code does not take: GLOBAL combines FT26 2.5.4's
  formulas (eq. 2.47, a mean over K \ {i, j}) with FT26 3.2.1's selection.
- FT26 2.5.4, the dedicated description of P22 and F23: "[3] and [2] join a pair of nodes (i, j) that minimizes
  Lambda_ij", then parent-child if Tpar <= Tsib (Algorithm 1 line 6: parent-child only if Tpar < Tnoise, i.e. siblings
  on ties).
The first text's objection to the Lambda wording (the pair (s, x) has Lambda = 0 whenever s and x hang off the same
junction, and its only valid relation, x under s, would hang x directly under s) rests on the s-sibling ban, itself
R; with s allowed as a sibling (FT26 Fig. 3.1) the Lambda wording is coherent. The arms keep GLOBAL (the rows were
measured with it); the Lambda wording is built as the labelled sensitivity LAMBDA and reported beside every Flynn row
from the same fit (`lambda reading`); never an arm's row. The rule changes the trees (registration). LAMBDA (R where
noted): the pair with the smallest Tsib (= Lambda) over all pairs, s included; ties within the floor by (pairs whose
relation is parent-child first (R), i, j); its relation parent-child if the better valid Tpar <= Tsib + floor (FT26
2.5.4's text), else siblings; a sibling join with s makes a hidden node above s and the candidate is re-rooted at s
(the edges oriented away from s, lengths kept); restriction 3 may turn it into "far under s". With the tie order above
LAMBDA recovers all 50 exact-metric trees of Section 10 test 2 (the literal row-major tie order does not: the reviewer
found 16 of 50, zero-length splits at |K| = 3).

Reserve (FT26 eq. 2.48): if both relations of the chosen pair are valid, both T > 0 and
1/kappa <= Tpar/Tsib <= kappa, push (snapshot of the state, the pair, the other relation) on a stack. kappa = 10
in P22 and F23 (FT26 2.5.4). One alternative per decision: the same pair with the other relation (FT26 2.5.4: "both
possibilities of (i, j) being siblings and parent-child are considered ... the other relationship is reserved";
FT26 2.4.9: their backtracking only turns a sibling decision into parent-child, or the reverse). Corrected
citation (Section 13): FG24 3.1 says only that P22 and F23 "backtrack over at most one parent-child pair and at most
one sibling pair", and also that P22 "reserves every pair-relationship" within its threshold, which suggests
alternatives need not share the chosen pair; this conflicting reading is unverifiable (Section 12).

At |K| = 3 there is one witness, so Tsib = 0 for every pair and a sibling join wins unless restriction 3 below turns
it into a parent-child join; this is the method's behaviour, not a defect to repair.

### 5.2 Node join

SIB (i, j) (FG24 eq. 26-28; FT26 eq. 2.46; the mean over the witnesses replaces the noiseless single Phi):

    Dr_ih = (Dr_ij + m_ij) / 2,   Dr_jh = Dr_ij - Dr_ih,
    Dr_lh = (Dr_il - Dr_ih + Dr_jl - Dr_jh) / 2   for every other active node l,

and the same for Dx with its own mean of Dx_ik - Dx_jk. FG24 eq. 28 updates every discovered node; only the active
ones are ever read again, so updating the active ones gives the same output.

- F23 restriction 3 / P22's minimum edge (FT26 Algorithm 1 lines 27-31: a sibling join needs Dr_ih > eps_r and
  Dr_jh > eps_r, otherwise it becomes parent-child): test the raw values; if one fails, join as PAR with the node
  nearer to h (smaller raw Dr to h) as the parent when that node may be a parent; if it is a meter, keep SIB (R).
- F23 restriction 2: clip every new distance at 0 (real and imaginary parts) after the test.
- Edges (h, i, Dr_ih, Dx_ih), (h, j, Dr_jh, Dx_jh); K <- K \ {i, j} + {h}.

PAR (c under p): edge (p, c, Dr_pc, Dx_pc); K <- K \ {c}; no distance changes (FG24 3.2).

|K| = 2: join the two remaining nodes by an edge (Dr, Dx between them, clipped at 0); one of them is always s.
The candidate is complete: append it to the library (edges, decision log).

### 5.3 Backtracking and the candidate cap

After each complete candidate (FT26 Algorithm 1 lines 16-22; FG24 Fig. 2 shows one such step): if the stack is not
empty and the library has fewer than N_c candidates, pop the LAST entry (last in, first out), restore its state,
apply its reserved relation to its pair without pushing it again, and continue the forward loop of 5.1 (later
ambiguous decisions push as usual). Stop when the stack is empty or the library holds N_c candidates. This explores
a binary decision tree depth first, latest decision first.

N_c: F23's own limit is not in the open texts. FT26 3.2.3 introduces the cap N_c as Fang's own addition (an input
of FG24's grouping algorithm), and FG24 5.2 / FT26 4.3.3 report F23 running over 24 hours on some instances, which
fits an uncapped search. A cap is needed here: N_c = 500, the cap Fang applied to every algorithm, F23's included,
in FT26 3.6.1 (each algorithm produced at most 500 topologies). Also a wall-time guard (600 s per case-point, R).
A hit of either is recorded (`cap_hit`, `wall_hit`), never hidden.

Duplicates (different decision sequences giving the same meter groups) stay in the library; their count is reported.

## 6. Candidate figures of merit and the final selection

P22's four features, which F23 uses unchanged (FT26 3.3.2 and FG24 5.1 state that both share one feature set;
FT26 2.5.4 eq. 2.49-2.54). For candidate G, S(G) = R(G) + j X(G) is built from the candidate's edge lengths:
S(G)_ij = sum of (Dr, Dx) edge lengths on the shared part of the paths s->i and s->j (FT26 eq. 2.34; using the
edges, not RG's running D, is R).

- F_sen(G) = || delta_hat 1' - dU - da R(G) - db X(G) ||_F: the objective of Section 3 evaluated at S(G) (FT26 eq.
  2.49; delta_hat from Section 3, or dV0 for `flynn_v0`).
- F_mea(G) = || U - U_hat(G) ||_F (FT26 eq. 2.50), U_hat from a backward/forward sweep (FT26 ref. [88]) with the
  measured currents: with fixed current injections one sweep is exact, so
  U_hat_i,t = | V_hat_s,t - sum_j S(G)_ij (a_j,t - j b_j,t) |. V_hat_s levels (R): `flynn`:
  V_hat_s,t = c0 + sum_(tau<t) delta_hat_tau with c0 = mean over i, t of (U_i,t + (R(G) a + X(G) b)_i,t - sum_(tau<t)
  delta_hat_tau); `flynn_v0`: the measured V0.
- F_pro(G) = || P_V - P_hat_V(G) ||_F, P_V[t, i, j] = sign(U_i,t - U_j,t) over i != j and all t (FT26 eq. 2.51).
- F_cor(G) = || C_V - C_hat_V(G) ||_F, C the correlation matrix over time of the demeaned U (FT26 eq. 2.52-2.53).

Selection: argmin over the library of beta_sen F_sen + beta_mea F_mea + beta_pro F_pro + beta_cor F_cor (FT26
eq. 2.54), with beta from a logistic regression on training data (FT26 2.5.4). The beta values of P22 / F23 are not
in any open text. Hence (orchestrator's decision 4):

- original: beta = (1, 0, 0, 0), the candidate with the smallest F_sen (the data-fit objective, P22's first
  feature; R). Ties: the earliest candidate. "Simplest published rule" is a judgement: FT26 2.4.9 also cites
  selection by the smallest voltage mismatch (its ref. [82], a different method), which corresponds to F_mea.
- calibrated: beta fitted on seeds 81-83 (Section 8).

Diagnostics per case-point (never a row of their own): the first candidate (the greedy grouping before any
backtracking), the library size, distinct trees, the selected index, and, labelled truth-selected, the library's best
candidate by MAST.

## 7. Mapping to our data

`passive_baselines.run_baseline(method, P, Q, Y, V0sq)` receives a case-point's passive history as
`node_study.Simulator(f).history()` makes it (builder_tol.py, track C, reads it the same way):

- P, Q: T x n, per unit on BASE_MVA = 0.2 MVA, consumption positive (negative = export, e.g. the M-set microgrid
  nodes), hourly means of four quarter-hour AC power flows (physics.hourly), with meter gain (0.3%) and noise (0.5%).
- Y = V0_meas^2 - V_meas^2 (T x n), V0sq = V0_meas^2 (T): the meters' and the PCC's measured voltages (gain and noise
  0.05%), per unit.
- T = 24 d contiguous hours: 192, 144, 120 for d = 8, 6, 5; differences give T - 1 = 191, 143, 119 rows per meter.
- Meters are terminal (leaves); the PCC (root -1) is the transformer node s; our r, x are true per unit (since
  7c989bf).

Paper quantity from ours (theta_v = 0, single phase):

    U = |V_i,t| = sqrt(V0sq_t - Y_t,i)        (exact: undoes Y; `flynn` uses V0sq for nothing else)
    |I| = sqrt(P^2 + Q^2) / U,  theta_p = -atan2(Q, P)  (lagging for Q > 0; export puts it in quadrant 2 or 3)
    a = |I| cos theta_p = P / U,   b = -|I| sin theta_p = Q / U
    dU, da, db: consecutive differences over the hours
    `flynn_v0` only: V0 = sqrt(V0sq), dV0 its consecutive differences

Output: the selected candidate's edges (parent, child, length) with s = -1, meters 0..n-1, hidden -2, -3, ...;
family = builders.tree_family(edges, n, -inf) (every built subtree kept, as for Park); run_baseline turns it into
`tree = list(lines_of(family, n))`. Measures: as builder_tol.measure does (MAST meters kept first, then right paths,
right paths behind the cabinet lines, line F1, false lines, cabinet lines found, exact tree).

Differences from the publication's setting (all recorded in the registration):

1. Interval: one hour (mean of four quarter-hours) against F23's smart-meter interval (FG24: five minutes typical);
   119-191 increments against 336 or 2,016 samples in FT26 5.7.5's one-week real-data runs of F23. Hourly means
   smooth fast load changes.
2. Single phase: our feeders are balanced single-phase equivalents, which matches F23's single-phase model (FG24 1.1:
   F23's simulations decoupled the phases with ideal ground stakes). No phase-identification step is run. E15's
   three-phase EDP feeders, if ever run, go in as one single-phase model, as for the other baselines.
3. F23 sees |V|, |I| and the power factor; ours are formed exactly from P, Q and |V| (the same information, without
   F23's lead/lag error).
4. E8's unmetered load breaks the model's premise of no injection at unmetered nodes; F23 ignores the PCC's P, Q,
   as published.
5. The other baselines (RG, RNJ, Park) are given V0; the original `flynn` is not, by design (decision 1).
6. Our synthetic Q is close to 0.3 P per meter, so X is weakly identified; decisions use Dr only, as published.

## 8. Parameters: the original rows' values and tuning (calibrated)

"Original" = the publication's own value where an open text gives it, otherwise the value marked R (D21 asks for the
publication's defaults; for eps_r, the wall guard and beta no open text gives one, so the original row is labelled
"eps_r unpublished, set to 0 (R)" wherever it is reported, never "the publication's default").

| parameter | symbol | original | source |
|---|---|---|---|
| angle approximation | theta_v | 0 | FT26 2.5.1 |
| fitted component | | in-phase (real) part only | FG24 footnote 5 |
| differencing | d | consecutive samples | FT26 eq. 2.10, 4.5.3.3; pairing R |
| transformer-voltage penalty | alpha | 0.01 | FG24 4.1, FT26 4.3.1 (Fang's run of F23); FT26 2.5.1 |
| norms in (F) | | unsquared, as FT26 eq. 2.41 | FT26 eq. 2.41 |
| constraints | | C1-C3 + symmetry | FT26 2.5.1 |
| backtracking ratio | kappa | 10 | FT26 2.5.4 |
| minimum sibling edge | eps_r | 0 pu | R, NOT a published value (P22 Alg. 1 takes "a minimum resistance value for an edge" as an input and F23's restriction 3 implies a positive one; its value is not in any open text). At 0 a junction of three or more children is split into nested nodes even on noiseless AC data (test 3) |
| pair rule | | GLOBAL | R (Section 5.1; LAMBDA = FT26 2.5.4's wording, labelled sensitivity) |
| candidate cap | N_c | 500 | FT26 3.6.1 (Fang's cap for F23); F23's own: none known |
| wall guard | | 600 s per case-point | R |
| selection weights | beta | (1, 0, 0, 0) | R (decision 4); published as fitted, values not open |

Tuning parameters (calibrated, D21 protocol: seeds 81-83, layouts L8, two per seed, pool dev, each length 8, 6, 5
separately; fixed and committed before any seed 84-86 row; refuse seeds above 92):

- eps_r: grid {0, .01, .02, .04, .08, .16} x the median of the fitted root depths R_hat_ii (the fraction-of-median-
  depth form of builder_tol's GRID). It is the grouping's tolerance, the analogue of RG's.
- alpha (`flynn` only): grid {0.001, 0.01, 0.1}.
- beta: after eps_r and alpha are fixed, one beta per length: per library, the four features as z-scores (0 when a
  feature is constant in the library); label 1 for every candidate whose MAST meters kept equals the library's
  maximum; unpenalised logistic regression by Newton / IRLS in numpy (a ridge of 1e-6 only if Newton does not
  converge; not a QP, so no Gurobi); select argmax beta . z.
- kappa and N_c stay at 10 and 500 (search budget, not fitted).

Choice criterion for (eps_r, alpha), with the F_sen selection, as builder_tol's `choose`: (1) most MAST meters kept
pooled over the length's 48 tuning case-points; ties (equal integers) by (2) the higher mean line F1 (exact), (3)
fewer false lines, (4) the value nearest the original (eps_r smaller, alpha nearer 0.01). The tuning file records
the grid, the criterion, beta and the commit.

## 9. `flynn_v0` (labelled sensitivity)

Identical to `flynn` except: delta is fixed to dV0 (our measured PCC voltage's consecutive differences); the alpha
term is dropped, so Section 3 becomes the convex QP min ||e||_F^2 subject to C1-C3 (same minimiser as ||e||_F);
V_hat_s = V0 in F_mea. With the root voltage known the common offset of Section 3 is fixed by the data. Calibration
as in Section 8 without alpha. It is never the "original" row.

## 10. Implementation plan

New module `ptid/runs/flynn.py` (LF; imports gurobipy, numpy, scipy.sparse, ptid.method.model.env,
ptid.method.builders.tree_family; nothing in ptid/method changes, so random_dev_compare's method hash stays):

    ALPHA, KAPPA, EPS_R, N_CANDIDATES, WALL_S, BETA = 0.01, 10., 0., 500, 600., (1., 0., 0., 0.)

    def inputs(P, Q, Y, V0sq):            # -> U, a, b, V0 (Section 7); ValueError if V0sq - Y <= 0
    def differences(U, a, b, V0):         # -> dU, da, db, dV0 (T-1 rows)
    def sensitivity(dU, da, db, alpha, dVs, diagnostics):   # -> R, X, delta (Section 3; dVs None for flynn)
    def distances(R, X):                  # -> Dr, Dx, (n+1) x (n+1), index 0 = s
    def grouping(Dr, Dx, n, kappa, eps_r, n_max, wall, diagnostics):   # -> library (Section 5)
    def features(candidate, data, delta, V0, which):                  # -> dict of F_sen, F_mea, F_pro, F_cor
    def select(library, feats, beta):     # -> index (ties: earliest)
    def run(P, Q, Y, V0sq, known_v0=False, params=None, diagnostics=None):   # -> family
    def selfcheck():                      # noiseless linear feeder: exact tree, S to 1e-6

Gurobi (every QP and the cone program; never SciPy optimisers): variables z = [R upper triangle (incl. diagonal,
n(n+1)/2, lb 0), X likewise, delta (T-1, free; absent in `flynn_v0`)]; residual variables e (n(T-1), free) with the
sparse equality e = M z - c (row (t, i): +1 on delta_t, -da_t,j on R_(min(i,j),max(i,j)), -db_t,j on X_(...) for every
j; c = dU, or dU - dV0 broadcast for `flynn_v0`); (C2), (C3) as sparse inequality blocks. `flynn`: auxiliary u, w >= 0,
e.e <= u^2, delta.delta <= w^2, minimise u + alpha w (Gurobi recognises both as second-order cones). `flynn_v0`:
minimise e.e. Scale rows by 1/rms(dU) and the R, X columns by rms(da, db) so coefficients are near 1, and unscale.
Params: Threads 1, Method 2 (barrier), BarConvTol 1e-10, BarQCPConvTol 1e-9, Crossover 0; on status NUMERIC resolve
once with NumericFocus 3 (as builders.r_hat); OPTIMAL or SUBOPTIMAL else RuntimeError (run_baseline then reports
status "failed"). Record status, objective, seconds, barrier iterations, maximum violation, min R (offset at bound?).

Amended (Section 13), as built: BarQCPConvTol 1e-8 (module constant BARRIER); no residual variables: the fit term is
passed as its Hessian (QP) or as a pivoted-Cholesky factor F with ||F x - g||^2 + r0 = ||e||^2 (cone program;
flynn.fit_form and flynn.factor), the same minimiser up to LAPACK dpstrf's rank tolerance (rank and null_dimension
recorded; null_dimension is 2 for `flynn`, the offsets of R and X, plus the directions left open by collinear meters);
(C3) not passed (implied by C2).

Grouping: preallocate Dr, Dx of size (2n+1)^2 (at most n-1 hidden nodes); one decision vectorised over the active
block as passive_baselines.park_grouping does (Phi tensor with the i, j witnesses masked); snapshot = copies of K,
the two matrices, edges, next hidden id, log. Fully deterministic (no random numbers).

Branch in `passive_baselines.run_baseline` (no other line of the file changes; the import is lazy so the other
methods' import graph is unchanged):

    elif method in ("flynn", "flynn_v0"):
        from ptid.runs import flynn
        family = flynn.run(P, Q, Y, V0sq, known_v0=method == "flynn_v0", params=params, diagnostics=diagnostics)

with one keyword added to the signature, `run_baseline(method, P, Q, Y, V0sq, params=None)`: None = original; a dict
(eps_r, alpha, beta) only for the two Flynn arms (ValueError for any other method). Same return dict (method, status,
tree, diagnostics, seconds). Note: random_dev_compare.contract hashes passive_baselines.py, so its stored rows no longer
match a resumed run's contract after this edit (provenance only; their trees do not change).

Tests, `ptid/tests/test_flynn.py` (no case with a seed above 92 is built anywhere):

1. Linear exact: a hand tree of 7-9 meters with a junction of three children (needs a parent-child join), a
   junction under a junction and a trunk; data from the exact real-part model with smooth V_s and positive a, b
   (T = 200). `flynn_v0`: R, X to 1e-6 relative; `flynn`: meter distances D_ij to 1e-6 and R up to the common offset;
   first candidate and selected candidate = the true meter groups.
2. Grouping on exact tree metrics: 50 random trees (hidden nodes of degree >= 3, meters as leaves, 5-30 meters):
   the first candidate is exact; library <= N_c and contains the truth. Settles the orientation sign of 5.1.
3. AC noiseless: a small feeder through physics.power_flow (trunk, a cabinet, laterals, service cables, base 0.4 kV /
   0.2 MVA as node_study.network), quarter-hour loads to hourly means, readings formed as Meters.read without
   errors; run_baseline("flynn") and ("flynn_v0") return the true meter groups (FT26 Table 2.2 lists exact recovery in
   the noiseless case for F23, entered there as Cassidy et al. (2023)).
4. Backtracking order: a hand-made Dr with one, then two ambiguous decisions: 2, then 4 candidates in LIFO order,
   each differing from its parent exactly at the inverted decision.
5. Validity on every candidate: no meter has a child, s is never a child, edges = nodes - 1, the family is laminar
   (sets.laminar), every meter reached.
6. Invariance (existing methods bit-identical): a golden JSON (inputs from seeded numpy and passive_baselines'
   selfcheck feeder; outputs of run_baseline for park, rg, nj, rnj: status, tree, diagnostics; and
   builders.builder_trees' nine trees) written at the parent commit 96071c4 before passive_baselines.py is edited,
   committed under ptid/tests/data (no local paths); the test asserts exact equality (floats via repr). Plus
   passive_baselines.selfcheck()["passed"]. As built (Section 13): ptid/tests/golden/passive_baselines_96071c4.json;
   exact on the platform it was written on (win32), elsewhere statuses, trees, errors and ints exact and floats to a
   relative 1e-12 (another BLAS or CPU may move the last bit), the largest difference reported.
7. Failure paths: V0sq - Y <= 0 or constant data give status "failed", no exception; params for another method
   are refused. As built (Section 13): also one power factor at every meter (the guard), a nonfinite reading, one
   meter, and the program stopped at a barrier iteration limit of 1 (the real status check); malformed params raise
   ValueError; collinear meters that leave R fixed run (one fixed-PF meter, two at one PF with their pair listed, a
   different fixed PF at every meter, Q = 0 everywhere).
8. As built (Section 13): the labelled sensitivity LAMBDA on the 50 exact-metric trees (exact) and on noisy metrics
   (valid, rooted at s); reuse of a fit (`fitted`) gives the fresh library and refuses another arm's or alpha's fit.

Runner (later, outside this workflow): builder_tol-style per case-point rows (Simulator(f).history(), run_baseline,
measure), MAST first; the grid mode on 81-83 only; apply mode only with a committed tuning file.

## 11. Complexity

- Program (F): n(n+1) + (T-1) variables plus n(T-1) residuals, n(T-1) equality rows with 2n+1 non-zeros each,
  3n(n-1) inequality rows. For n = 50, T = 192: 2,741 + 9,550 variables, about 1e6 non-zeros; seconds with barrier.
  Amended (Section 13), as built: no residuals; the dense fit Hessian is N x N with N = n(n+1) + (T-1) for `flynn`
  (n(n+1) for `flynn_v0`), held in up to three dense copies while the factor is built (H, dpstrf's output, its first
  rank rows), 8 N^2 bytes each: N = 2,947 (n = 52, T = 192) is 69 MB, N = 5,741 (n = 74) 264 MB, N = 6,353 (n = 78,
  an EDP layout) 323 MB; 2n(n-1) order rows (C2). Seed 81, one thread, 8 days: about 70 s for `flynn` at n = 52 and
  670 s at n = 74, `flynn_v0` about half; barrier time grows about as N^3, so n = 78 extrapolates to about 15
  minutes, near the 20-minute limit of one local run (not measured). Check peak memory and time on the largest feeder before scheduling a calibration (server). eps_r,
  beta and the pair rule reuse one fit (flynn.library(..., fitted=...)).
- One forward grouping: sum over |K| of O(|K|^3) = O(n^4) (FT26 eq. 3.42). Backtracking restarts from the popped depth,
  so N_c candidates cost at most O(N_c n^4) (FT26 eq. 3.43), much less in practice (late decisions pop first).
- Features: O(n^2 T) per candidate for each; F_pro is O(n^2 T) sign comparisons. FG24 5.2: in F23's own
  implementation the selection took 82-98% of the time.

## 12. Elements no open text fixes (reported to the user)

1. F23's and P22's full texts were not read (not legitimately open); everything is from FG24 and FT26.
2. Whether F23 fits differenced data with delta = dV_s as unknowns (this spec, FT26 eq. 2.41 and FT26 4.5.3.3's
   remark on F23's differenced input) or levels V_s,t with a penalty on V_s,t+1 - V_s,t (FG24 4.1's wording); and
   which time pairs are differenced (consecutive assumed).
3. The norm form of (F): unsquared (FT26 eq. 2.41 as printed) vs squared or L1 (FG24 4.1 and FT26 4.3.1 write
   alpha |V_s,t+1 - V_s,t|); alpha = 0.01 is Fang's choice when running F23 (FT26: about 0.01), chosen in his
   implementation of that absolute-value form, not taken from F23 itself. Between an L1 and our L2 penalty the
   effective strength of the same alpha differs by up to sqrt(T - 1), about 11-14 here (119-191 differences). The
   original `flynn` is a second-order-cone program, not a quadratic program; alpha means different things in the
   squared and unsquared forms. Because the penalty sets the unidentifiable offset of R (Section 3), the form matters
   for `flynn`'s trees.
4. F23's lead/lag and import/export handling (FG24 footnote 2 calls it miscalculated, without detail). Built with
   the physical sign, U_s - U_i = R a + X b with b = Q / U. One concrete candidate for the published error: FT26 eq.
   2.33 as printed, with S = -Z (eq. 2.34) and FT26's angle convention (theta_i negative when lagging), gives
   R a - X b, the opposite sign on the X term; FT26 eq. 2.41 also mixes the positive form with constraints written
   for the negative S. With our Q close to 0.3 P, the literal sign mostly folds about 0.3 X into R. Not run.
5. Symmetry of S as an explicit constraint in F23 (FG24 eq. 15 has it; FT26's list for F23 does not mention it).
6. The pair rule (Section 5.1). Built for the arms: GLOBAL, the smallest error over all valid decisions (FT26 3.2.1's
   selection, which that section says F23 shares, with FT26 2.5.4's formulas), with the tie order (T within the
   floor, decisions involving s last, PAR before SIB, indices) as reconstructed. FT26 2.5.4, the dedicated
   description, words it as the pair with the smallest Lambda, then its relation. No single passage describes the
   built combination. The rule changes the rows: LAMBDA is reported beside every Flynn row as a labelled sensitivity
   from the same fit (registration: seed-81 numbers; Section 13). On seed 81 every LAMBDA library stopped at the
   500-candidate cap (16 of 16; no GLOBAL library did), so the lambda readings also depend on the cap of item 9.
   Which one is "the published algorithm" is a judgement for the user.
7. Tpar's exact form (absolute value; the better of the two valid orientations; orientation sign: the code makes i the
   child when mean Phi > 0, physically right and agreeing with FG24 eq. 22 / FT26 eq. 3.1 but against the sentences of
   FG24 3.2 and FT26 3.2.2); FG24's variants with |Phi| (eq. 23-24) are Fang's, not used. Restriction 2 clips at 0
   although the source says "positive".
8. eps_r's value: unpublished, the original row uses 0 (R; labelled so wherever reported); what happens when the near
   node of a too-short sibling join is a meter (R: stay sibling).
9. F23's candidate cap (none known; 500 from FT26 3.6.1; FG24 5.2 reports F23 runs over 24 h, which fits an uncapped
   search) and any other F23 change to P22's grouping beyond the three restrictions FT26 2.5.4 lists (FG24 1.1
   describes P22 and F23 together). The wall guard (600 s, R) can cut the published search short; when it is hit the
   library depends on the machine's speed (not deterministic). cap_hit and wall_hit are in every row and table.
10. S(G) built from the candidate's edges; the voltage features' sweep details (V_s level for `flynn`, the current
    angles, F_mea from the measured currents in one sweep, demeaning in F_cor although FT26 eq. 2.52 prints
    VV'/(T - 1) without it); the beta values and the regression's labels and scaling (z-scores per library) in P22 /
    F23; the original selection argmin F_sen (R; FT26 2.4.9 also cites selection by voltage mismatch, i.e. F_mea).
11. F23's sampling interval and sample counts on real data; whether F23 drops any samples or events.
12. s never a sibling (R; FG24 3.1 and FT26 3.2.1 invalid only "a leaf as parent, s as child"; FT26 Fig. 3.1 merges
    s as a sibling). It changed no tree under GLOBAL on the checks made; LAMBDA allows it.
13. The backtracking alternative: the same pair's other relation (FT26 2.5.4, 2.4.9); FG24 3.1's wording ("at most
    one parent-child pair and at most one sibling pair"; P22 "reserves every pair-relationship" within its threshold)
    suggests alternatives need not share the chosen pair. Unverifiable; effect not measured.
14. Tie direction within one pair: FT26 2.5.4's text takes parent-child when Tpar <= Tsib (built), Algorithm 1 line 6
    only when Tpar < Tnoise (siblings on ties). Matters only on exact data.
15. The numerical floor FLOOR = 1e-9 x the median fitted root depth (ties, "too short", reserve threshold): an
    implementation detail with no open value; it moves nothing on noisy data.
16. The identifiability guard (ours): meters with collinear or zero (dP/U, dQ/U) steps are listed with their kind and
    the meter pairs whose R_ij the data cannot fix; the run fails only when no R_ij is fixed (one power factor at every
    meter, or constant data). F23 has no such check and would return a tree; such rows are counted as "failed
    (guard)", never as F23 failures. A pair left unfixed (two meters at one fixed power factor) is set by the solver,
    not by the data, as it would be in F23.
17. The common offset of R is unidentifiable (FT26 Theorem 5.1) and decisions involving s read it (Section 3): the
    original `flynn`'s trees depend on how the penalty and (C1) set it; `flynn_v0` fixes it from the measured V0. The
    flynn vs flynn_v0 difference is not only the transformer-voltage information.
18. Duplicates: when restriction 3 turns a sibling join into a parent-child join, the reserved alternative can equal
    the executed join; backtracking then repeats a candidate (Algorithm 1 as described does the same: it reserves
    before Node Join applies restriction 3). Kept; distinct trees are counted, the cap counts duplicates.

## 13. Amendments after the first rows (dated; the text above is corrected in place)

Amendments made after seed-81 rows existed. None changes the publication's model; the ones marked "rows" change what a
row holds or how it is counted.

2026-12-18, commit 31d25ea (the first implementer, after the first seed-81 rows):
- BarQCPConvTol 1e-8 instead of 1e-9 (Section 10). At 1e-9 the barrier stalled on seed 81's N0_0 at 8 days
  (49 iterations, 314 s); 1e-8 gave the same library and tree in 17 iterations and 100 s; 1e-7 changed the library.
- (C3) rows not passed to Gurobi (implied by C2; same feasible set and minimiser), and the compact program form
  (fit_form, factor; same minimiser, checked on A1_0).
- Identifiability guard version 2 (version 1 failed a case when any meter was collinear; seed 81's M0_0 failed so):
  fail only when every meter is collinear, list the collinear meters.

2026-12-18 (about 18:00 UTC), after two independent reviews of 683fae6, a77c9d7 and 31d25ea:
- Corrections of this text: Section 3 (the offset does move decisions involving s), Section 5 (s never a sibling is
  R), Section 5.1 (the sources of the pair rule and of the same-pair alternative), Section 8 (eps_r 0 is not a
  published value; the original row is labelled "eps_r unpublished, set to 0 (R)"), Section 12 (items 3, 4, 6-10
  extended; 12-18 added).
- Labelled sensitivity LAMBDA (Section 5.1; flynn.grouping(rule="lambda"), also library() and run()): FT26 2.5.4's
  wording of the pair rule with s allowed as a sibling; reported from the same fit beside every Flynn row of
  diagnostics/flynn_check.py, never an arm's row. The arms' rule is unchanged (GLOBAL); their trees are unchanged.
- Identifiability guard version 3 (rows): collinear meters classified (constant, no Q steps, no P steps, a fixed ratio
  Q/P); unidentified_pairs lists the meter pairs whose R_ij the data cannot fix (both collinear with one nonzero ratio
  within a relative 1e-9, or one constant and the other collinear); the run fails only when no pair is fixed. Q = 0
  everywhere (R fixed) and a different fixed power factor at every meter (R fixed by symmetry) now run; seed 81's
  M0_0 and M2p_0 are unchanged (they ran under version 2). The guard's error text starts "unidentifiable
  sensitivities"; tables count it as "failed (guard)".
- Diagnostics added (rows): first_par_under_s and first_decisions (the first candidate's decisions that hang a node
  under s, of all), s_sibling (LAMBDA only), collinear_kinds, collinear_ratios, unidentified_pairs, pair_rule (LAMBDA
  only).
- library(..., fitted=...) reuses an earlier fit of the same data, arm and alpha (calibration: eps_r, beta and the
  pair rule only change the grouping and the selection). Malformed tuning parameters raise ValueError.
- flynn_check.py (rows, tables): a failed case-point counts as nothing found (0 meters kept, F1 0) in the pooled
  MAST accuracy, the solved-only row printed second; failures classed as guard, solver or data; cap and wall hits,
  the solver table (status, iterations, null dimension, min R / median depth, decisions under s) and the lambda
  readings in the tables; only the tuning cases are allowed (seeds 81-83, layouts L8, pool dev) until Flynn's
  calibration is committed; --save-fits keeps each fit in a git-ignored .npz; table merges files per case-point.
- Test changes: the noiseless AC "wide" check lists the allowed junction splits explicitly (it accepted any line
  before); the real barrier status check replaces a stub; truly constant data; the guard's cases; LAMBDA and fit
  reuse; the golden test exact on its own platform, floats to a relative 1e-12 elsewhere.

2026-12-18 (about 18:40 UTC), the same review round, completed (no change to either arm or to LAMBDA):
- flynn_check.py's pooled table counts, per Flynn method, the case-points whose library stopped at the candidate cap
  or the wall guard (search limits that are not F23's own), so they are read apart (tables).
- Section 11: the as-built program size, memory and time, and the advice to check the largest feeder before a
  calibration is scheduled.
- The seed-81 check was rerun at 95cbcb5 with the lambda readings (8 passive days, instance _0 of each L8 layout;
  registration). Both arms' 16 rows are identical to those of 31d25ea (trees, library sizes, selected candidates and
  program objectives bit for bit). Pooled MAST meters kept: `flynn` 93/498 (0.187), its lambda reading 98/498
  (0.197); `flynn_v0` 88/498 (0.177), its lambda reading 146/498 (0.293); rg 173/498, rnj 155/498 for reference. The
  lambda readings add false lines (86 and 106 against 29 and 21) and every LAMBDA library hit the 500 cap. The rule
  matters little for `flynn`, whose offset sits at the (C1) bound (Section 3: the relation test of a pair with s
  still reads it), and much for `flynn_v0`. M2p_0's two fixed-power-factor meters (21, 38) share one ratio: their
  R_ij is listed as unfixed (set by the solver, not the data).
