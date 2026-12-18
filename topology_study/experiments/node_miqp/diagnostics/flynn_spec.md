# Flynn et al. (2023) as a passive baseline: implementation spec (P0, D21)

Written 2026-12-18, before any Flynn code or row. Purpose: an implementer can build the baseline from this file alone.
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

(C3) is implied by (C2); keep it (it is in the publication's list). NOT in F23: P22's negative semi-definiteness of
the doubly centred distance matrix (FT26 eq. 2.38) and triangle inequalities (eq. 2.39); Fang's bound on the
transformer-voltage level (FG24 eq. 19).

Identifiability (FT26 5.5, Theorem 5.1, shown there in general; for this real-part model it is immediate): adding
c to every entry of R and c * sum_j da_t,j to delta_t leaves every e_t,i unchanged (likewise for X with db). So the
data fix R and X only up to a common offset; the offset is set by the penalty alpha ||delta|| and bounded below by
(C1). Meter-to-meter distances D_ij (Section 4) do not depend on the offset; the root distances D_si = R_ii do. With
the offset at the (C1) bound the root sits at the top junction (zero trunk), which leaves the meter groups unchanged.
Consequence for our data: where the PCC voltage moves with the total load (our synthetic V0 has a daily term in phase
with the load), the penalty can move the offset; `flynn_v0` removes this freedom.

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
FG24 3.1 states the same invalid set (a leaf as parent, the transformer as child).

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

Choice (R where noted): among all valid decisions (SIB {i, j} with T = Tsib_ij; PAR (c under p) with T = Tpar) take
the smallest by the key (T, involves s, PAR before SIB, i, j). Within one pair this is FT26's rule (eq. 2.47 text):
parent-child when Tpar <= Tsib, siblings otherwise. Across pairs it is the rule of FT26 3.2.1 (the smallest error
over all valid decisions), which FT26 says F23 shares up to that point; FT26 2.5.4 instead words it as joining the
pair with the smallest Lambda. The two readings differ only when the Lambda-minimising pair's valid relation is
worse than another pair's: with s in K the pair (s, x) has Lambda = 0 whenever s and x hang off the
same junction, while its only valid relation (x under s) has a large Tpar, so the Lambda reading would hang x
directly under s. The key's second entry (decisions with s last) keeps s's join to the end.

Reserve (FT26 eq. 2.48): if both relations of the chosen pair are valid, both T > 0 and
1/kappa <= Tpar/Tsib <= kappa, push (snapshot of the state, the pair, the other relation) on a stack. kappa = 10
in P22 and F23 (FT26 2.5.4). One alternative per decision: the same pair with the other relation (FG24 3.1: P22 and
F23 backtrack over at most one parent-child and one sibling alternative).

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
  feature, the simplest published rule; R). Ties: the earliest candidate.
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

## 8. Parameters: published defaults (original) and tuning (calibrated)

| parameter | symbol | original | source |
|---|---|---|---|
| angle approximation | theta_v | 0 | FT26 2.5.1 |
| fitted component | | in-phase (real) part only | FG24 footnote 5 |
| differencing | d | consecutive samples | FT26 eq. 2.10, 4.5.3.3; pairing R |
| transformer-voltage penalty | alpha | 0.01 | FG24 4.1, FT26 4.3.1 (Fang's run of F23); FT26 2.5.1 |
| norms in (F) | | unsquared, as FT26 eq. 2.41 | FT26 eq. 2.41 |
| constraints | | C1-C3 + symmetry | FT26 2.5.1 |
| backtracking ratio | kappa | 10 | FT26 2.5.4 |
| minimum sibling edge | eps_r | 0 pu | R (P22 Alg. 1 input, F23 restriction 3; value not published openly) |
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
   passive_baselines.selfcheck()["passed"].
7. Failure paths: V0sq - Y <= 0 or constant data give status "failed", no exception; params for another method
   are refused.

Runner (later, outside this workflow): builder_tol-style per case-point rows (Simulator(f).history(), run_baseline,
measure), MAST first; the grid mode on 81-83 only; apply mode only with a committed tuning file.

## 11. Complexity

- Program (F): n(n+1) + (T-1) variables plus n(T-1) residuals, n(T-1) equality rows with 2n+1 non-zeros each,
  3n(n-1) inequality rows. For n = 50, T = 192: 2,741 + 9,550 variables, about 1e6 non-zeros; seconds with barrier.
- One forward grouping: sum over |K| of O(|K|^3) = O(n^4) (FT26 eq. 3.42). Backtracking restarts from the popped depth,
  so N_c candidates cost at most O(N_c n^4) (FT26 eq. 3.43), much less in practice (late decisions pop first).
- Features: O(n^2 T) per candidate for each; F_pro is O(n^2 T) sign comparisons. FG24 5.2: in F23's own
  implementation the selection took 82-98% of the time.

## 12. Elements no open text fixes (reported to the user)

1. F23's and P22's full texts were not read (not legitimately open); everything is from FG24 and FT26.
2. Whether F23 fits differenced data with delta = dV_s as unknowns (this spec, FT26 eq. 2.41 and FT26 4.5.3.3's
   remark on F23's differenced input) or levels V_s,t with a penalty on V_s,t+1 - V_s,t (FG24 4.1's wording); and
   which time pairs are differenced (consecutive assumed).
3. The norm form of (F): unsquared (FT26 eq. 2.41 as printed) vs squared or L1 (FG24 4.1 writes an absolute
   difference);   alpha = 0.01 is Fang's choice when running F23 (FT26: about 0.01), not taken from F23 itself.
4. F23's lead/lag and import/export handling (FG24 footnote 2 calls it miscalculated, without detail).
5. Symmetry of S as an explicit constraint in F23 (FG24 eq. 15 has it; FT26's list for F23 does not mention it).
6. The pair rule: smallest error over all valid decisions (FT26 3.2.1) vs the pair with the smallest Lambda (FT26
   2.5.4); the tie order with s last (R).
7. Tpar's exact form (absolute value; orientation sign; FG24 3.2 states the sign opposite to its eq. 22); FG24's
   variants with |Phi| (eq. 23-24) are Fang's, not used.
8. eps_r's value; what happens when the near node of a too-short sibling join is a meter (R: stay sibling).
9. F23's candidate cap (none known; 500 from FT26 3.6.1) and any other F23 change to P22's grouping beyond the three
   restrictions FT26 2.5.4 lists (FG24 1.1 describes P22 and F23 together).
10. S(G) built from the candidate's edges; the voltage features' sweep details (V_s level for `flynn`, the current
    angles, demeaning in F_cor); the beta values and the regression's labels and scaling in P22 / F23.
11. F23's sampling interval and sample counts on real data; whether F23 drops any samples or events.
