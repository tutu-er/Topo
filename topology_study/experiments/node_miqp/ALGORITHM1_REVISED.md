# Algorithm 1, revised (2026-12-02)

**Status at the freeze (2026-12-04, tag `freeze-20261204`).** The revision below (arm S) is Algorithm 1 as frozen,
with three changes made since: 240 s per node MIQP (arm X240, 2026-12-03; the root swap too since F1), p_s = 2 on
every feeder (the user, 2026-12-04, D1), and r, x in true pu with the bound 1 (7c989bf; the same fit). The pass-internal
polish and prune of arm S2 (step 3.4) were not adopted. Basic is SB: S without the node MIQP. The statement below is
corrected to the frozen version; the evidence after it is the record of 2026-12-02. The frozen method in full:
`PROPOSED_METHOD.md` and `standalone/algorithms.tex`.

The user decided on 2026-12-02 to drop the whole-tree flip test: labels and anchors changed no tree in 4 of 4 traced
D/N pairs and doubled the run time (later 8 of 8 seed-81 pairs, see the evidence below). The first tree is now only a start for the node MIQP, built from lines that at
least 3 builders hold. The search loops until a pass changes nothing. In the code this is arm S
(`main_cases.arm_settings`, commit 62530d2). Seed 81 is the test (`arm_S81.jsonl`). It replaces arm D once it holds,
and basic (B) gets the same changes, so the comparison stays fair.

**Input.** 8 days of hourly P, Q and V at every meter, V0 and the PCC power.

**1. Set-up**
1. Gate: u = PCC power − Σ meters' power − losses. If |its mean| is at least 1% of the metered mean, the unmetered load
   becomes leaf n.
2. Model: Y = V0² − V² ≈ 2 Σ_C (r_C P_C + x_C Q_C), with bounded coefficients 0 ≤ r, x ≤ 1 pu (until 7c989bf the
   code's r, x were 2 r, 2 x with the bound 2: the same fit). Score H(T) = RSS/(2σ̂²) + β·k(T), with
   β = ½ p_s ln N − λ, p_s = 2 on every feeder (since 2026-12-04; before, 1 where Q did not move apart from P), and
   σ̂² from the saturated fit.

**2. Pool and first tree (a start, not a complete tree)**
1. Nine builders (RNJ, NJ, RG, volt, volt_m, resid, rrows, UPGMA, Ward) give nine trees. votes(C) is the number of
   trees that hold line C.
2. Pool Ω: the lines with votes(C) ≥ 3.
3. Local search over Ω from the empty tree and from each builder tree (restricted to Ω). The best is searched to
   convergence and gives T.
4. Tree MIQP over Ω from T (900 s with one worker per core; 1200 s on a shared machine). Keep the better tree and
   report the bound.

**3. Loop: repeat until a pass leaves T unchanged (at most 8 passes)**

Write T_k for the tree at the start of pass k.
1. Line generation: at every node v of T, find the best new line, a union of v's children: all unions up to 9
   children, the node MIQP (warm-started, 240 s since X240; 60 s in arm S) beyond. Its price is β, plus γ ln(2^c − c − 2) at nodes with c > 9
   children (γ = 0.5). Add the best line while one pays, at most 10 per pass. Call the added lines N_k.
2. Selection (when lines were added): the tree MIQP over T_k ∪ N_k, from the current tree (60 s). This decides
   jointly which old lines still pay beside the new ones. For example, a line {1,2} goes once {1,2,3} explains its
   data. The selection is small, at most about 40 binaries. It replaces the earlier re-solve over the whole pool, which
   returned its start in every traced run (the user, 2026-12-02).
3. Swaps: for each line X of T, largest first, take X out and find the best other union L at its parent node (node
   MIQP beyond 9 children, started at X). Replace X by L when that lowers H. At most 3 sweeps.
4. (Arm S2 only, tested after S; not adopted.) The one-meter polish, then prune, inside the pass.

On exit, no single line pays its price at any node and no single-line swap lowers H. This is proved at every node
whose node MIQP finished. With step 4, the same holds for one-meter moves and removals.

**4. End steps**
1. Root swap at the root node (the node MIQP, 240 s), then the one-meter polish (single meter moves while one lowers
   H).
2. Prune: drop a line whose removal raises H by less than its wide-node price.
3. Decided step: drop, one at a time, the line whose removal raises H least, while that rise is below m = 4.6.

**5. Certificate** (each cabinet line L, i.e. each line holding two or more lines)
1. Node flip test: the node MIQP at L's node with L's own union excluded. Its bound must show every other union, and
   the node without L, worse than T by at least m.
2. One-meter check: every move of one meter across L, refitted, worse by at least m.

L is certified when both hold.

**Output.** T, its certified lines, the first solve's bound, the number of passes, and every solver call's status
(proved or time limit). With the unmetered load, also its place: its path, and its place gap, decided at m + ln 50 =
8.5 (the user, 2026-12-04, D5).

**Not in it anymore.** The whole-tree flip test, labels and anchors. Their global claim (no tree over the pool
within m) is not computable at 52-74 meters in useful time: 0 of about 80 tests per case settled in 30 s. The trust
claim is now step 5, which is local and proved.

**Evidence so far (seed 81, 8 passive days).**

Whole-tree flip test (`step_trace.jsonl`, 8 cases, arms D and N): N is D without labels and anchors. In 8 of 8
cases the two arms were equal after every step: first solve, each round's solve, price and swap, the end, prune and
decided. Equal means the same right paths, cabinet lines, blocking, extra lines, F1 and H. N took 13-47 min and D
40-92 min.

Pool size (`vote_pool.jsonl`, 7 cases, first tree MIQP with 1200 s, on the laptop, so wall-clock under load):

| pool | lines (mean) | crossing lines in the pool (all cases) | MIQP proved | mean MIQP time | crossing lines in the first tree | cabinet lines blocked | first tree right path (mean) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| all builder lines (≥ 1 vote) | 275 | 1117 | 0 of 7 | 1076 s | 10 | 9 of 13 | 26.5% |
| ≥ 2 votes | 96 | 120 | 5 of 7 | 638 s | 9 | 8 of 13 | 17.5% |
| ≥ 3 votes (arm S) | 61 | 18 | 7 of 7 | 119 s | 2 | 3 of 13 | 24.8% |
| ≥ 4 votes | 47 | 8 | 7 of 7 | 11 s | 1 | 0 of 13 | 27.8% |

- With every pool, the first tree is a start and not the answer. Nearly no pool holds a cabinet line (2 of 28 pools
  hold one), so every first tree's right path is low.
- What changes with the pool is how many crossing lines the first tree carries. A crossing line blocks a true cabinet
  line from line generation (the compatibility lemma) until a swap removes it.
- The tree MIQP never improved on its local-search start by more than 0.2 in H. Its role in the first step is the
  proof that the start is the best tree over Ω. That proof exists with the ≥ 3 pool, not with all lines.
- The first tree from the ≥ 3 pool holds 155 true lines over the 7 cases, against 162 from all lines. It holds every
  true line its pool has. The missing ones are left for line generation, which can add a true line once nothing
  crosses it.
- At ≥ 4, no cabinet line is blocked, but the first tree holds 152 true lines, 3 fewer. Arm S stays at ≥ 3, as decided. If arm S leaves
  a cabinet line blocked at the end, ≥ 4 is the variant to test.

Arm S on the 16 seed-81 cases (`arm_S81.jsonl`, server, one worker per core, rerun from 16:29 UTC after the KeyError
fix; compared with B, L and D from `ablation81_A.jsonl` and `ablation81_M.jsonl` by `diagnostics/arm_compare.py`):

| arm | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| B (basic) | 57.0% | 28.3% | 8 / - of 20 | 0.952 | 13 | 50 |
| L (greedy at wide nodes) | 88.3% | 79.5% | 17 / - of 20 | 0.981 | 5 | 44 |
| D (before the revision) | 88.3% | 79.5% | 17 / 3 of 20 | 0.981 | 5 | 48 |
| S (revised) | 93.5% | 88.2% | 18 / 4 of 20 | 0.986 | 3 | 11 |

- S equals D on 15 cases: the same right paths, cabinet lines and extra lines.
- S is better on A2s2_0: 68 of 68 right paths against 16, both cabinet lines (one certified) against 1, 0 extra lines
  against 2. That case's first tree from all lines carries 2 crossing lines and blocks a cabinet line; from the ≥ 3 pool it
  carries none.
- S is worse on no case.
- All 16 runs stopped because a pass left the tree unchanged, none at the limit of 8 passes. The rows do not record the
  number of passes.
- Every wide-node search was a node MIQP. No wrong line was certified.
- Run time is 5-18 min per case against 33-71 min for D.
- M2p_1 stays at 21 of 74 in every arm. Rechecked on the 8 passive days (both trees valid):
  - Arm D's tree scores 2.34 better than the truth, so the truth is not the best tree there.
  - Arm S's tree, a different one, scores 0.32 worse than the truth. For S this is a search failure, not an evidence
    limit.
  - The 4.5 quoted earlier is not reproduced. The crossing trees of the meter-move bug (REVIEW_2026-12-02.md, section 5)
    scored better than the truth in the same way.

**Tests.** Arm S runs steps 3.1-3.3 on the 16 seed-81 cases, on the server with one worker per core. Arm S2 adds
3.4, polish and prune inside the loop, and runs once S is done (the user, 2026-12-02). Reason for S2: on M2p_1_s83,
swaps run again after the end steps raised right paths from 50% to 96% (`joint_move.jsonl`).
