# Algorithm 1, revised (2026-12-02)

The user decided on 2026-12-02 to drop the whole-tree flip test: labels and anchors changed no tree in 4 of 4 traced
D/N pairs and doubled the run time. The first tree is now only a start for the node MIQP, built from lines that at
least 3 builders hold. The search loops until a pass changes nothing. In the code this is arm S
(`main_cases.arm_settings`, commit 62530d2). Seed 81 is the test (`arm_S81.jsonl`). It replaces arm D once it holds,
and basic (B) gets the same changes, so the comparison stays fair.

**Input.** 8 days of hourly P, Q and V at every meter, V0 and the PCC power.

**1. Set-up**
1. Gate: u = PCC power − Σ meters' power − losses. If its mean is at least 1% of the metered mean, the unmetered load
   becomes leaf n.
2. Model: Y = V0² − V² ≈ 2 Σ_C (r_C P_C + x_C Q_C), with bounded coefficients 0 ≤ r, x ≤ 2. Score
   H(T) = RSS/(2σ̂²) + β·k(T), with β = ½ p_s ln N − λ, and σ̂² from the saturated fit.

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
   children, the node MIQP (warm-started, 60 s) beyond. Its price is β, plus γ ln(2^c − c − 2) at nodes with c > 9
   children (γ = 0.5). Add the best line while one pays, at most 10 per pass. Call the added lines N_k.
2. Selection (when lines were added): the tree MIQP over T_k ∪ N_k, from the current tree (60 s). This decides
   jointly which old lines still pay beside the new ones. For example, a line {1,2} goes once {1,2,3} explains its
   data. The selection is small, at most about 40 binaries. It replaces the earlier re-solve over the whole pool, which
   returned its start in every traced run (the user, 2026-12-02).
3. Swaps: for each line X of T, largest first, take X out and find the best other union L at its parent node (node
   MIQP beyond 9 children, started at X). Replace X by L when that lowers H. At most 3 sweeps.
4. (Arm S2 only, tested after S.) The one-meter polish, then prune, inside the pass.

On exit, no single line pays its price at any node and no single-line swap lowers H. This is proved at every node
whose node MIQP finished. With step 4, the same holds for one-meter moves and removals.

**4. End steps**
1. Root swap at the root node, then the one-meter polish (single meter moves while one lowers H).
2. Prune: drop a line whose removal raises H by less than its wide-node price.
3. Decided step: drop, one at a time, the line whose removal raises H least, while that rise is below m = 4.6.

**5. Certificate** (each cabinet line L, i.e. each line holding two or more lines)
1. Node flip test: the node MIQP at L's node with L's own union excluded. Its bound must show every other union, and
   the node without L, worse than T by at least m.
2. One-meter check: every move of one meter across L, refitted, worse by at least m.

L is certified when both hold.

**Output.** T, its certified lines, the first solve's bound, the number of passes, and every solver call's status
(proved or time limit).

**Not in it anymore.** The whole-tree flip test, labels and anchors. Their global claim (no tree over the pool
within m) is not computable at 52-74 meters in useful time: 0 of about 80 tests per case settled in 30 s. The trust
claim is now step 5, which is local and proved.

**Tests.** Arm S runs steps 3.1-3.3 on the 16 seed-81 cases, on the server with one worker per core. Arm S2 adds
3.4, polish and prune inside the loop, and runs once S is done (the user, 2026-12-02). Reason for S2: on M2p_1_s83,
swaps run again after the end steps raised right paths from 50% to 96% (`joint_move.jsonl`).
