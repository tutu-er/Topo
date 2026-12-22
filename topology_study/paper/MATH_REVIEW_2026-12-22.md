# Review of the mathematical statements in `topology_study/paper/procedure.tex`

Reviewed file: `topology_study/paper/procedure.tex` (draft v20), working copy on branch
`exp/node_miqp_20261128` (955 lines; last commit touching it 9d9a4da, the version with the "1 of 332" sentence; fbe496d holds an older copy without it).
It still describes the method frozen on 2026-12-04 (arm X240).

Code checked: commit **fbe496d** (read-only worktree). The method is now **PROP**, which is code arm `WGT`.
The chain of arms is X240 → XD → VA → VAL → VAL0 → VLP → VLPE → W2 → WG → WGT (`ptid/runs/main_cases.py`,
`arm_settings`, lines 976–1101). Its settings, printed from `arm_settings(limits("mid"))["WGT"]` at fbe496d:

- node_seconds = first_seconds = 3600; short/long_seconds = 60 (the Re-selection); K = 9; rounds = 8; repairs = 10;
  swap_passes = 3;
- node_gamma = 0.5 and node_price_from = 3; select_price = "gen"; reselect_every = True; loop_polish = True;
- end_polish, root_swap, end_prune and decided_step are all False; node_pairs and pair_swap are False;
- `certified_arm` is True; `evidence` is False.

The line price comes from the environment. `preflight.check_env` requires `PTID_PENALTY=p2`
(`ptid/method/model.py`, `line_price`): β = ½ ln[N(1+(N−1)η_s)]. Here η_s = μ₂/μ₁ is computed from
G_s = Σ_i X_iᵀX_i (`information_ratio`), using all hours at x + 0 and the first 24·x passive hours on a probing day
(`PTID_ETA_HOURS`).

Every verdict below is for PROP. "Faithful" means the statement and the text next to it describe what the code at
fbe496d does.

Theory-branch draft: `procedure.tex` of branch `codex/topo-theory-20261215` (10,636 lines, VAL0 era). I read only its sections on node
generation (lines 505–598), the passes (600–619), the certificate (645–710), cost-aware probing (5710–5925), its
`thm:cost`/`cor:truth` (8897–8975), the reuse of a bound (8978–8997) and its proofs (9828–9905).
Whenever I adopt something from it below, I checked the proof myself first.

---

## 1. Proposition "Structural penalty" (`prop:prior`, l. 266)

**Mathematics: correct.** A rooted tree with n⁺ leaves and k+1 internal nodes has n⁺+k edges, so
Σ_v c_v = n⁺+k and Σ_v(c_v−2) = n⁺−k−2. Hence −ln a · Σ(c_v−2) = λ(n⁺−2) − λk with λ = ln(1/a). One hidden
assumption makes "constant" true: every internal node has at least 2 children. It holds because lines have at least
two leaves and duplicates are removed.

**Faithfulness: OBSOLETE as the price of PROP.** Eq. (score) writes β = ½p_s ln N − λ with λ = 1.96. That is the
`orig` price (`line_price("orig")`). PROP runs with `PTID_PENALTY=p2`, and λ (still 1.96 in `Settings.lam`) is then
not used: `Model.__init__` sets alpha = 2β/N for p2. The text "a = 0.141 gives λ = 1.96 … reduces the pure BIC
charge … by 1.96" therefore does not describe PROP. The comment block at lines 251–253 about p_s = 2 is also only
true for `orig`.

**Relation, provable in one line.** Write η for η_s. Then β_P2 = ln N − λ_eff with λ_eff = −½ ln[η + (1−η)/N] ≥ 0.
So ½ ln N ≤ β_P2 ≤ ln N, and P2 behaves like a data-driven λ that is zero when P and Q are fully informative
(η = 1).

**Verdict: correct, but obsolete for PROP.** In the revision:
- eq. (score) gets β_P2;
- the proposition moves into a remark that the structural prior was the motivation for the earlier price (`orig`),
  is not PROP's, and relates to PROP through λ_eff;
- the settings table and nomenclature are updated to match.

## 2. Proposition "The load's path needs no constraints" (`prop:path`, l. 323)

**Mathematics: correct.** Two supports C¹, D¹ that both contain s always intersect, so they are compatible iff
nested. C¹ ⊆ D is impossible; D ⊆ C¹ iff D ⊆ C; they are disjoint iff C∩D = ∅. Small gaps:
- C, D must be nonempty meter sets. With C = ∅, C¹ = {s} is a basis line and not a decision. The theory branch
  states "nonempty"; adopted.
- In (i), "the crossings of the meter sets" must cover both C vs D and C¹ vs D when C and D cross. The proof does
  say this; the statement now says it too.
- The conclusion that the supports carrying s form one path (a chain) is used in the text but was not stated.
  Adopted from the theory branch.

**Faithfulness: faithful.** `miqp.tree_miqp` imposes the crossing constraints from `compatible()` over all pool
supports incl. s; there is no extra constraint for the path.

**Verdict: correct; small fix** ("nonempty"; the chain stated).

## 3. Lemma "Node decomposition" (`lem:node`, l. 335)

**Mathematics: correct.** The proof omits why v and S are unique. The supports of T containing C are pairwise
intersecting, so they form a chain, and the root contains C. Their smallest member v is therefore unique. Since C
meets at least two children of v, no child contains C. S is unique because the children are disjoint and nonempty.
The revision adds these lines; the theory branch has the same argument, which I checked.

**Faithfulness: faithful.**
- `search.best_addition` enumerates U(v) for 3 ≤ c ≤ K = 9 and calls `search.node_miqp` beyond.
- `node_miqp` has McCormick constraints identical to eq. (node-product), 2 ≤ Ση ≤ c−1, and objective
  (residual + const)/N + α(lines+1).
- So H(T) − J*_v is the best single-line gain including β.
- The count "d binary and d(d+1) continuous product variables" is right: d(d+1)/2 pairs a ≤ b, times two (r and x).

**Text that changes for PROP.**
- Under WG (`identify.price_select`) line generation charges **no node price**: `scan` calls `best_addition` with
  node_gamma = 0.
- A line is added while its raw gain H(T) − H(T∪{S}) exceeds ε_N = (N/2)·10⁻⁷ (PRICING_TOL).
- The extended-BIC price w_C = γ ln(2^c − c − 2), γ = ½, is charged in the Re-selection, on every newly selected
  line whose node had c ≥ 3 children when the line was generated (node_price_from = 3, c_gen). It is no longer
  charged only for c > K = 9.
- The sentence "A union S at v is added when H(T) − H(T∪{S}) > π(v)" is therefore obsolete.
- The node MIQP time limit is 3600 s, not 240 s.
- The warm start is the greedy union (node_warm), as written.

**Verdict: correct; add the uniqueness line; the surrounding text and eq. (nodeprice) are rewritten for PROP.**

## 4. Remark `rem:pairs` (l. 390)

**Mathematics: correct.** I rechecked it with NNLS (a small numeric script):
- The loss is ½‖·‖_F², so each off-diagonal pair counts twice. The diagonal is free (each leaf's own cable). The
  trunk gives a common coefficient.
- The star scores 4/3.
- The best single line is {1,2} at 0.8 + 0.6 = 1.4. A triple and its complement have equal means, so it gains
  nothing. A low pair needs a negative coefficient, which is not allowed.
- {1,2} and {3,4} together score 1.2.

**Faithfulness.** It still applies to PROP, because generation is still one line at a time (node_pairs = False,
pair_swap = False). The charge 0.6 now plays the role of β inside H. Under PROP the node price is not charged in
generation, and a single line whose raw gain (β included) is negative is still never generated.

**Verdict: correct; one clarifying clause** (the charge is β).

## 5. Lemma "Passes" (`lem:stop`, l. 407) — **WRONG for PROP** (it was correct for X240)

**Claims.**
- (a) "The score never rises in a pass."
- (b) "When the passes stop, no node whose search finished offers a single line that pays its price, and no swap
  lowers the score."

**What PROP's pass does** (`identify.passes`, `identify.price_select`, fbe496d):
1. *Generation (W0 rule).* From T_k, add the best union over all scanned nodes while its raw gain
   H(T) − H(T∪{S}) > ε_N. There is no node price, and at most 10 lines are added. The added lines are A_k. For each
   one, record c_gen, its node's width at the scan.
2. *Re-selection (every pass).* Solve the tree MIQP over T_k ∪ A_k for
   min_T H(T) + Σ_{C∈T∖T_k} w_C, with w_C = γ ln(2^{c_gen}−c_gen−2) for c_gen ≥ 3.
   The result replaces T_k only if its penalised value is below H(T_k) − (N/2)10⁻¹². **Otherwise the pass continues
   from T_k, not from T_k ∪ A_k.**
3. *Swaps.* At most 3 sweeps; a swap is accepted only if H falls by more than ε_N. There is no price.
4. *Loop polish.* One-leaf moves while the best one lowers H by more than 10⁻³, at most n moves.
5. *Stop.* The passes stop when a pass returns its start, or after 8 passes.

**(a) is false stepwise.** H(T_k ∪ A_k) < H(T_k), and the Re-selection can return T_k. The current tree's score
then rises within the pass. The true statement is about pass endpoints:
- if a pass changes the tree, H at its end is below H(T_k) by at least
  δ = min{(N/2)10⁻⁷, 10⁻³, (N/2)10⁻¹²};
- the reason: an accepted re-selection has H(T) ≤ pen(T) < H(T_k) − (N/2)10⁻¹² because w ≥ 0, and swaps and
  polish only lower H;
- hence no tree repeats at pass starts, and termination holds even without the cap R = 8.

This is P2/DERIVATION.md §6, which I checked. Its one caveat stands: separate `Fitter`s refit the same family to
solver precision, about 10⁻⁹ relative.

**(b) is false for PROP.** Counterexample, in the least-squares model behind H with unconstrained coefficients:
- T has a node u with 3 children (w = ½ ln 3 ≈ 0.55) and a node v with 16 children (w = ½ ln 65518 ≈ 5.55).
  T's lines carry a strong signal, so no swap or leaf move pays.
- Let r = Q_T ỹ be T's residual, x₁ = Q_T X_{S₁} for a union S₁ at v, and x = Q_T X_S for a union S at u.
- Take r ∥ x₁ with ‖r‖²/(2σ̂²) = β + 5.0, and cos²∠(x, x₁) = (β+4.9)/(β+5.0).
- The raw gains are then 5.0 for S₁ and 4.9 for S. Generation adds S₁. After it, the residual is 0, so S has gain
  −β and is not generated. A_k = {S₁}.
- The Re-selection's pool is T ∪ {S₁}: pen(T + S₁) = H(T) − 5.0 + 5.55 > H(T), so it keeps T. The pass leaves T
  unchanged and the passes stop.
- Yet S, at a finished node (enumerated), pays its own price: 4.9 > 0.55.

All inequalities are strict, so the example survives small perturbations. In feeder data such geometry needs
correlated branch loads. The original lemma was right for X240, where generation charged the node price, so the pass
started with "no paying line". WG moved that price into the Re-selection.

**Corrected statement (proved in the revised TeX).** Fix the data and the Model. Then:

(i) *Descent and termination.* Every pass that changes the tree ends with H lower by at least δ > 0. The passes
therefore stop after finitely many passes.

(ii) *What a stable pass establishes.* Suppose the last pass returns its start T, with generated lines A_k and first
generated line S₁ (if any). Then:
- every single line S at a node whose search in the pass's first scan finished (enumerated, or node MIQP proved)
  satisfies H(T) − H(T∪{S}) ≤ g₁ := max{ε_N, H(T) − H(T∪{S₁})}. This holds because the scan returns the best union
  over the scanned nodes, and a node MIQP that proved its optimum bounds every union there;
- if the Re-selection solve proved its optimum with absolute gap τ, then no laminar T′ ⊆ T ∪ A_k has
  H(T′) + Σ_{C∈T′∖T} w_C < H(T) − τ − (N/2)10⁻¹². In particular:
  - no set of lines of T can be removed with a decrease of H by more than τ' (this follows from reselect_every);
  - g₁ ≤ w_{S₁} + τ', with τ' = τ + (N/2)10⁻¹²;
- no swap at a parent whose swap search finished lowers H by more than ε_N, and no one-leaf move lowers H by more
  than 10⁻³.

So at a stable tree, every single addition at a finished node gains at most the **first generated line's** price.
The line's own price is not the bound. The remark (the counterexample) records the difference.

**τ is not negligible.** Gurobi's MIPGap is 10⁻⁴ of the objective, which includes RSS/(2σ̂²) ≈ N/2. For
N ≈ 5000, τ can be about 0.25 H, half of w at c = 3. The statement therefore keeps τ explicit.

**Theory branch.** Its `lem:stop` ("What an unchanged pass establishes") is right for VAL0, where generation charges
β + π + ε. It does not fit PROP, so I did not adopt it.

**Verdict: WRONG for PROP.** Replaced by the corrected lemma above, with the counterexample as a remark.

## 6. Proposition "What a certificate states" (`prop:label`, l. 442)

**Mathematics: correct as a logical statement.** The proved lower bound of a minimisation is ≤ its minimum, and the
one-meter check evaluates every move.

**Faithfulness.** Code: `node_probe2.certify` → `node_study.node_label` and `node_probe2.meter_moves`.
- The node flip test: `node_label` computes gap_low = min(gap_flat, bound − H(T)) and labels "decided" if ≥ M.
  - gap_flat = H(T∖{L}) − H(T);
  - the bound comes from the node MIQP at L's node in T∖{L}, with the union of L and its load-only twin excluded by
    no-good cuts;
  - the node MIQP runs 60 s (`SECONDS`).
- The one-meter check: `meter_moves(cross=line)` moves **meters only** (not s) into or out of L, to the root or
  under any existing line, and keeps the best per meter.
- Certificates are issued only for cabinet lines, and for PROP (`certified_arm`) at the end of Algorithm 1
  (x + 0), or by DUAL's `--certs` at a probing day's end.
- The β inside H is PROP's β_P2.

The text must not promise more than this:
- **The certificate is local.** It compares T with: (a) T without L; (b) T with L replaced by any other union of its
  parent's children (a block swap under the same parent, other lines fixed, all impedances refitted); (c) one meter
  moved into or out of L.
- It says nothing about joint changes of several lines, moves of the load s, or the truth. The existing sentence
  "a tree farther from T is not compared" is right but too weak.
- **Measured** (corrected 2026-12-22: 57 certified lines, 56 true and 1 false; the first version of this line said "56, one
  false"). EXPERIMENTS.md, "P1.3 RESULT": PROP certified 57 cabinet lines on the 96 development cases
  (day-end trees after one probing day, DUAL, code fbe496d). One was false: A2p_0 s85, gap 4.93 against m = 4.6.
- The paper's "Limits" paragraph still quotes X240-era numbers ("1 of 332 … none of the 31"). They are not PROP's.

**Theory branch.**
- Its `prop:membership` (node gap = min{I_F(L)−β, I_F(L)−max_{S∈U_L} I_F(S)}) is correct. Checked:
  H(F+S) = H(F) + β − I_F(S), then subtract the case S = L. It helps the reader and is listed as a candidate (§13).
- Its `prop:label` wording ("U_L = unions with a different meter group") matches the code's exclusion of the
  load-only twin. Adopted in the statement.

**Verdict: correct, but needs a fix.** The statement now names the three local neighbourhoods explicitly and
excludes joint changes, the load and truth. The P1.3 numbers go in the text; the old numbers are removed.

## 7. Lemma "Expected predictive log-likelihood ratio" (`lem:evidence`, l. 649)

**Mathematics: correct.** The quadratic terms cancel, so Λ = dᵀΣ⁻¹(Y − (μ_ℓ+μ_R)/2), which is Gaussian with mean
q/2 and variance q.

**Faithfulness.** Code: `probe.separation`, `probe.prediction`, `probe_cert.shrink`, `probe_cert.kappa_of`.
- Σ_R = σ̂²I + ½cov_ℓ + ½cov_R matches eq. (sep).
- The clamp r + x tan φ ≤ 0.1 pu (RB_MAX) applies only to the predicted *response to the order* (G_R). The predicted
  passive difference d_R(0) uses the fitted coefficients unclamped. The text ("The predictions take each line's
  r + x tan φ at most 0.1 pu") reads as if both were clamped. Fixed in the text, as the theory branch also says.
- **Modelling inconsistency, not an error.** The order uses the shrunk separation q̃ = κ_R q, i.e.
  Z ~ N(κq/2, κq). The feedback model takes r_h ~ N(±κ e_h, 2e_h) with e_h = q/2: the mean agrees, the variance
  does not (q vs κq). Worth one sentence: both are working approximations; neither is derived from the lemma.

**Verdict: correct as is.** Text clarifications only.

## 8. Lemma "Reach" (`lem:reach`, l. 658)

**Mathematics: correct but weak.** The theory branch's version is stronger and correct:
- q(u) − q(0) = 2⟨d₀, Gu⟩_R + ‖Gu‖²_R;
- if u and −u are both feasible and Gu ≠ 0, at least one of them increases q, because the two increments average
  to ‖Gu‖²_R > 0 and Σ_R ≻ 0.

Checked; adopted as part (ii).

**Faithfulness.**
- The shrink moves R's prediction toward the leader's by √κ_R, with the covariance unchanged. So q̃(u) = κ_R q(u)
  exactly, and the lemma holds for q̃ too.
- The text after the lemma is obsolete: "a question the orders cannot answer gets no weight (Lemma reach)". It
  rested on the φ_R − π_R weights, which were removed at the OF clean-up (2026-12-19). HG-W weights are
  w_R = 2p_R with p_R = 1/(1+e^{min(50, g_R/2)}) (EXPERIMENTS.md l. 61; `probe_cert.question_weights`).
- The correct use: such a question contributes zero to J_h(u) − J_h(0) whatever its weight, so it cannot affect the
  order.
- Even when q increases, the value χ(δ, q̃) can *decrease* for δ < δ* (Lemma kappa). "Increases separation" does not
  imply "increases the objective".

**Example.**
- The text's example uses r = 2 pu with the bound θ̄ = 1. That coefficient is infeasible. Changed to r = 0.2 and 0.1.
- The order's predicted response also passes through RB_MAX = 0.1. The two predicted responses of a meter-1 order
  are then 0.2a·… clipped to 0.1a vs 0.1a, and the example would vanish.
- The example is therefore restated with r = 0.08 and 0.04 (both below the clamp): an order a at meter 1 gives
  0.16a against 0.08a in squared-voltage units.

**Verdict: correct, but needs a fix.** Part (ii) is added from the theory branch, the obsolete weight sentence is
replaced, and the example is made feasible.

## 9. Lemma "Shape of κ" (`lem:kappa`, l. 691)

**Mathematics: correct, but it needs δ > 0 and omits what the code relies on.**

*Formulas checked.* By Monte Carlo (2·10⁶ draws at three points) and by finite differences (a small numeric script):
- κ = q/2 − √q[aF₀(a) + f₀(a)], with a = (q/2 − δ)/√q;
- ∂_qκ = ½F₀(−a) − f₀(a)/(2√q);
- ∂²_qκ = f₀(a)/(4√q)·[1/q − (δ/q + ½)²], whose sign is that of √q − q/2 − δ;
- q± = (1 ± √(1−2δ))².

*Gaps.*
- At δ = 0 the slope at 0⁺ is −∞, not ½, so the hypothesis δ > 0 must be stated. In the code open questions have
  δ > 0.
- The order MIQP (`probe_order_exact.order_miqp`) uses the relaxation q ≤ q̃_R(Px) with upper tangents when
  δ ≥ ½. That is exact only because κ(δ,·) is **nondecreasing** there. The lemma did not state it.

*Strengthened statement, adopted from the theory branch and checked.*
- **(iii)** For δ ≥ ½, κ is concave and nondecreasing. Concave means the slope decreases; it tends to 0 as q → ∞;
  hence the slope is ≥ 0.
- **(iv)** κ(δ,·) decreases on some interval **iff 0 < δ < δ*** = s* − s*²/2 ≈ 0.38429, where s* ≈ 0.51894 is the
  root of sF₀(1−s) − f₀(1−s) on (0,1).
  - The proof: the slope is smallest at q₋. Write s = √q₋, so δ = s − s²/2 and a = s − 1. Then
    f′(s) = F₀(1−s) − f₀(1−s) ≥ ½ − 1/√(2π) > 0 on [0,1], with f(0) < 0 < f(1).
  - Numbers reproduced: s* = 0.518942, δ* = 0.384291. On a grid of q ∈ (0, 60], the minimum slope is < 0 for
    δ ≤ 0.3842 and > 0 for δ ≥ 0.3844. At δ = 0.1, q = 1 the slope is −0.0118.

*Notation clash.* The paper uses κ both for this function and for the feedback share κ_R. The code uses `probe.kappa`
for the function and `kappa_of` for κ_R. The revision renames the function **χ(δ, q)** and keeps κ_R, with a
`% REV:` note.

**Faithfulness: faithful.** `probe.kappa` handles q ≤ 0 as min(δ, 0). `probe_order_exact.kappa_slope` matches ∂_qκ
with b = −a. The PWL pieces (`kappa_bends`) use q±.

**Verdict: correct, but needs a fix.** Add δ > 0, (iii) and (iv), and rename the function to χ.

## 10. Theorem "Residual separation" (`thm:cost`, l. 757)

**Mathematics: correct.**
- (a) RSS(F) − RSS(T⁰) ≥ d²_F − 2d_F|ξ_F| − ‖P_Fε‖². It uses (F1) RSS(T⁰) ≤ ‖ε‖², which needs the true
  coefficients inside the box (stated), and (F2) RSS(F) ≥ ‖Q_F ỹ‖².
- (b) is correct under its feasibility hypothesis.

**Weakness, with a stronger exact form adopted from the theory branch and checked.** Let C = F ∩ T⁰ (common
supports, basis included) and let b_F be the squared distance from P_F ỹ to the image of the box. Then
RSS(F) = ‖Q_F ỹ‖² + b_F, and

  RSS(F) − RSS(T⁰) = d²_F + 2⟨Q_Fμ, ε⟩ + ‖(P₀−P_C)ε‖² − ‖(P_F−P_C)ε‖² + b_F − b₀.

The proof: expand with Q₀μ = 0, then subtract ‖P_Cε‖² from both projected noise energies (span C ⊆ span F ∩ span T⁰).

Why it matters. The original bound subtracts ‖P_Fε‖², the noise in **all** of F's directions: about σ²·rank F,
which is hundreds of H units on a 50-meter tree. Condition (A) of the corollary then almost never holds.
- In the exact form, a rival that only deletes lines (F ⊂ T⁰, C = F) has no negative noise term at all;
- for a one-for-one swap, P_F − P_C has rank ≤ 2.

(b) also holds without the feasibility hypothesis: 0 ≤ RSS(T⁰) − RSS(F) ≤ ‖(P_F−P₀)ε‖² + b₀ (b₀ = 0 when the
unconstrained fit is feasible).

**Faithfulness.** The theorem is score-independent: it concerns RSS of the bounded fit (`model.box_ls`/`Fitter`),
whitened by W. It therefore holds for PROP unchanged. β_P2 enters only through the corollary. One small mismatch:
the score's bounded fit has only the per-coefficient box [0, θ̄]. The per-meter path limits belong to the tree MIQP
and preserve every fit below the start's level. Consistent.

**Verdict: correct; strengthened** to the exact identity (a) and the general (b).

## 11. Corollary "When the end steps keep the true tree" (`cor:truth`, l. 769) — **OBSOLETE**

**Mathematics.** Correct for X240's end steps (root swap, polish, prune with π(v_C), decided at m), given (A) and (B).
The proof is fine.

**Faithfulness: OBSOLETE.** PROP has no end steps at all: root swap, prune, decided step and end polish are off, and
`finish` only puts the tree in canonical order. The certificate is the only post-loop computation. \bar m with
π(v_C) for c > K belongs to X240's prune.

**Replacement (proved in the revised TeX), for PROP's passes started at T⁰.**

Let 𝓕 contain:
- the proper subsets of T⁰ obtained by removing lines (the Re-selection runs every pass);
- the single additions T⁰ ∪ {S} at every node;
- the swaps (one line replaced by another union at its parent);
- the one-leaf moves (meters and s);
- for each cabinet line, its node-flip and one-meter trees.

For each F, define
  g_F = [d²_F − 2d_F|ξ_F| + ‖(P₀−P_C)ε‖² − ‖(P_F−P_C)ε‖² − b₀]/(2σ̂²) + β(k(F)−k(T⁰)).

Assume:
- (A) g_F > 0 for every F ∈ 𝓕 that lacks a line of T⁰, and g_F ≥ m for every node-flip and one-meter tree of a
  cabinet line;
- (B) ‖(P_F−P₀)ε‖² + b₀ < 2σ̂²β for every single addition.

Then H(F) − H(T⁰) ≥ g_F > 0 on 𝓕∖{T⁰}, and a pass started at T⁰ returns T⁰. Step by step:
- generation finds no line with positive raw gain, so A = ∅. Any returned candidate's gain is computed from a fit,
  hence ≤ the exact gain < 0;
- the Re-selection's tree is a subset of T⁰, and its refitted score is not lower, so it is not accepted;
- no swap or leaf move lowers H.

The passes stop at once with T⁰. Both exact gaps of every cabinet line are ≥ m. The line is certified when the node
MIQP's proved bound also reaches m. That holds in particular when the solve closes its gap to within
min g_F − m over that line's node-flip trees.

The conditions involve the unknown μ and ε, and finding T⁰ from the pool is a separate question. Both sentences are
kept.

**Theory branch.** It has the g_F form for VAL0's end steps. I checked the identity it rests on (§10) and adopted the
g_F definition. The set 𝓕 and the step-by-step argument are new, written for PROP's pass.

**Verdict: OBSOLETE.** Replaced by the PROP version above.

## 12. In-text claims of the tree MIQP (eq. master, l. 303–321; counted as the 12th statement)

- **Count cut.** Σ_{C⊊B} b_C ≤ |B|−2 is valid. A laminar family of subsets of B, each with between 2 and |B|−1
  elements, has at most |B|−2 members: a tree with |B| leaves and every internal node branching has at most |B|−1
  internal nodes, including B. This holds even when B itself is not selected (theory branch, checked).
- **Exactness.** The optimum equals min H over trees with lines in Ω_t. This requires the per-meter path limits to
  preserve the sublevel set {H ≤ ℓ₀}.
  - Under PROP the same solve is the Re-selection with extra prices w_C ≥ 0 on new lines. Since
    H(T) + Σw ≤ ℓ₀ implies H(T) ≤ ℓ₀, the limits remain valid.
  - The code asserts that the prices are nonnegative (`miqp.tree_miqp`, "extra prices asserted ≥ 0").
  - The text should say that the objective then has the prices.
- **Faithful.** MIPGap 10⁻⁴, MIPGapAbs 10⁻⁷, claims checked against known trees.
  - The first tree MIQP runs 3600 s under PROP, not 900.
  - The Re-selection runs 60 s.

**Verdict: correct.** The text is updated for the prices and the limits.

## 13. The theory branch: statements PROP needs (candidates; each proof checked)

At most five, as asked:

1. **`prop:membership`** (node gap = min{deletion I_F(L)−β, replacement I_F(L)−max I_F(S)}). It shows what the node
   flip test separates: presence of the segment against its membership. It is two lines from eq. (price). Put in the
   revised TeX as a remark after `prop:label`.
2. **Exact residual identity** (its `thm:cost`, eq. separation). Adopted into Theorem 1 (§10).
3. **Feedback posterior** (its eq. feedback): p(κ | r) ∝ exp[−½(κ−1)² − (κ²/4)Σe_h]·cosh(½κΣr_h).
   - Checked: the product of N(±κe_h, 2e_h) densities with a common sign, averaged over the sign, under the prior
     N(1,1).
   - It matches `probe_cert.kappa_of` with p₀ = ½. The grid is [0,2] and the mean is clipped to [0.25,1].
   - Put in the revised TeX in place of the verbal description.
4. **Bounds on the hourly optimum** (its eq. ordergap): max{0, J_h(û)} ≤ J*_h ≤ max{0, U}, for any valid upper bound
   U of the envelope problem with w_R ≥ 0. It is trivially correct and documents what the order MIQP's 1% stop
   means. Not put in the TeX; recommended for the order paragraph.
5. **Change of the refitted gap** (its eq. refit-update): g_{t+1} − g_t = (D_{t+1}−D_t)/(2σ̂²_{t+1}) +
   (D_t/2)(1/σ̂²_{t+1} − 1/σ̂²_t) + (β_{t+1}−β_t)Δk. It is an algebraic identity. It explains why the realised gap
   change differs from the forecast ½q, which is the reason the feedback exists. Under P2, with η fixed for the day,
   β changes only through N. Not put in the TeX; recommended.

**Not reviewed** (the other ~55 statements): sections 752–5709 (pool limits, ablation theory, signal and greedy
bounds, joint lines, measurements, metric/inversion, meter 61), 5928–7400 (delivered orders, decision margin,
day-end comparisons), Appendices from 7400 (thm:single, thm:siblings, thm:merge, thm:jointlimit, …), and app:global
("When voltage data require a meter group", a bound over all trees omitting a group). app:global is the natural
next candidate, because it is the only result there that goes beyond the local certificate. I did not check its
proof.

## 14. Text around the statements (not theorems; changed in the revised TeX)

- **Header and Status comments.** They still say "frozen 2026-12-04 (X240)". Updated to PROP at fbe496d, with no new
  freeze claimed.
- **Abstract and Introduction.**
  - "adds the best paying line at each junction … with an extra price for choosing among many unions" → generation
    without price, priced Re-selection.
  - "The final tree keeps only lines whose removal costs at least a fixed margin" (the decided step) → removed.
- **Settings and outputs, checked at fbe496d.**
  - Eq. (score), nomenclature, settings table: β_P2. The nomenclature's π(v) "price of a wide node" → w_C at
    c ≥ 3.
  - Algorithm 1: generation without price, Re-selection every pass with w_C, swaps, loop polish, stop. No root swap,
    prune or decided step. 3600 s first MIQP and node MIQPs; 60 s Re-selection.
  - The evidence diagnostic is off in PROP (`evidence = False`). Marked as optional.
- **Section IV "Limits".** "1 of 332 … none of the 31" (X240-era; 331 true + 1 false) → P1.3's 57 certified, 56 true and 1 false.
- **Algorithm 2 (probing day).** Brought in line with `probe_cert.probe_day` and `leader_fixed.job_dual`.
  - **D3:** the climb is off at the start and after a leader change (START_CLIMB = SWITCH_CLIMB = 0). Questions are
    built from the tree itself.
  - **HG-W** weights, **χ**.
  - The hourly loop keeps WG's limits.
  - The **DUAL** day end:
    - T_N = Algorithm 1 on all data;
    - T_L = the hour-24 leader run through the same loop;
    - keep T_L only if H(T_L) < H(T_N) − 10⁻⁹;
    - no climb, polish, root swap, prune or decided step at the end;
    - certificates at m.
- **Offers.** I did not re-verify the offer world (battery world v2, households world, cap version 2) against
  fbe496d in detail. The revised TeX marks the offers paragraph and table rows `% REV: CHECK` rather than invent
  values. The 25% cap of the passive days' demand and MIN_KW are taken from my notes of `probe_order_exact.menu` and
  CAP_VERSION 2.

## 15. Applied (2026-12-22)

The revision is `procedure.tex` v21 (every change marked `% REV:`). After this review:

- the offers paragraph and its settings row were rewritten from `households.Households`, `households.Microgrids`,
  `order_cap` and `probe_order_exact.menu` at fbe496d (they were the two open "CHECK" marks);
- the gap of the corrected Lemma "Passes" was looked for in PROP's stored searches: in the last pass of all 288 (96
  starts on five passive days, 192 day-end runs) no node's best union gained more than its own price. In 40 of them
  lines were generated and refused; the largest first gain was 4.79 against a price of 5.20;
- the identities behind the corrected statements were checked a second time by hand (the exact residual identity, the
  shape of chi with s* = 0.51894 and delta* = 0.38429, the feedback posterior, the passes and the corollary);
- the draft compiles without errors, undefined references or overfull boxes (16 pages).

Not changed: the historical evidence of Section IV (v16-v19 runs, kept with its Status note) and Appendix B (builders).

## 16. Second pass for draft v22 (2026-12-22)

The paper was rewritten around PROP. Line numbers in sections 1-15 refer to v20 and v21.

- **Theorem "Residual separation": one wrong assumption removed.** v21 still carried the old second proof beside the
  new one. It assumed that the unconstrained least-squares estimate of the true tree lies in the bounds. That does not
  follow from the true impedances lying in the bounds: noise can push the estimate of a small impedance below zero.
  `paper/scripts/check_theorem.py` shows it on 1,500 random small problems with feasible true coefficients: in 736 of
  them the estimate leaves the bounds (b_0 > 0). The identity with b_F and b_0 needs no such assumption and holds there
  to 2e-14. v22 keeps this identity, one proof, and b_0 <= ||P_0 eps||^2 (feasible truth).
- **Equality conditions stated.** Bound (5): (P_0 - P_C) eps = 0, b_F = 0, and d_F = 0 or xi_F <= 0. Redundant lines
  (F contains T0): the left bound is attained iff a best bounded fit of T0 is also a best bounded fit of F, the right
  one iff b_F = 0. If F only removes lines of T0, then P_F = P_C and no noise term is subtracted.
- **Lemma "Passes".** Unchanged in substance: a complete pass that changes the tree ends with a lower H; inside a pass
  H need not fall monotonically (generation can lower H and the Re-selection return to the start). The counterexample of
  a profitable line that stays out is kept as Remark 1.
- **Lemma "Shape of chi"** has three parts now: old (ii) and (iii) are merged, old (iv) is (iii). Proof made explicit.
- **Proposition "Structural penalty" dropped.** It justified the older price with lambda = 1.96, which PROP does not use.
- **Unmetered load** moved to Appendix B, because PROP has no results with such a load.
- **Certificate** stated as a comparison with listed alternatives at m = 4.6; not a proof of the true topology and not a
  99% probability. The empirical proportion counts true and false certified lines in the denominator (1/57 for PROP).
- **Table "Status of the statements"** separates exact results, results exact under the linear model or under fixed
  Gaussian predictions, sufficient conditions, modelling assumptions, and approximations or calibrated values.

## 17. Added later on 2026-12-22: the bounds of the order MIQP (Appendix D, Proposition 3)

- Both formulations of the order problem give a valid upper bound: q_R = q_R(x) and t_R = chi(delta_R, q_R) is feasible in
  each, also with the small squares fixed at their largest value.
- "Fixing the small squares costs at most 0.01 CNY per question" holds for delta_R >= delta_* = 0.384 only. A first draft
  claimed it for every question. Below delta_* chi decreases on an interval, with slopes down to -0.86 at delta = 0.1 and
  -12 at 0.01, so a smaller q can raise the bound by more. The bound stays valid; only its tightness is not guaranteed.
- A valid formulation is no guarantee for the solver: Gurobi returned bounds below the optimum for the square form
  (`experiments/node_miqp/P1/PLAN_FORMULATION_COMPARISON.md`, sections 7 and 8).
