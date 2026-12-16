# The margin m: what it means, its three roles, and how phase R calibrates it

Written 2026-12-16, before any phase R row (the user: "Reconsider and calibrate m. Examine its theoretical
justification and run a sensitivity analysis using evidence ratios of 10, 30, 100, 300 and 1,000 (m = ln K).
Distinguish its roles in leader switching, question closure and certification.").

## 1. What a gap of m means

The score of a tree T is the half-BIC (`node_study.score`: H(T) = -ln L̂(T) + (k_T/2) ln N, in score units). For two
trees R and T,

    H(R) - H(T) = ln[ L̂(T) / L̂(R) ] - ((k_T - k_R)/2) ln N ≈ ln B(T : R),

Schwarz's approximation of the log Bayes factor of T against R (Kass and Raftery, 1995, section 4.1.3). So a gap of m
means the data favour T over R by an evidence ratio of about K = e^m. The frozen m = 4.6 is K ≈ 100: "decisive" on
Jeffreys' scale, and "strong" near "very strong" on Kass and Raftery's scale (2 ln K = 9.2 against 10). Phase R's
grid is K = 10, 30, 100, 300, 1000: m = 2.303, 3.401, 4.605, 5.704, 6.908. VAL0 keeps 4.6 (ln 100 = 4.605: the
reference runs are VAL0 unchanged).

## 2. How often a wrong tree reaches the margin

- **Two fixed hypotheses.** If the data come from T, the likelihood ratio L(R)/L(T) has expectation 1. By Markov's
  inequality, R is favoured by K or more with probability at most 1/K (Royall's universal bound, 2000).
- **Hourly looks.** The ratio, taken hour after hour, is a non-negative martingale under T. Ville's inequality bounds
  the chance that it EVER reaches K during the day by 1/K. So the probing day's hourly looks do not raise the bound.
- **Fitted parameters.** The trees' line parameters are fitted, so the ratio of maximised likelihoods is not a
  martingale, and the bound holds only approximately.
  - For nested trees that differ by d parameters, 2 ln(ratio) is asymptotically χ²_d.
  - Then P(gap of the likelihood alone ≥ m) = P(χ²_d ≥ 2m): about 0.0024 for d = 1 and exactly e^-m = 1/K for d = 2,
    at m = 4.6.
  - The BIC penalty, (d/2) ln N with N the number of observations, lowers these further when the wrong tree has the
    more lines.
- **Many comparisons.** A day asks q questions, and a certificate compares a line with every rival at its node. The
  union bound gives at most q/K for "some wrong rival reaches m". The node flip test's bound covers every union at
  the node in one test (one MIQP bound), but not the meter moves and the questions together.
- **Model error.** The model is linearised, the noise is estimated, and loads are not modelled exactly. When it is
  misspecified, a wrong tree can gain evidence steadily, and no K bounds that. That is why the evidence rate κ is
  fed back hourly and why wrong certificates are counted on the data (the full check), not taken from the bound.

## 3. The three roles

| role | where (code) | what a larger K does | what a smaller K does | what it can cost |
| --- | --- | --- | --- | --- |
| leader switching | `probe_cert.LEAD_MARGIN` (the hourly leader and the day's leader), `probe_cert.SWITCH_MARGIN` (climb's polish moves and its move to a better rival; the rebuild of the questions once the leader beats their tree) | keeps the working tree longer: fewer rebuilds, but orders planned from a tree the data already disfavour | follows the data sooner: more rebuilds and question sets, and noise can move the leader back and forth | probing aimed at the wrong questions; spend on rebuilt questions |
| question closure | `probe_cert.M` everywhere else in the day: the rivals' window (questions within m), each question's target (`target`, `margin`), the stakes and order rates; the load's place at m + ln 50 (`PLACE_MARGIN`) | asks more questions and keeps paying for each until its gap reaches m: more spend, more questions answered decisively | stops paying sooner: less spend, more questions closed by chance | spend; questions closed the wrong way, so the day's tree keeps a wrong line |
| certification | `node_probe2.certify` (node flip test gap_low ≥ m and one-meter gap ≥ m; `node_study.M`), reported only | fewer true cabinet lines certified (coverage) | more coverage, more wrong certificates | the reported guarantee itself |

Two other uses are not part of phase R's m study:
- `node_probe2.PREV_POLISH`, the day-end polish of the previous leader (m in VAL0), is phase R's experiment R2;
- `node_probe2.KEEP_MARGIN` is unused by VAL0 (`prev_margin` off).

Algorithm 1 itself does not read m: its polish takes moves above 10⁻³, and a line is added when it pays its BIC price.

## 4. How each role is measured (pre-registered in EXPERIMENTS.md, phase R)

- **Certification:** offline and exact. One certify per line gives its two gaps. The node gap is the node MIQP's
  bound, whose limit does not depend on m. A line is certified at m iff min(node gap, meter gap) ≥ m. So every K is
  read from the same solves (`diagnostics/cert_margin.py`). It covers the true cabinet lines found and every false
  cabinet line, at 8 + 0, 6 + 0, 5 + 0 and 5 + 1 (VAL0's trees).
- **Leader switching and question closure:** they change the orders, so each K is a new probing day. The day is VAL0's,
  from the same 5 + 0 starts as the random baseline, with one role's m set to ln K and everything else VAL0's. VAL0's
  own day from the same starts (K = 100, "K100") is the reference, run beside them.

## 5. Every m in VAL0 (Algorithms 1 and 2), and whether each is reasonable

Added 2026-12-16, after R2 and R3's certification. The user asked: "there are several different 'm's in the alg
1&2 now, identify and think about if it is reasonable". The user also said: "what I am more concerning is the
accuracy of output topo rather than certification". The list is read from the code at dd6d736: VAL0's settings
(`main_cases.arm_settings`), `node_probe2` and `probe_cert`. "Output" asks whether the threshold changes the tree
the method reports.

### 5.1 The list

| # | where | threshold | what it decides | changes the output tree? |
| --- | --- | --- | --- | --- |
| | **Algorithm 1** (every x + 0 tree; a probing day's new tree T_N) | | | |
| 1 | `model.py`: H = crit N / 2 | each line pays (p_s/2) ln N − λ, λ = 1.96 | the BIC price of a line; λ = ln(1/ρ) is the structural prior | yes: part of H |
| 2 | `search.node_price` (`node_gamma` 0.5) | + 0.5 ln(2^c − c − 2) for a line found at a node with c > 9 children | extended BIC: a line chosen among many unions pays the log of their count | yes: in line generation only |
| 3 | the search: generation, selection, swaps, stability (`PRICING_TOL` 1e-7) | any decrease of H | every step of the loop | yes |
| 4 | the new tree's polish after the loop (`node_probe2.end_margin`) | 10⁻³ | one-meter moves | yes |
| 5 | the certificates (`node_probe2.certify`, `node_study.M`) | m = 4.6 on the node flip test's gap and the one-meter gap | which cabinet lines are reported as certified | no: VAL0 has no decided step |
| – | labels, the decided step, `KEEP_MARGIN` | m | off in VAL0 | no |
| | **Algorithm 2, the hours of a probing day** (`probe_cert`) | | | |
| 6 | `LEAD_MARGIN` | m | the hourly leader, which plans the orders, changes only to a tree better by m | indirectly: which questions |
| 7 | `SWITCH_MARGIN` (`STEADY`) | m | the climb's polish moves and its move to a better rival; the rebuild of the questions | indirectly |
| 8 | `M` (closure) | m | rivals within m are the questions; a question is answered at a gap of m; stakes and order rates use m − gap | indirectly: spend and answers |
| 9 | `PLACE_MARGIN` | m + ln 50 = 8.5 | the unmetered load's place question | indirectly |
| 10 | ψ = 20,000 CNY / 4.6 | – | the price of evidence in the order MIQP (CNY per score unit) | indirectly: order sizes |
| | **Algorithm 2, the day's end** (`probe_cert.day_end`, `node_probe2.refit`): the steps that pick the output | | | |
| 11 | the hours' last leader check (`LEAD_MARGIN`) | m | the day's leader among the questions' trees | yes |
| 12 | `END_CLIMB`: the climb on all data (`SWITCH_MARGIN`) | m | the day's leader takes polish moves and better rivals only by m | yes |
| 13 | `PREV_POLISH` | m | the previous leader's polish: T_L | yes (R2's B3: 10⁻³) |
| 14 | the new tree's polish | 10⁻³ | T_N | yes |
| 15 | the final choice (`prev_margin` off) | 0 | the lower H of T_L and T_N; a tie keeps T_L | yes |
| 16 | the day's certificates | m | as row 5 | no |

So in VAL0, m never touches a tree that Algorithm 1 makes from passive days (8 + 0, 6 + 0, 5 + 0). It touches a
probing day's output in two ways. Directly, three m steps on the leader's side (11-13) run before the margin-0
choice (15). Indirectly, through what the day asks (6-10).

### 5.2 Are they reasonable? Judged by the output tree's accuracy

**(a) The output tree (rows 11-15).**
- The tree with the lowest H among the candidates is the posterior mode under the BIC approximation (section 1). It
  is the choice most likely to be the right tree.
- A margin there biases the choice toward the incumbent. That is reasonable only if the incumbent has evidence the
  score does not see. It has none: both trees are scored on the same full data.
- The rows agree:
  - phase P's day-end study: rule B (margin 0) beat margin m;
  - R2: one polish tolerance (B3) beat the leader's polish at m, by one meter.
- VAL0 still puts two m steps (11, 12) on the leader's side of the final choice. A rival that beats the day's
  leader by less than m at the day's end, and a climb step below m, never reach the margin-0 choice. By the same
  argument, this is not reasonable for the output.
- Candidate, not tested and not adopted: **the day's end at margin 0 throughout.** The hours' last check would run
  at margin 0, the end climb and the leader's polish at 10⁻³ (B3), and the output would be the lowest-H tree the day
  holds. It can be tested offline on the 96 fixed day ends, as R2 was, with no new probing.

**(b) The probing controls (rows 6-10).** They steer where the day spends money; they do not pick the output. A
margin here is a control setting, not an estimate.
- *Switching (6, 7)* is hysteresis. It keeps the orders aimed at one tree instead of chasing near-ties: the STEADY
  history records home 47 of M2s_0 placed again hour after hour. The kind of rule is reasonable. The value 4.6 is a
  convention (Jeffreys' "decisive"), not a derived number. R3's S arms measure it.
- *Closure (8)* is the stopping threshold of a sequential test (Wald): a question closes at evidence ratio K. The
  kind of rule is reasonable. Its value trades spend against questions closed the wrong way. R3's C arms measure it.
- *An inconsistency.* Three rules answer the same question, "how much more evidence does a choice among many
  options need":
  - the load's place (9) adds ln 50 for its ~50 rivals, a multiple-comparison price;
  - the other questions add nothing;
  - Algorithm 1's wide-node price (2) adds 0.5 ln(count).
  So the factor on ln(count) is 1, 0 or 0.5.
- *ψ (10)* stays at 20,000 / 4.6 when the C arms change m. It is a unit price (CNY per score unit), so keeping it
  fixed is right: the value of evidence does not change with the closure threshold.

**(c) Certification (rows 5, 16)** is a report, not the tree.
- R3's offline reading supports m = 4.6: K = 100 has 1 wrong certificate in 104 false lines, and every smaller K
  has more.
- The test compares a line only with its strongest rival. At K ≤ 30 the wrong count exceeds the bound (16 and 9
  against 10.4 and 3.5). That is what leaving out ln(the rival count) predicts.
- Secondary to accuracy.

**(d) Inside H (rows 1-3).** λ and γ are the score's priors, not decision margins. Phase N's ablation found the
wide-node price needed for accuracy. One inconsistency remains:
- the search charges γ to a line at a wide node;
- every later comparison (the questions, the day's end, the certificates) uses plain H.
So a wide-node line that would not pay its price in the search can still win at the day's end. Not measured.

### 5.3 What would make them consistent (proposals only; nothing adopted)

1. *One output rule.* Wherever a tree is chosen as the output: the lowest H at margin 0, every candidate finished
   the same way (polish at 10⁻³). B3 (R2) covers row 13. Rows 11-12 remain: the candidate above, testable offline.
2. *Control margins.* Keep one m for switching and one for closure. Change either only if R3's arms show a gain in
   MAST accuracy, or a saving in spend at no loss of accuracy.
3. *Multiple comparisons.* One convention for a choice among many, γ ln(count) with one γ. Low priority: untested;
   it touches the load question and the search.
4. *Certificates.* Leave them at m: they only report.

## 6. The principle for m (2026-12-16, under test, not adopted)

From the user's recommendations of 2026-12-16 (pasted; the user: "Yes, pre-register all"): "We should establish a
consistent principle for when to use m = ln 100 and when to use a threshold close to zero." The principle, as R4-R6
(EXPERIMENTS.md, phase R) test it:

1. **Estimating the topology: zero margin.** Wherever the aim is the best tree for the data, any meaningful decrease
   of H is taken: a numerical tolerance of 10⁻³ in H, within the model-selection prices already in H (λ, the
   wide-node γ). This covers Algorithm 1 (already so: section 5, rows 1-4), the final leader check after the last
   probing hour (row 11), the end climb (row 12), both trees' polish (rows 13-14) and the final choice (row 15).
2. **Decisions on evidence: m = ln 100.** Question closure (row 8) and certification (rows 5, 16) keep m. m is
   presented as an evidence standard, about 100:1 relative evidence, not as a guaranteed 1% error rate: section 2's
   bound fails at small K on our trees (R3's certification: 16 and 9 wrong at K = 10 and 30, against bounds of 10.4
   and 3.5).
3. **Hourly leader switching: m, provisionally** (rows 6-7). It is hysteresis against needless leader changes and
   rebuilt questions; its value needs evidence. If the results barely move between moderate values, the common
   m = ln 100 is kept for simplicity.
4. **The unmetered load's place: reconsider the fixed ln 50** (row 9). The count of competing places depends on the
   feeder and on how candidates are generated. The candidates are
   - m_s = m + ln J, with J the distinct competing places before any score filter;
   - the aggregate evidence −ln Σ_j exp(−g_j) ≥ m, with g_j the gap to competing place j. This is the posterior odds
     of the chosen place against all the others together (a uniform prior over places, section 1's approximation).
     It reduces to g_min ≥ m when one rival dominates and to g ≥ m + ln J when J rivals tie, so it is not more
     conservative than needed when most places are clearly worse. Equivalent places (the same path) must be merged
     before the sum, or a place equivalent to the chosen one (g = 0) keeps the sum at 1 or more and the place is
     never decided.

## References

- Kass, R. E. and Raftery, A. E. (1995). Bayes factors. JASA 90(430), 773-795.
- Royall, R. (2000). On the probability of observing misleading statistical evidence. JASA 95(451), 760-768.
- Ville, J. (1939). Étude critique de la notion de collectif. Gauthier-Villars.
- Jeffreys, H. (1961). Theory of Probability, 3rd ed. Oxford.
