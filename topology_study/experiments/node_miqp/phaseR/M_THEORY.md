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

## References

- Kass, R. E. and Raftery, A. E. (1995). Bayes factors. JASA 90(430), 773-795.
- Royall, R. (2000). On the probability of observing misleading statistical evidence. JASA 95(451), 760-768.
- Ville, J. (1939). Étude critique de la notion de collectif. Gauthier-Villars.
- Jeffreys, H. (1961). Theory of Probability, 3rd ed. Oxford.
