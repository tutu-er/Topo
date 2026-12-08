# The search of Algorithm 1 (X240): an analytic review of its drawbacks, and ideas

2026-12-08. The user: "I think it is too heuristic, you should give me an analytic report about the drawbacks of
searching strategies, and any ideas". A development analysis: seeds 81-83 and the phase H rows, plus one new measurement
(`diagnostics/trap_check.py`, Appendix B). Nothing here changes the frozen method (tag `freeze-20261206`). E7 numbers
appear only in section 4, about how results are reported, never to tune.

## Summary

1. **What the search solves.** Algorithm 1 minimizes H over trees. This is best-subset regression with nonnegative
   coefficients, with one pair of columns for every subset of meters (exponentially many) and a conflict rule (two
   crossing lines cannot both be in a tree). Equivalently it fits a tree-structured impedance matrix. Least-squares tree
   fitting is NP-hard. So every guarantee the method gives is **relative**: to a pool (the tree MIQP) or to a
   neighbourhood (pricing, swaps, end steps). None is global, and on a real feeder the method cannot tell a search
   failure from a data limit.
2. **The main search failure, the cabinet trap, has a mechanism we can compute.** Three effects combine.
   (a) When the flows of two sibling cabinets are positively correlated (residential loads share a daily pattern;
   here 0.60), their union is the best *single* line, so one-line generation builds the compromise first.
   (b) The PCC whitening makes the two true lines' columns negatively correlated, so the true pair pays much more
   together than the two lines apart (here 15-18 H units more).
   (c) When the compromise also *crosses* a true line, the tree rule forbids every one-line way out. The barrier is the
   blocking line's own gain. Measured on M2p_1 s81 (section 3.2).
3. **More passive data turns data limits into search failures, and probing removes them.** The pair's reward and the
   union's lead both grow with the data, so with 8 days the truth wins by 28.9 but the search stays trapped (with 6
   days the compromise was the better tree). Probing moves some flows on purpose: that lowers the correlation, which
   both lowers the barrier and raises the reward. This explains the audit's finding that **no tree has a search
   failure after one probing day**.
4. **After probing, the remaining errors are statistical.** A stronger search therefore helps the passive comparator
   more than the proposed method. On E7, 51 of the 84 meters between 6 + 0 and 5 + 1 are search failures of the
   passive trees (section 4). The paper should report this split.
5. **The margin m mixes estimation and decision.** It is a sound threshold for *saying* a line is decided (odds of
   about 100 : 1 by the score's own reading, which still needs calibration). Used as a brake on the search path, it
   leaves sure-enough improvements untaken (day ends); removed, the search takes improvements too small to be evidence,
   and they lose meters (passive starts). The principled fix is to decide on each line's evidence, with m applied to
   reporting, not to the path (idea I3; its cheap form needs no new solver).
6. **Wide-node solves are judged by relative gaps.** H is about 7,000 units, decisions need 1-5. The root's two-line
   solve on M2p_1 s81 ended at its time limit 2.5% from its bound: **180 H units, 39 times m**. Time limits also make
   the results run-dependent (the same solve gave 25 + 26 on one machine and 20 + 32 on the other).
7. **What a better search could win (section 8.7, development seeds).** A perfect search under the method's own rules
   would still lose 89, 41, 17 and 4 meters (5 + 0, 6 + 0, 8 + 0, 5 + 1 end), against 171, 71, 45 and 18 delivered.
   The search failures are few: in H, 11 trees and 98 meters, 71 of them on two cases. They sit at the large root lines
   of the parallel-cabinet layouts and M1. The laterals' losses are the data's and the margin's. So an emphasis on large
   root lines is worth at most about 2 points of MAST at 5 + 0 and under 1 point from 6 + 0 on.

## 1. The problem, stated exactly

**Model** (`ptid/method/model.py`). After the meters' offsets are removed and the shared PCC error is whitened
($S = I - \gamma \mathbf{1}\mathbf{1}^\top/n$, $\gamma = 0.886$ on M2p_1 s81), the data are one vector $y$ of
$N = Tn$ values. A line $C$ (a set of leaves) has two columns,

$$a^r_C = 2\,P_C \otimes w_C, \qquad a^x_C = 2\,Q_C \otimes w_C, \qquad w_{C,i} = [i \in C] - \gamma |C|/n,$$

where $P_C(t)$ and $Q_C(t)$ are the summed flows of $C$'s leaves. For a family $F$ of lines, $\mathrm{RSS}(F)$ is the
residual of the bounded fit $0 \le r_C, x_C \le 1$ pu, divided by $\sigma^2$, and

$$H(F) = \tfrac12\,\mathrm{RSS}(F) + \kappa\,|F|, \qquad \kappa = \ln N - \lambda \quad (p_s = 2,\ \lambda = 1.96).$$

Pricing and prune add the extended-BIC price $\gamma_e \ln(2^c - c - 2)$ for a line chosen among the unions of a node
with $c$ children ($\gamma_e = 0.5$: 3.1 at 9 children, 8.7 at 25; Chen and Chen 2008).

**Scale.** 74 meters, 5 days: $N = 8{,}880$, $\kappa = 7.1$; 8 days: $N = 14{,}208$, $\kappa = 7.6$. For a good tree
$\mathrm{RSS} \approx N$, so $H \approx N/2$, about 4,400-7,100. Decisions are made at $m = 4.6$: a relative
precision of about $6 \times 10^{-4}$.

**Feasible set.** $F$ is a tree when its lines are pairwise nested or disjoint (laminar).

Two equivalent views and one approximate one, each with known results:

- **Best-subset regression with conflicts.** Choose lines (two columns each) from $2^n - n - 2$ candidates; crossing
  lines conflict. Best-subset selection is NP-hard (Natarajan 1995).
- **Tree-matrix fitting.** A tree with $r \ge 0$ defines $R_{ij} = \sum_{C \ni i, j} r_C$, the resistance of the path
  that meters $i$ and $j$ share (and $X$ alike, on the same tree). These are the matrices of dendrograms
  ($R_{ij} \ge \min(R_{ik}, R_{jk})$ for distinct $i, j, k$, and $R_{ii} \ge R_{ij}$: the ultrametric condition).
  Least-squares fitting of ultrametrics and tree metrics is NP-hard (Křivánek and Morávek 1986; Day 1987). Our problem
  is that fit, with LinDistFlow as the design and a price per internal node.
- **Bayesian model choice (an approximation).** With $\sigma^2$ known, $-2\log$ of the maximized likelihood is
  $\mathrm{RSS}$ plus a constant, and BIC adds $\ln N$ per parameter, two per line. So
  $H = \tfrac12\mathrm{BIC} - \lambda|F|$ + const, which is the Laplace (BIC) approximation of
  $-\log[p(y \mid F)\,\pi(F)]$ with $\lambda$ as the log prior odds of a line (Schwarz 1978; Kass and Raftery 1995).
  A difference $\Delta H$ between two trees then approximates minus their log posterior odds; read literally, $m = 4.6$
  is odds of 100 : 1. Three reasons not to read it literally:
  (i) the approximation drops terms of order one per model (the prior density of $r, x$ and the Fisher information's
  determinant), so differences of one or two units are not evidence either way;
  (ii) it assumes the estimate is inside the parameter space, and many fitted $r, x$ sit on a bound (0 or 1 pu);
  (iii) LinDistFlow, the load model and the noise model are approximations, and with $N \approx 10^4$ a misspecified
  likelihood makes the posterior far too sure (it concentrates on the model closest to the data, with extreme odds).
  So any probability read from H must be calibrated on the development seeds before it means anything (idea I3).

## 2. The search, as neighbourhoods

| Step | Code | What one step can change | Exact? |
|---|---|---|---|
| Vote pool | `builder_trees`, `first_votes = 3` | which lines exist at the start | an input, not a search |
| First tree | `identify.solve` | best tree over the pool (local search, then the tree MIQP, 900 s) | over the pool only, and only when the gap closes; at 52-74 meters proved solves never came (`Settings.until_stable`) |
| Line generation | `search.best_addition` | one line added at one node (at most 10 per pass) | all unions enumerated up to 9 children; node MIQP (240 s) beyond |
| Selection | `identify.solve` over the pass's lines | best tree over the pass's lines | as the first tree |
| Swaps | `search.node_swap` | one line out, the best union at its parent in | as line generation |
| End steps | `main_cases.one` | root swap, one-meter polish, prune, decided step | exact single moves |
| Probing questions | `probe_cert.questions` | one-edit rivals within m | exact scores, one edit |
| Day end | climb (step m) and refit | moves worth m or more | as the questions |

X240 runs the passes until one changes nothing (at most 8), then the end steps once.

**The blind spot, exactly.** A line is compatible with a tree (crosses none of its lines) if and only if it is a union
of the children of one node of the tree (Appendix A1). So exact pricing at every node reaches *every* compatible line,
and *no* crossing line. A crossing line can enter only from the pool (the builders' votes) or through a move that takes
out what it crosses (the swaps at a parent, RS's drop-one lines, SP).

## 3. Drawbacks

### 3.1 Every certificate is relative; there is no global bound

- The tree MIQP's bound covers its pool; the node MIQP's bound covers the unions of one node of one tree. Over the
  $2^n$ candidate lines there is no bound.
- This is not a missing feature that is easy to add. The problem is NP-hard (section 1), and the cheap global bounds
  for a price per selected column (Lagrangian bounds of an $\ell_0$ penalty) are known to be weak.
- **Consequence.** On a real feeder the method cannot tell a search failure from a data limit. The branch audit could
  only because it had the true tree to score. What is realistic is a *stated* neighbourhood certificate (idea I5).

### 3.2 The cabinet trap: correlation, whitening and the tree rule

Three effects. Each is derived in Appendix A and measured on M2p_1 s81 (Appendix B: A = the true 22-meter cabinet line,
B = the true 31, C = their union, every other true line kept).

**(a) With positively correlated sibling flows, the union is the best single line.** In a simple model (two cabinets of
equal size and impedance, unit flow norms, flow correlation $\rho$, explained energy $E$ of one cabinet in
$\sigma^2$ units):

$$H\text{-gain}(C) - H\text{-gain}(A) = \tfrac12 \rho E, \qquad H\text{-gain}(A{+}B) - H\text{-gain}(C) = \tfrac12 (1-\rho) E - \kappa.$$

So for any $\rho > 0$ one-line generation (which takes the best union at a node) builds the union first. Every swap of
the union for one cabinet then costs $\tfrac12\rho E$ (the barrier), while the pair pays only when the decorrelated
part beats a line's price (the reward). Cabinet flows of residential loads share the daily pattern: on M2p_1 s81 the
correlation is 0.60 for P and 0.52 for Q. Measured at 8 days: the union gains 24.4, the 22 alone 17.6, the 31 alone
17.3 (at 6 days the 31 alone led the union by 1.2; the union's lead grows with the data).

**(b) The PCC whitening makes the true pair complementary.** For disjoint lines A and B,
$\sum_i w_{A,i} w_{B,i} = -\gamma (2-\gamma) |A||B|/n < 0$, so their columns are *negatively* correlated when their
flows are positively correlated. Then each line alone explains less than its share and the two together more than the
sum (a suppressor pair). Measured: the pair gains 14.6 (6 days) and 17.7 (8 days) more than the two lines apart.
One-line moves price lines one at a time, so they undervalue every true line of such a pair.

**(c) The tree rule closes the way out when the compromise crosses a true line.** If the compromise is exactly the
union, a one-line path exists: add A below it, add B below it, prune the union. Measured at 8 days every step pays
(+3.4, +17.3, +7.6). But the delivered compromise on M2p_1 s81 8 + 0 is a 51-meter line that crosses the true 31 and a
true 4. B cannot be added below it (it would cross), so the only one-line moves are swaps, and both raise H (+5.9 for
the 31, +12.4 for the 22), while the pair swap lowers it by 28.9. In general, a false line that crosses a true line
must leave before that line can enter, so the barrier is the false line's own gain, and the better the compromise
fits, the higher the barrier.

**What follows.**

- One-line generation is biased toward compromises at wide nodes, and only a k-line exchange gets out (k = the number
  of true lines merged). At the root these are k-line node MIQPs over 20-25 children (section 3.3).
- **More passive data turns a data limit into a search failure.** The reward grows with the data and so does the
  union's lead, so the first choice does not flip. On M2p_1 s81 the true pair loses to the delivered compromise by
  2.7 at 6 days (a data limit) and beats it by 28.9 at 8 days, where the search stays trapped (28 meters lost: a search
  failure).
- **Probing removes the trap.** Orders move the flows of some meters on purpose, which lowers the correlation between
  the parts of a compromise: the barrier shrinks and the reward grows. This is the analytic reason behind the audit's
  finding that no tree has a search failure after one probing day.

### 3.3 Wide-node moves are not solved, gaps are relative, and time limits make results run-dependent

- The node MIQP linearizes the products $r z_a z_b$ with McCormick inequalities over all pairs of children:
  $c(c+1)/2$ product variables per coefficient (325 at 25 children), with every coefficient of the tree refitted. The
  continuous relaxation of such products is weak, so the bound moves slowly.
- Its MIPGap is $10^{-4}$ relative, about 0.7 H units at $H \approx 7{,}100$: fine when proved. At wide nodes it is
  not. The root's two-line split solve on M2p_1 s81 8 + 0 (960 s, 4 threads) stopped at its time limit at objective
  1.01085 and bound 0.98548 (crit units): 2.5% relative, **180 H units, 39 times m**.
- A time-limited answer depends on threads and timing. The same split solve gave 25 + 26 meters on the PC and 20 + 32 on
  the server; the PC's answer led the start by 13.9, became the leader at hour 0 and the day ended a meter worse.
- *(Corrected 2026-12-08: an earlier version said nothing breaks the symmetry of the two lines of a two-line solve.
  `search.node_miqp_multi` does break it: line 2 is used only if line 1 is, and its smallest child comes after line
  1's. Every two-line solve of the method goes through it. The weak bound is the relaxation's, not the symmetry's.)*
- The extended-BIC price raises the bar of a k-line exchange by 8.7 H per extra line at 25 children.

### 3.4 The pool decides which crossing lines can ever exist

- Pricing reaches only compatible lines (section 2). Crossing lines must come from the vote pool. All 76 missing cabinet
  lines had **0 builder votes** (branch audit), and 98% of the pool lines that cross a true line have 1-2 votes
  (`vote_calibration.py`).
- A false line that enters early can pay its price with part of a true line's evidence and then block it: 11 of 21
  cabinet lines on seed 81 (`first_step_check.py`).
- **Why large lines are hard to see.** Under the whitening a line's meter weight is
  $\sum_i w_{C,i}^2 = |C|\,(1 - (2\gamma - \gamma^2)|C|/n)$. With $\gamma = 0.886$ and 74 meters: 15.5 for 22 meters,
  18.2 for 31, 15.5 for 53, 4.6 for 70. A line that holds most meters moves their voltages together, which looks like a
  PCC voltage change, and the whitening discounts it. A 70-meter line carries the meter weight of a 5-meter line. This
  fits the zero votes for every missing cabinet line.

### 3.5 The pipeline is not a fixed point of its own moves

The passes run until stable, then the end steps run once. The end steps change the tree (root swap, polish, prune,
decided step), which can open new pricing and swap moves that are never tried. Evidence: on the 8 imperfect day-end
trees, EP (the passes again after the end steps) gained 6 meters on 3 trees and RS 9 on 4, with no loss in 48. Moves
that are each converged in turn do not give a local optimum of all moves together; one must cycle through them until
none changes the tree (variable neighbourhood descent, Mladenović and Hansen 1997).

### 3.6 The margin acts inside the search path

- m = 4.6 is a decision threshold (odds of 100 : 1 if H is read literally; section 1). In the day it is also a brake
  on the working tree (`LEAD_MARGIN`),
  and in the end steps (the decided step). With a brake, every tree that no neighbour beats by m is a stopping point:
  there are many, and which one the method stops at depends on the path.
- **Cost at day ends.** On M2s_0 s81 the question toward the truth was open all 24 hours. Its gap fell from +0.12 to
  -3.78 (about 44 : 1 for the truth if read literally), but the leader changes only by 4.6. EP took the gain
  afterwards (+1 meter).
- **But taking every gain is not the answer.** On 5-day passive starts RS and EP lost meters exactly where H already
  scores a wrong tree below the truth (A2p_1 s83 by 5.3, M2p_1 s83 by 3.5): the search found lower H, and H was
  wrong. SW lost a meter on a gain of 0.24, which is far inside the order-one error of the score's approximation
  (section 1): no evidence either way. EP's loss on M0_0 s82 lowered H and MAST together, from one wrong basin to
  another. No search can fix this; it is statistical error.
- **Conclusion.** The decision should act on how sure we are of each line, not on the order in which trees were
  visited (idea I3).

### 3.7 Identifiability limits what any search can find

- With evidence arriving at a rate $D$ per hour (the expected log-likelihood ratio of two trees), a gap closes at $D$
  per hour, so a decision by m takes about (gap + m) / $D$ hours (Wald 1945). For meter 53 on M2s_0 s81,
  $D$ = 0.09-0.27 per hour: 17-52 hours (29 at the day's observed average). One day is too short: a home between two
  similar parallel lines gives almost the same voltages from either side.
- On passive starts the data class dominates: seeds 81-83 lost 103 of 171 meters to it at the 5-day start (search 58,
  margin 10); E7 60 of 97.

### 3.8 Settings without a derivation

$\lambda$ (a prior from 84 real feeders) and m (a log-odds threshold, uncalibrated) have a meaning. K = 9, the SP distance d = 2, the
time limits (240, 900, 960 s), at most 8 rounds, 10 additions per pass and $\gamma_e = 0.5$ are settings; their effect
is known only through run outcomes.

## 4. What this means for the reported results

The branch audit's classes (meters lost: search + margin + data):

| Trees | Lost | Search | Margin | Data |
|---|---|---|---|---|
| E7 6 + 0 | 103 | 51 (4 trees) | 25 | 27 |
| E7 5 + 1 end | 19 | 0 | 0 | 19 |
| Seeds 81-83 6 + 0 | 71 | 0 | 15 | 56 |
| Seeds 81-83 5 + 1 end | 18 | 0 | 3 | 15 |
| Seeds 81-83 8 + 0 | 45 | 28 (M2p_1 s81) | 0 | 17 |

The audit is local: it tests one move or one joint move per missing line. Section 8.7's global test compares the
delivered tree with the decided truth on the method's own score. On seeds 81-83 it agrees in H (6 + 0: 3 meters; 8 +
0: 30), but with the wide-node price it finds 22 meters at 6 + 0.

On E7, 51 of the 84 meters between 6 + 0 and 5 + 1 are search failures of the passive trees. A reviewer can ask
whether the passive comparator was searched as hard as it could be. Two honest answers exist and both should be
written: (i) probing also makes the search easy (section 3.2: it decorrelates the flows), which is a real benefit of
probing; (ii) the decomposition above, or the passive comparator run with the strongest search too. This is about
reporting, not tuning: E7 does not change the method.

## 5. Ideas

Each idea says which drawback it answers, its cost, and how it would be tested. Any adoption is a new version:
developed on seeds 81-83 (seed 81 first), then a new freeze and new test seeds 93-94.

**I1. Make the delivered tree a fixed point of all the method's moves** (3.5). Cycle passes and end steps until
neither changes the tree. This is the standard definition of a local optimum for several neighbourhoods. Cost: small
(EP already does it). Evidence: +6 meters at day ends, no loss in 48. On passive starts it must use the decision rule
of I3, not "any gain" (3.6).

**I2. Exact k-line exchanges where the analysis predicts traps** (3.2, 3.4). The move: take out a line F, and at F's
parent put in the best one or two lines, which may cross F's place (RS's drop-one lines and SP do this). Section 3.2
says where to look: lines at wide nodes, large lines (low whitening weight), and lines whose candidate parts have
correlated flows. Each solve must be proved to a gap below m in H units (I4), or it says nothing. Cost: moderate (one
two-line node MIQP per suspect line). Test: the 13 imperfect seed-81 x + 0 trees and the starts with search failures;
success = M2p_1 s81 8 + 0 found the same way on two machines.

**I3. Decide on each line's evidence, not on the search path** (3.6, 3.7, 3.1). Proofs in Appendix A6.

*The model.* Give each tree the weight $w_T = e^{-H(T)/\tau}$. With $\tau = 1$ this is the BIC approximation of the
posterior (section 1); because of the three reasons given there, $\tau$ is a calibration constant, fitted on the
development seeds so that lines given probability $p$ are right about a fraction $p$ of the time (a reliability
curve). The evidence for a line $C$ is its log-odds

$$\ell(C) = \log \sum_{T \ni C} w_T - \log \sum_{T \not\ni C} w_T .$$

*Two ways to compute it, and what each gives.*
- **Max version** (each sum replaced by its largest term): $\tau\,\ell_{\max}(C) = \min_{T \not\ni C} H(T) -
  \min_{T \ni C} H(T)$. The method's flip test computes this over a neighbourhood (the line removed, or replaced by
  the best other union at its node), so nothing new is needed. Its lines with $\ell > 0$ are
  exactly the lines of the best-scored tree (A6), so here the "majority tree" *is* the best-scored tree. What the max
  version changes is only the rule: the output is the best-scored tree among all trees the run has scored (no brake),
  and a line is reported decided when $\tau\,\ell_{\max} \ge m$, i.e. its flip test passes. This is the **cheap form**;
  EP and RS at the day ends were rough versions of it (+6 and +9 meters, no loss in 48).
- **Sum version** (needs many trees): it differs from the max version only when many trees share the weight, for
  example many near-equal places of one meter. Then (i) the lines with $p(C) > \tfrac12$ always form a tree, and (ii)
  this majority tree minimizes the expected number of wrong plus missing lines (Holder, Sukumaran and Lewis 2008; A6).
  It is *not* shown to be best for MAST, our first measure; a MAST-optimal output has no such simple form.

*Decided lines.* $p(C) \ge 0.99$ is $\ell(C) \ge \ln 99 = 4.6$. Only in the max version is this "the best tree
without $C$ is worse by m"; in the sum version it is a statement about the summed weights.

*Probing targets.* With the majority output, the expected count of wrong plus missing lines (the Bayes risk) is
$R = \sum_C \min(p(C), 1 - p(C))$. The day should choose orders that lower the expected $R$ most per CNY (value of
information; Chaloner and Verdinelli 1995). This replaces "questions within m of the leader" by "lines whose
decision is uncertain", and it gives a stopping rule: stop buying when the expected drop in $R$ is worth less than its
price. The working tree for planning may keep its brake; the output does not.

*Limits, stated honestly.*
- The sums run over all trees; any computed $p$ runs over the trees found. A set from one basin is overconfident.
- The tree MIQP's solution pool (Gurobi's PoolSearchMode = 2) gives the K best trees *of the pool*: it finds the
  largest weights but misses crowds of many small ones, and it says nothing about lines outside the pool.
- MCMC would sum properly, but it must cross the same barriers as the search (3.2).
- Calibration needs many lines with known truth: the development seeds' trees, all days and settings together.

Cost: the cheap form is small (no new solver; uses the flip tests that exist). The sum version and the new probing
targets are large, and touch the probing day: the user's decision. Test of the cheap form: case by case on seed 81's
5-day starts and day ends, the best-scored tree among the trees each run visited against the delivered tree, MAST
first; and the reliability curve of $\ell_{\max}$ for the calibration of $\tau$.

**I4. Make wide-node solves exact, or honest** (3.3).
- (a) Record every node MIQP's gap in H units and treat a gap above m as *unproved*, never as an optimum.
- (b) Stop solves by Gurobi's WorkLimit, not TimeLimit, with fixed threads: the same result on the same machine
  type, every run.
- (c) ~~Break the symmetry of two-line solves (order the two lines by their smallest child).~~ Already in the method
  (`search.node_miqp_multi`); nothing to do (corrected 2026-12-08).
- (d) Strengthen the relaxation: with a Gaussian prior on each line's r and x (a ridge term with a physical meaning:
  typical cable impedances), the per-line terms become perspective functions with much tighter relaxations (Frangioni
  and Gentile 2006; Bertsimas and Van Parys 2020). This changes the estimator, so it is a new model, not just a faster
  solver.

Cost: (a)-(c) small; (d) moderate. Test: the root of M2p_1 s81 8 + 0, gap in H units at 240 s and 960 s before and
after, and the replay's 25 + 26 vs 20 + 32 difference gone under (b).

**I5. A stated certificate** (3.1). Report for each tree: "no exchange of up to k lines at any node lowers H by m,
with every node gap proved below m", plus the line probabilities of I3. This is the strongest honest statement at 74
meters, and it separates search from data without the truth: a line with $p$ near 0.5 inside a proved neighbourhood is
a data limit.

**I6. A fair comparator** (section 4). In the paper, give the passive trees the same strongest search, or report the
search/margin/data split. Cost: reporting only.

**I7. Orders that decorrelate uncertain splits** (3.2, 3.7). When I3 leaves a large line uncertain between itself and
a split, plan orders that move one side's flows: they lower the correlation that makes the trap. This is what the
probing day already does for its own questions; the split question of 2026-12-08 failed because a single time-limited
split proposal was wrong, not because the idea is wrong. With I3 and I4 the split comes from a proved set of trees.

## 6. Not recommended

- **A lower price κ or margin m.** They change the estimator, not the search; false lines rise.
- **Greedy moves or random restarts.** No guarantee, and against the project's rule; greedy only as a labelled
  baseline or a warm start.
- **MCMC over trees at 74 meters.** It samples the right posterior in principle, but it crosses the same barriers by
  chance and needs tempering; costly, and its convergence cannot be checked well.
- **One MIQP over all lines.** $2^n$ columns; not possible.

## 7. Suggested order

1. I4 (a)-(c) and I1: cheap, deterministic, measurable on seed 81.
2. I2 at wide nodes, on passive trees.
3. I3's cheap form (the best-scored tree visited, flip tests for "decided"), with the calibration of $\tau$; then its
   sum version with I5 and I7, the user's decision, since it touches the probing day.
4. I6 in the paper, whatever is adopted.

## 8. What the experiments found (2026-12-08)

The experiments are listed in EXPERIMENTS.md ("Why the strategy falls short": CF1-CF4, HA1). They use development seeds
81-83 only, and nothing here is adopted.

### 8.1 Unproved wide-node solves are common and large, but they repeat (CF1)

- **The solver census** covers X240 on seed 81 at 6 + 0, rerun twice on the server, with 635 MIQPs per run.
  - The objective is 0.99-1.12 crit units, so a relative gap times N/2 is its size in H units.
  - Proved solves end within 0.54 H of their bound, and every tree MIQP proves.
  - Node MIQPs by width:

    | Children | Solves | Stopped by the limit | Gap of the stopped ones (H) |
    |---|---|---|---|
    | 10-14 | 333 | none | - |
    | 15-19 | 254 | 3-4% | median 13 |
    | 20 or more | 15 | 47% | median 77, up to 399 at M2p_1's 27-child root |

  - All but one stopped solve are above m, so they are unproved.
- **Yet the frozen run and both reruns delivered the same tree on all 16 cases.** On one machine a time-limited
  answer repeats, so the unproved solves do not cause spread there. The only spread seen so far is the split
  question's 25 + 26 against 20 + 32, which came from two machines with 4 threads.
- The stopped solves sit in 9 cases, 6 of them imperfect. They do not track the errors well: M1_0 loses 4 meters with
  no stopped solve, while A2p_1, M0_1 and N0_0 are perfect despite theirs.
- **Determinism (CF2, I4 b).** With every time limit replaced by a Gurobi work limit (1.1 work units per second), two
  runs agree solve for solve: all 635 MIQPs give the same status, objective and gap. Their trees equal the timed runs'
  on all 16 cases. So determinism is cheap and exact, but it is a reproducibility property, not an accuracy fix.
- **Seeds 82-83 (one rerun each):** 31 of 32 trees repeat. The exception is M2p_0 s83. Its three root solves (24-26
  children) stop 85-183 H from their bound in both runs and return different incumbents: a 37-meter line in the frozen
  run (7 meters lost) and a 32-meter line in the rerun (2 lost), where the true lines are 31 and 22. So time-limited
  root solves do make a wide case run-dependent. Over 96 case reruns this is the only tree that differed (5 meters).
- **Proving the solves (CF1b, XC with up to 3600 s per solve):**
  - Seed 81: all 12 trees equal the frozen run's. 432 of 434 solves prove; the 2 that still stop are M2p_1 s81's
    20+-child solves (26-37 H from their bound), and its tree is the frozen run's too (7 meters lost).
  - M2p s83: 3 of its 5 solves with 20+ children still stop at 3600 s (50-53 H from their bound), and the trees move
    both ways. M2p_0 s83 gets the rerun's tree (2 meters lost, against the frozen run's 7). M2p_1 s83 gets a worse one
    (8 lost, against 4 in both the frozen run and the rerun): an 18-meter line where the true cabinet has 22, the line
    its 5 + 0 tree holds and the data preferred there by 8.7 (8.7).
  - So more time is not a dependable fix while the widest solves still do not prove: it changes their incumbents, and
    a better incumbent of the score can be a worse tree when the data lean the wrong way.

### 8.2 The trap is a failure to find the pair; more time, the fixed point and the pair swap do not open it

- **More time.** With 3600 s per solve, one-line root solves of 20-24 children prove in 3.5-14 min (E3;
  `diagnostics/node_converge_3600.txt`). With that limit (XC), the trees equal X240's on the 6 side-by-side cases
  where both ran (E3).
- **The pair swap.** XCP (one line out, up to two in, with 3600 s) equals XC on all 12 side-by-side cases.
- **The two-line solve.** At M2p_1 s81's root, on the truth without both cabinet lines (20 children), the two-line
  node MIQP does not prove in 3600 s. It stops 0.81% from its bound, about 57 H. Its incumbent is the true 31 plus a
  21-meter line that crosses no true line (not the true 22), and it scores 3.5 H *worse* than the true pair (`diagnostics/pair_converge_3600.txt`). On
  A2p_1 s83 it finds the true pair but cannot prove it (0.13%, about 9 H).
- **The fixed point** (I1, CF3) changes none of the 55 passive trees of seeds 81-83 at 6 + 0 and 8 + 0, 36 of them
  imperfect, including the M2p_1 s81 8 + 0 trap at 46 of 69 meters. The passive trees are already fixed points of
  every move the method has.
- **So the trap's search failure is a primal failure** at a node too wide for the McCormick relaxation to bound. The
  move exists (a two-line exchange) but its solver does not find the good pair. A start that contains the pair would
  win at once. SP (split the compromise in two, d = 2) supplies such a start, and took M2p_1 s81 8 + 0 from 46 to 69
  meters. Over all 192 development trees it changes 3, all for the better, none worse (8.7).
- *Correction:* the two-line solve already breaks its symmetry (I4 c). Its weakness is the relaxation, not the
  symmetry.

### 8.3 The score is a log-odds at a temperature, and the temperature differs by kind (CF4)

- The day's gaps H(rival) - H(questions' tree) were checked against the truth: 583 last-hour questions on the 5 + 1
  rungs and 1,671 on the 4 + 1, 6 + 1 and 7 + 1 rungs.
- The fit is P(rival right) = 1 / (1 + exp((gap - b) / tau)), with tau 1.5-1.75, so m = 4.6 means about 90-93%, not
  99%. Rivals that lead by 2-4.6 at the day's last hour are right 98% of the time, but the brake keeps them out.
- By kind:
  - meter moves and child flips are calibrated: m means 97-99%;
  - new lines are over-favoured by about 1.5 (the compromise lines, scored without the wide-node price);
  - added laterals are under-favoured by about 3.5.
- The cheap form of I3 takes the best question ahead at the day's last hour:
  - with every kind, +9 / -47 meters (5 + 1) and +24 / -136 (4 + 1, 6 + 1, 7 + 1);
  - without new lines, +12 / -1 and +27 / -16.

  A single threshold is not enough. A decision rule needs the calibration per kind.

### 8.4 What the data want (HA1)

For every true line of every delivered tree, the census scores what the line is worth to the true tree on the same
data. Write dP for its worth after the wide-node price. A line is *not wanted* if dP <= 0, *weak* if 0 < dP < m, and
*wanted by m* if dP >= m. The census covers 48 trees per kind and 1,080 true lines each. A missing line's distance is
the fewest meters to move to reach the nearest delivered line.

| Trees | Missing | 1 meter away | 2 | 3+ | Not wanted (imitated / price / little signal) | Weak | Wanted by m |
|---|---|---|---|---|---|---|---|
| 5 + 0 (= 5-day starts) | 90 | 36 | 21 | 33 | 10 / 10 / 2 | 35 | 33 |
| 6 + 0 | 42 | 15 | 9 | 18 | 8 / 5 / 2 | 13 | 14 |
| 8 + 0 | 16 | 6 | 1 | 9 | 5 / 1 / 1 | 4 | 5 |
| 5 + 1 end | 11 | 6 | 0 | 5 | 1 / 0 / 0 | 3 | 7 |

- **Missing terminal lines are the data's.** At 6 + 0, 25 of 744 are missing: 13 are not wanted, 11 are weak and 1
  is wanted by m. Half of their signal can be imitated by other lines, against 39% for the held ones.
- **Missing middle lines are imitated.** At 6 + 0, 6 of 276 are missing, and 73% of their signal is imitable, against
  56% for the held ones. A middle line sits between its children and its parent, and they take its signal over.
- **Missing cabinet lines are all wanted**, by 17-51 H units at 6 + 0. They are *less* imitable than the held ones (23%
  against 41%), so collinearity is not the cause. At 6 + 0, 5 of the 11 are near misses: the tree holds the line with
  one meter misplaced, a single home between two similar lines (section 3.7). The other 6 are line errors 3-6 meters
  away: the M2p_1 s81 compromise, M1_0's 37-meter line on s81 and s82, M2p_0 s83's 31 and A2p_1 s83's 22.
- **The wide-node price** costs some true lines: 10 at the 5-day starts and 5 at 6 + 0 have dH > 0 but dP <= 0. This
  fits CF4: new lines want a correction of about 1.5 H, while the extended-BIC price is 4-9 H at 13-25 children.
- **One probing day turns the data's lines into wanted ones.** The not-wanted and weak lines fall from 28 (6 + 0) to 4
  (5 + 1 end). What remains is mostly cabinet near misses: 6 of the 11 missing lines are 1 meter away.

### 8.5 The reasons, in meters

Section 4's audit classes, read with the census:

- **Passive 6 + 0 on seeds 81-83:** 71 meters lost: none to the search, 15 to the margin and 56 to the data. This is
  the branch audit's local test (one move or one joint move per missing line). The global test of 8.7 agrees in H
  (3 meters on one tree), but with the wide-node price it finds 22 meters on 5 trees.
  - The data's share is the terminal and middle lines that are not wanted or weak, plus the meters on the boundary
    of two similar lines.
  - No search can recover them. Only more evidence can: more days, or orders that move those flows.
- **Passive 8 + 0:** 28 of the 45 lost meters are the trap on one case (M2p_1 s81). This is a search failure that
  needs a two-line move, and the two-line solve does not find the pair at 20 children (8.2).
- **5 + 1 day ends:** 18 meters lost, 3 to the margin and 15 to the data. The margin's share is what the brake keeps
  out: rivals ahead by 2-4.6 at the last hour are right 98% of the time (8.3).
- **Unproved wide solves** are frequent but did not move a tree between runs (8.1).
- **On E7 (reporting only):** 51 of 103 passive 6 + 0 meters are search failures on 4 trees, all at wide roots. The
  passive comparator is where the search is weak.

So the strategy falls short for three reasons, in this order of meters:

1. **The data**: weak or imitable lines, and single homes between similar lines. This is fixed by evidence, which is
   what probing buys.
2. **The two-line move at wide roots.** The solver does not find the pair, and it hits the passive trees; SP's split
   start is the one fix seen to work.
3. **The margin used as a brake.** It costs a few meters at day ends. A calibrated, per-kind decision is the fix, and
   its cheap form is not yet clean.

### 8.6 What the missing lines share, and where a search should look (HA1b)

The user (2026-12-08): "We may identify what features do the true but missing lines have, and adjust our search skills
to lay emphasis on them". `diagnostics/missing_features.py` reads the census over the passive trees (5 + 0, 6 + 0 and
8 + 0 of seeds 81-83): 3,240 true lines, 148 missing, 52 of those wanted by m.

**From the truth.** Of the lines the data want by m, these go missing most often:

| Feature | Missing | Against |
|---|---|---|
| Cabinet line | 18.1% (32 of 177) | 0.6% terminal, 0.9% middle |
| 10-29 meters | 44% (15 of 34) | 0.5-0.8% for 3-5 meters |
| Hangs from the root | 3.9% | 0.5-0.6% deeper |
| True parent with 10+ children | 2.4-2.9% | 0.4-0.9% |
| Flow correlation with the rest of the parent >= 0.6 | 7.6% | 0.6-0.9% below 0.4 |
| Imitable share < 0.3 | 5.2% | 0.4-1.5% |
| Crossed by a delivered line | 22 of the 52 | - |

This is the trap of 3.2 seen from the data: large, distinct (not collinear) lines at the root whose flows move with
their siblings', merged by a compromise.

**From the search's own tree.** A search cannot see the truth, but it can see where its own tree is unsure. Of 3,140
delivered lines, 48 are false: 22 compromises that cross a true line, 15 near misses and 11 others.

- No line of 2-3 meters is false (0 of 1,604).
- **A large line at the root (10+ meters, depth 0) is false 22% of the time.** There are 141 such lines, about one
  per tree. They hold 31 of the 48 false lines, and 16 of the 22 compromises.
- Lines with 10+ children of their own are false 16.7% of the time.
- After a probing day (5 + 1 ends): 7 false of 1,076, and no compromise is left.

**Near misses.** `diagnostics/near_miss_check.py` takes each missing true line T that a delivered line L misses by
one meter. On the data the tree was found on, it scores the one step to the truth: gap = H(after the step) - H(as
delivered). Its `--cables` mode reads what separates T from L in the true network: T's own cable, against the
resistance on the meter's whole path to the source.

| Passive trees | Rows | Gap < 0 | 0 to m | m or more | Median gap | What separates T from L |
|---|---|---|---|---|---|---|
| Meter misplaced at a cabinet | 15 | 0 | 15 | 0 | 1.8 | the cabinet's own cable: 0.0025 ohm, 3-7% of the meter's path |
| Meter misplaced at a lateral | 14 | 2 | 11 | 1 | 0.4 | a lateral cable of 0.03-0.05 ohm |
| Missing nested lateral (the step adds T) | 27 testable of 31 | 16, all above -m | 8 | 3 | -0.5 | a lateral cable of 0.03-0.05 ohm |

- **The cabinet meters cannot be placed from these data.** The same few meters recur over trees and seeds (28 of
  A2p_0 and M2p_0 s83, 27 of M1_1, 70 of M2p_0 and A2p_0 s81, 53 of M2s_0, 61 of A2p_1 s81). Their two homes differ
  only by the cabinet's own cable, about 20-30 m of 240 mm² cable. All 15 rows lie within m, and the data lean the
  wrong way by 0.1-4.2 H. A search change cannot fix them; only evidence that moves the flows on that cable can.
- **The missing nested laterals are the margin's.** The 16 steps that lower H do so by 0.1-4.6, all below m, so the
  decided step keeps the line out. This fits CF4: added laterals are under-favoured by about 3.5 H (8.3).
- **Each near miss costs at most one meter.** The step gains one MAST meter in 16 of the 29 misplaced meters and 24 of
  the 27 nested lines; the others are the same error seen from two lines.
- At the day ends, 4 cabinet meters (gaps -3.4 to 0.3) and 2 nested laterals remain. They are inside the brake: a
  rival must lead by m.

**Where the emphasis should go.** These are candidates for a new version, for the user to decide; nothing is adopted.

1. **Every large root line gets the exact two-line exchange.** That is SP's move: take the line out and solve the
   best one or two lines among its parent's children, with the split as the start. The result is kept when it lowers
   H by the margin. The cost is about one exchange per tree, and SP's evidence is M2p_1 s81 8 + 0 going from 46 to 69
   meters; over all 192 development trees it changes 3, all better, none worse (8.7). This is the move 8.2 found missing.
2. **Solver time by width, not uniform.** The root and the nodes with 20+ children get proof-level time, with a work
   limit for determinism. XC proved 20-26-child roots in 8-34 min. Small nodes already prove in seconds. *Qualified by
   CF1b:* even an hour leaves 5 of the 15 solves with 20+ children unproved (all on M2p), and on M2p s83 the trees move both ways
   (7 to 2 and 4 to 8 meters lost). Determinism (a work limit) is worth having for reproducibility; more time alone is
   not an accuracy fix.
3. Not recommended: a lower price for the cabinet lines (section 6). Some true cabinet lines do lose to the wide-node
   price, but a lower price changes the estimator for every line.

Section 8.7 bounds what these could win.

### 8.7 How much a better search could win, and where

The user (2026-12-08): "Continuously think and reflect on the testing data". This section re-reads the development
runs: seeds 81-83, 16 cases each, so 48 trees and 2,988 meters per tree kind. E7's test seeds are not used.
`diagnostics/loss_bounds.py` makes every table here. Lost meters are n - MAST against the truth.

**The ceiling of any search.** Run the method's decided step on the truth itself. What survives is what a perfect
search under the same rules would deliver: call its loss the *floor*. The floor is not zero, because the decided step
drops true lines the data do not support by m.

| Trees | Lost | Floor | A perfect search wins at most | MAST: delivered, ceiling |
|---|---|---|---|---|
| 5 + 0 | 171 | 89 | 82 | 94.3%, 97.0% |
| 6 + 0 | 71 | 41 | 30 | 97.6%, 98.6% |
| 8 + 0 | 45 | 17 | 28 | 98.5%, 99.4% |
| 5 + 1 end | 18 | 4 | 14 | 99.4%, 99.9% |

So 52% of the passive loss at 5 + 0, 58% at 6 + 0 and 38% at 8 + 0 is not the search's. The truth itself loses it
at the decided step, and only evidence or another decision rule moves it.

**Which trees the search fails.** Compare each imperfect delivered tree with the decided truth on the method's own
score. The method has two: the node MIQP and the prune price wide nodes (P = H + the wide-node price), while the
decided step scores H. A tree is a *search failure* if the decided truth scores better by m, a *tie* if the two are
within m, and *the data's* if the delivered tree scores better by m.

| Trees | Search failures: H (P) | Ties within m: H (P) | The data's: H (P) |
|---|---|---|---|
| 5 + 0 | 65 meters in 8 trees (66 in 9) | 91 in 25 (82 in 23) | 15 in 2 (23 in 3) |
| 6 + 0 | 3 in 1 (22 in 5) | 68 in 23 (43 in 17) | 0 (6 in 2) |
| 8 + 0 | 30 in 2 (30 in 2) | 15 in 10 (14 in 9) | 0 (1 in 1) |
| 5 + 1 end | 0 (3 in 1) | 18 in 8 (12 in 6) | 0 (3 in 1) |

- **In H the search fails on 11 trees, and two cases hold 71 of their 98 meters:** M2p_1 s81 (26 at 5 + 0, 28 at 8 +
  0) and A2p_1 s82 (17 at 5 + 0). The other 27 meters are on 8 trees; 18 of them are on M0, whose root has 16
  children and no cabinet.
- **The two scores disagree on 6 trees.** These tie the truth in H (dH -2.7 to +4.1) but lose to it by 6-18 in P,
  because they pay 4-18 H more wide-node price. The search ends on trees that its own objective P would reject; the
  decided step, which judges in H, does not see the difference. This is the 19-meter difference at 6 + 0.
- **Most lost meters are ties:** 91, 68, 15 and 18 meters in H. There the data hold the delivered tree and the truth
  within the margin of each other.

**A bound per kind of line.** Repair each delivered tree with the truth. These are bounds, not methods:

- *big*: every line of 10+ meters made true, the smaller delivered lines kept where they still fit;
- *small*: every line of 2-9 meters made true;
- *wanted*: the missing lines the data want by m (HA1) added, the delivered lines kept where they still fit.

| Trees | Delivered | Big | Small | Wanted | Wanted, 10+ only | Wanted, 2-9 only, where they fit |
|---|---|---|---|---|---|---|
| 5 + 0 | 171 | 106 | 81 | 116 | 127 | 169 |
| 6 + 0 | 71 | 52 | 23 | 67 | 69 | 71 |
| 8 + 0 | 45 | 21 | 27 | 22 | 22 | 45 |
| 5 + 1 end | 18 | 7 | 11 | 18 | 18 | 18 |

- **The big lines are the search's; the small ones are the data's.** Perfect big lines win 65, 19, 24 and 11 meters.
  The wanted small lines that fit win 2 meters in all, so the small lines that cost meters are the weak and unwanted
  ones, which no search can justify. Their losses also fall with days (the small repair wins 90, 48, 18), as
  data-limited losses do; the big ones do not (65, 19, 24).
- **The big-line meters sit in three layouts.** Over the passive trees, 107 of the 108 are on M2p (59), A2p (31) and
  M1 (17). The series-cabinet layouts M2s and A2s2 have as many cabinets (36 each over the trees) and lose 1. So the
  trap belongs to parallel cabinets (two large siblings at the root, 22 and 31 meters) and to M1's single 37-meter
  cabinet.
- **By the kind of error and its score** (19 passive trees):

  | Big-line error | Trees | Meters | Score |
  |---|---|---|---|
  | A false large line crossing a true one | 7 | 75 | 5 search failures by P (M2p_1 s81 three times, A2p_1 s82, M2p_0 s83) |
  | An 18-meter line (17 once) where the true cabinet has 22, or a 33-34-meter line for M1's 37 | 6 | 25 | ties and the data's (dP -26 to +0.4) |
  | A cabinet near miss (one meter) | 5 | 5 | ties (dP -4.2 to +0.9): the data cannot place the meter (8.6) |
  | The union of two true lines | 1 | 3 | a search failure by P |

  So 71 of the 108 big-line meters are search failures by P, 50 of them on M2p_1 s81 and 15 on A2p_1 s82.

**What an emphasis on the missing lines can win.** This answers 8.6's question in meters.

1. **Large root lines in parallel-cabinet layouts and M1** are the only place where a search change has room: at most
   65, 19, 24 and 11 meters (2.2, 0.6, 0.8 and 0.4 points of MAST), and 71 of the 108 passive meters are on 6 trees.
   SP has been run on the imperfect 6 + 0, 8 + 0 and 5-day trees of seeds 82-83, on the perfect seed-81 trees and on
   the day ends of all three seeds. It fixed A2p_1 s82 5 + 0 (57 to 74 meters) and changed no other tree. As T3b it
   fixed M2p_1 s81 8 + 0 (46 to 69). It cannot fix M2p_0 s83 6 + 0, whose false 37-meter line crosses the true 31, so
   the true pair is not a split of it. On the seed-81 search-failure trees it had not been run on (end_strategies.py,
   T3b settings, 2026-12-08):

   | Tree | Root's largest line | Best split (status) | MAST before, after (decided truth) |
   |---|---|---|---|
   | M2p_1 s81 5 + 0 | false 51, 23 children | 24 + 27, dH -13.3 (time limit) | 48, 69 (71); the passes keep false 24 and 28 |
   | M2p_1 s81 8 + 0 | false 51, 25 children | 30 + 22, dH -28.3 (time limit) | 46, 69 (69): the decided truth, as T3b |
   | M2p_1 s81 6 + 0 | false 35, 18 children | 30 + 22, dH +2.7 (proved) | 67, 67 (71): the split does not lower H |
   | M1_0 s81 6 + 0 | false 40, 16 children | 40 + 9, dH +6.2 (proved) | 48, 48 (51) |

   So SP wins 61 of the 71 search-failure meters on large lines: A2p_1 s82 5 + 0 (+17), M2p_1 s81 5 + 0 (+21) and 8 +
   0 (+23). The three trees it leaves are a near tie in H (M2p_1 s81 6 + 0: the truth is better by 4.1 in H, 8.0 in
   P), M1_0's 40-meter union, and M2p_0 s83's crossing 37. Had SP been in the method, 5 + 0 would lose 133 meters
   instead of 171 (MAST 95.5%) and 8 + 0 22 instead of 45 (99.3%); 6 + 0 and the day ends would not change.
   **Over all 192 development trees** (the 76 that no earlier SP run covered, most of them perfect, were run too),
   SP changes 3 trees, all for the better (+61 meters), and makes none worse.
   M2p_0 s83 6 + 0, which SP cannot reach, gets 2 meters lost instead of 7 with an hour per solve (XC, CF1b, 8.1).
   But the same setting takes M2p_1 s83 from 4 to 8, so more time is not a clean fix; SP is.
2. **Laterals cannot be won by search.** The wanted ones that fit give 2 meters. The rest need evidence (more days,
   probing) or a calibrated decision per kind (CF4: added laterals are under-favoured by about 3.5 H).
3. **Cabinet-boundary meters cannot be placed by any method** on these data (8.6).

**Caveats.**

- Two cases hold two-thirds of the search failures, so a mean over 16 cases per seed is fragile. One tree moves its
  seed's MAST by up to 2.8 points (M2p_1 s81 8 + 0: 28 of 996 meters). Results should be reported per layout as well.
- The floor depends on the decided step and on m. It is the ceiling of this method's rules, not of every method.
- The repairs keep the delivered lines where they fit, and another order gives other numbers. Put the 2-9-meter lines
  in first and the delivered ones after, and 5 + 0 loses 246 meters instead of 171, because a true lateral that a
  false large line crosses pushes that line out. So the bounds are for these repairs.
- These are development seeds only, and nothing here changes the method.

**So, reflecting on the development data:**

1. At 5 + 0 and 6 + 0 the passive trees lose meters mostly where the data cannot decide: the floor and the ties within
   m. At 8 + 0 the search failures are the larger part (30 of 45 meters), but 28 of them are one tree (M2p_1 s81).
2. The search fails on a few wide-root trees, and two cases carry most of it. Fixing it is worth up to about 2 points
   at 5 + 0 and under 1 point from 6 + 0 on. SP already wins 61 of the 71 large-line meters: 1.3 points at 5 + 0 and
   0.8 at 8 + 0, nothing at 6 + 0.
3. Series cabinets are found; parallel cabinets and M1's single large cabinet are not. A new version should be tried
   on those layouts first (development seeds) and reported per layout.
4. The method searches and prunes in P but decides in H. On 6 trees the two disagree: a tie in H, a loss of 6-18 in P. A version that
   decides in the score it searches in would remove the inconsistency. Whether that helps MAST is untested; it is a
   candidate, not adopted.

## References

- Bertsimas, D., Van Parys, B. (2020). Sparse high-dimensional regression: exact scalable algorithms and phase
  transitions. Annals of Statistics 48(1).
- Chaloner, K., Verdinelli, I. (1995). Bayesian experimental design: a review. Statistical Science 10(3).
- Chen, J., Chen, Z. (2008). Extended Bayesian information criteria for model selection with large model spaces.
  Biometrika 95(3).
- Day, W. H. E. (1987). Computational complexity of inferring phylogenies from dissimilarity matrices. Bulletin of
  Mathematical Biology 49(4).
- Frangioni, A., Gentile, C. (2006). Perspective cuts for a class of convex 0-1 mixed integer programs. Mathematical
  Programming 106.
- Holder, M. T., Sukumaran, J., Lewis, P. O. (2008). A justification for reporting the majority-rule consensus tree in
  Bayesian phylogenetics. Systematic Biology 57(5).
- Kass, R. E., Raftery, A. E. (1995). Bayes factors. Journal of the American Statistical Association 90.
- Křivánek, M., Morávek, J. (1986). NP-hard problems in hierarchical-tree clustering. Acta Informatica 23.
- Mladenović, N., Hansen, P. (1997). Variable neighborhood search. Computers and Operations Research 24(11).
- Natarajan, B. K. (1995). Sparse approximate solutions to linear systems. SIAM Journal on Computing 24(2).
- Schwarz, G. (1978). Estimating the dimension of a model. Annals of Statistics 6(2).
- Wald, A. (1945). Sequential tests of statistical hypotheses. Annals of Mathematical Statistics 16(2).

## Appendix A. Derivations

**A1. Compatible means a union of children.** Let $C$ be compatible with tree $T$ and let $v$ be the smallest line of
$T$ (or the root) that contains $C$. Each child $u$ of $v$ is inside $C$, disjoint from it, or contains it; the last
is impossible because $v$ is the smallest. Every leaf of $C$ lies in some child, so $C$ is the union of the children
inside it. Conversely, a union of children of one node crosses no line of $T$.

**A2. The union is the best single line.** Take cabinets A and B with $a$ meters each, true drops $r P_A$ on A's
meters and $r P_B$ on B's, $\|P_A\| = \|P_B\| = 1$, $\langle P_A, P_B\rangle = \rho$, and ignore the whitening. One
column per line. The explained energy of A alone is $a r^2$; of A and B, $2 a r^2$. The union's column is
$S = P_A + P_B$ on all $2a$ meters, with $\langle P_A, S\rangle = 1+\rho$ and $\|S\|^2 = 2(1+\rho)$, so its explained
energy is $(2 a r (1+\rho))^2 / (2a \cdot 2(1+\rho)) = (1+\rho)\,a r^2$. In H units (half the energy, minus $\kappa$
per line) with $E = a r^2$: the union beats either cabinet by $\tfrac12\rho E$ and loses to the pair by
$\tfrac12(1-\rho)E - \kappa$. With $k$ such cabinets the union's energy is $(1+(k-1)\rho)E$: its lead over one cabinet
is $\tfrac12(k-1)\rho E$, and the full split beats it when $\tfrac12(1-\rho)E > \kappa$ per extra line. $E$ grows with
the number of hours, so the reward and the lead grow together.

**A3. Whitening makes disjoint lines complementary.** For disjoint A, B with $|A| = a$, $|B| = b$:
$\sum_i w_{A,i} w_{B,i} = -\gamma\frac{ab}{n}(1 - \gamma\frac{a}{n}) - \gamma\frac{ab}{n}(1 - \gamma\frac{b}{n})
+ (n-a-b)\gamma^2\frac{ab}{n^2} = -\gamma(2-\gamma)\frac{ab}{n}$. The columns' inner product is this times
$4\langle P_A, P_B\rangle$, negative for positively correlated flows. For two unit columns with inner product $-c$
($0 < c < 1$) and $y$ their sum, each alone explains $(1-c)^2$ and both explain $2 - 2c$, which exceeds the sum of the
two by $2c(1-c) > 0$.

**A4. The whitening weight of a line.** $\sum_i w_{C,i}^2 = |C|(1 - \gamma|C|/n)^2 + (n - |C|)(\gamma|C|/n)^2
= |C|\,(1 - (2\gamma - \gamma^2)|C|/n)$. It is largest near $|C| \approx n/2$ and falls toward the root.

**A5. Time to decide.** If each hour adds on average $D$ to the log-likelihood ratio between two trees, the gap moves
by $D$ per hour, and reaching m from a gap $g$ takes about $(g + m)/D$ hours (Wald's approximation).

**A6. The line evidence of I3.** Let $w_T > 0$ be weights over a set $\mathcal T$ of trees (all trees, or the trees
found) and $p(C) = \sum_{T \ni C} w_T / \sum_T w_T$.
- *The majority lines form a tree.* If $C$ and $D$ cross, no tree holds both, so $p(C) + p(D) \le 1$ and they cannot
  both exceed $\tfrac12$. Pairwise non-crossing lines are a laminar family.
- *The majority tree minimizes the expected wrong plus missing lines.* For an output $\hat T$ the expected count is
  $\sum_{C \in \hat T}(1 - p(C)) + \sum_{C \notin \hat T} p(C) = \sum_C p(C) + \sum_{C \in \hat T}(1 - 2p(C))$, smallest
  when $\hat T$ holds exactly the lines with $p(C) > \tfrac12$, which is allowed because they form a tree. Its value is
  $R = \sum_C \min(p(C), 1 - p(C))$. (With different costs for wrong and missing lines the threshold moves away from
  $\tfrac12$ and the lines need not form a tree any more.)
- *In the max version the positive lines are the best tree's lines.* Let $T^\ast$ be the unique best tree of
  $\mathcal T$. For $C \in T^\ast$: $\min_{T \ni C} H = H(T^\ast) < \min_{T \not\ni C} H$, so $\ell_{\max}(C) > 0$. For
  $C \notin T^\ast$: $\min_{T \not\ni C} H = H(T^\ast) < \min_{T \ni C} H$, so $\ell_{\max}(C) < 0$.
- *Decided.* $p \ge 0.99 \iff \ell \ge \ln 99 \approx 4.6$; with the max version and $\tau = 1$ this is the flip test
  with margin m.

## Appendix B. The measurement

`diagnostics/trap_check.py` (development seed 81, M2p_1, the case as `make_main` builds it). H gains over the truth
without the cabinets A (22 meters) and B (31), every price included:

| Days | κ | C = A ∪ B | A | B | A + B (truth) | C + A | C + A + B | Pair minus the two | Flow correlation P, Q |
|---|---|---|---|---|---|---|---|---|---|
| 6 | 7.31 | 16.4 | 9.4 | 17.6 | 41.6 | 15.9 | 34.3 | +14.6 | 0.60, 0.53 |
| 8 | 7.60 | 24.4 | 17.6 | 17.3 | 52.7 | 27.8 | 45.1 | +17.7 | 0.60, 0.52 |

At 8 days: the union is the best single line (by 6.8); the pair beats it by 28.3 (the delivered tree's audit: 28.9 with
its crossing 51-meter compromise); the nested path union, union + A, union + A + B, A + B gains at every step (+3.4,
+17.3, +7.6), which is why the trap needs the crossing of 3.2 (c). At 6 days the 31 alone leads the union by 1.2 and
the path's first step loses 0.5. Whitening weight by line size (γ = 0.886): 22 meters 15.5, 31 18.2, 53 15.5, 70 4.6.
