# False hourly leaders and the missing evidence of eq. 13 (2026-12-04)

The user asked: check the two faults of the probing day, and whether probing can solve them.
1. The hourly leader holds a false line in 5 of 16 days.
2. The realised gap changes are about 0 against eq. 13's prediction (pooled ratio -0.02).

Data: the 32 logged days of seed 81 at 7 + 1, PHI on: `e4_x7P.jsonl` (KAPPA_HALF) and `e4_x7.jsonl` (p0 = p_R).
Both logs hold the build's `toward` (each question's MAST distance to the truth against the build's tree T), so the
truth side of every pair is known. The analysis scripts are in the session scratchpad, not in the repo.

## 1. Short answer

- The two faults have one cause. The day compares trees that differ only by a false extra line: the true tree T
  against T + C. T + C can set the line's r = x = 0 and copy T exactly, so no data can decide such a pair at m.
- So probing cannot solve them. The evidence against a false line is capped at the line's price in H. On the nine
  p_s = 1 feeders the price is 2.64-2.82, below m = 4.6. No number of orders and no better order changes the cap.
  Below the cap, the evidence against a false line also arrives at only a small part of eq. 13's rate (-0.8 against
  35 predicted; section 5: the new hours carry it, not the refit).
- Eq. 13 is right wherever a real error is in the pair. With the true tree as the leader and a question with a real
  error, the realised/predicted ratio is 0.94-1.01. With the true tree as the question, it is -0.84 (the right sign).
- The faults are in the day's decision rule, not in the orders. The day's end already applies the fix: the decided
  step keeps a line only if it gains m. Every end tree of the 32 days holds no false line. The hourly leader does not
  use that rule. A proposal to test (not adopted) is in section 6.

## 2. Fault 1: why a false line leads

The score charges each line a price: H = RSS/2 + price x lines, with price = (p_s ln N - 2 lambda)/2
(`ptid/method/model.py`).

| feeders | p_s | price per line (H) | days with a false hourly leader |
| --- | ---: | ---: | ---: |
| A1_0, A1_1, N0_0, N0_1, M2s_0, A2s2_0, A2s2_1, A2p_0, A2p_1 | 1 | 2.64-2.82 | 5 of 9 |
| M1_0, M1_1, M0_0, M0_1, M2s_1, M2p_0, M2p_1 | 2 | 7.25-7.60 | 0 of 7 |

All five false leaders are on p_s = 1 feeders, where a line costs less than m.

The hourly leader is the tree with the lowest H among the questions, with no m rule. The false leaders are all
"new at ..." (`new_lines`) or "add ..." (`additions`) questions, i.e. T plus one line. The node MIQP picks these
lines from thousands of unions, so some false ones pay the price by chance. `node_probe2.decided` says the same
for Algorithm 1, and the decided step was added there for this reason. The day's end applies the decided step, so
the end trees are clean. The hourly leader has no such step.

The five days (`e4_x7P.jsonl`):

| day | start tree | false leader (line size) | hours it led | T's gap below it |
| --- | --- | --- | ---: | --- |
| A1_1 | the truth | new at L17, new at root, add 6 9 (2) | 24 | 0.32-1.29 |
| A1_0 | 51/52 | new at L17, new at root (15) | 21 | 0.05-2.82 |
| N0_1 | the truth | new at root (19), then a second (25) | 23 | 2.88-4.20, then >= m at hour 9 |
| M2s_0 | not the truth | new at root, new at L23 (5) | 19 | 0.97-2.23 |
| A2s2_1 | the truth | new at L23 (13) | 21 | 0.27-2.41 |

The false line usually beats T by less than m (all of A1_1, A1_0, M2s_0, A2s2_1). The exception is N0_1. There the
19-meter line beat the truth by m at hour 9, on passive hours alone (hours 3-8 had no orders; T's gap rose 3.2 to
4.6, eight times the passive prediction), and the day rebuilt its questions from the false tree. That line is not a
chance fit: it absorbs a misfit that the meters share, as `extra_line_check.py` found for M2s_0's line above the
outer cabinet (CASE_STUDIES.md). The day's end still removed it (end tree 55/55).

## 3. The cap: why probing cannot settle a false line

Let R = L + C, with C a line that L does not have. The fit allows 0 <= r_C, x_C <= 2, so R can copy L, and
RSS_R <= RSS_L. Therefore:

    H_R - H_L = price - (RSS_L - RSS_R)/2 <= price.

L can lead R by at most the price, whatever the data. Checked on every hour where the leader L is T and a question
is L plus one line:

| feeders | price | hours | largest gap | hours with gap >= m |
| --- | ---: | ---: | ---: | ---: |
| p_s = 1 (A1_0, N0_0, N0_1, M2s_0, A2s2_0, A2p_0, A2p_1) | 2.64-2.82 | 6,867 | equal to the price | 0 |
| p_s = 2 (M1_0, M1_1, M0_0, M0_1, M2s_1, M2p_0, M2p_1) | 7.25-7.60 | 896 | 4.74-6.24 | 546 |

On p_s = 1 feeders this has three consequences:
1. Under a right leader T, a question T + C can never be answered by m. The day keeps ordering on it.
2. Under a false leader T + C, T can never be decided against it by evidence. Orders can at most bring T back as the
   leader, by less than the price.
3. Evidence that does not arrive is the only sign of a false line. The day reads it only through kappa_R, slowly
   (A2s2_1: kappa_R for T fell from 1.0 to 0.6 over 20 hours).

## 4. Fault 2: where the predicted evidence goes

The pooled ratio of -0.02 mixes pairs where evidence can come with pairs where it cannot. Builds whose T is the
truth (14 of the 32 days): "T", "add ..." and "new ..." hold the truth (they can copy it); meter moves, flips,
"none" and load places have a real error.

| leader | question | question-hours | realised | predicted | ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| the truth (T) | real error | 336 | +45.4 | 47.0 | **0.97** |
| the truth (T) | truth + a false line | 6,052 | +35.7 | 75.4 | 0.47 (capped, section 3) |
| truth + a false line | real error | 294 | +12.5 | 74.1 | 0.17 |
| truth + a false line | holds the truth (T or T + another line) | 9,506 | -41.5 | 2,151.5 | **-0.02** |
| real error | holds the truth | 118 | -7.6 | 1.7 | (few) |

Over all builds, with one tree of the pair exactly the truth (MAST distance 0):

| pair | true tree is | question-hours | ratio |
| --- | --- | ---: | ---: |
| not nested | the leader | 390 | 1.01 (ordered 0.94) |
| not nested | the question | 158 | -0.84 |
| nested (one tree = the other + a line) | the leader | 6,052 | 0.47 |
| nested | the question | 186 | -0.02 |

- 80% of all predicted evidence (2,152 of 2,701) went to pairs where both trees hold the truth. Their realised
  change was -0.02 of the prediction. Two kinds of pair are in that row:
  - two different false lines (T + C against T + C'): eq. 13 takes both fitted lines as real and predicts their
    responses apart, but under the truth both are wrong, and the expected change is the difference of their own
    errors, of either sign. Eq. 13 does not apply to such a pair;
  - the false line against the truth (T + C leading, T the question): 186 hours, eq. 13 predicted 35 against the
    line, realised -0.8. At the noise of about sqrt(2e) an hour this is about 4 sd short, so it is not chance:
    the evidence against a false line arrives at a small part of eq. 13's rate (section 5).
- With the truth as the leader against a real error, eq. 13 is calibrated (0.94-1.01). This matches the earlier
  replay (CASE_STUDIES.md: 1.36 with the leader nearer the truth).
- Money: on the p_s = 1 feeders, 3,183 of the 5,502 CNY of the 32 days (58%) was spent in hours whose leader was
  the truth plus a false line.

## 5. One day recomputed: A2s2_1

A2s2_1 (`e4_x7P`) replayed hour by hour from the logged orders: T (the truth) against the leader T + C, where C is
the false 13-meter line "new at L23" (meters 7-9, 30-33, 53, 63-67). Each hour's gap change H_T - H_R is split into
two parts. "Fixed" is the new hour with both fits held at the hour's values (what eq. 13 predicts). "Refit" is what
refitting both trees on all data then changes.

- The replay reproduces the log: the gap and eq. 13's prediction agree in every hour the false line led.
- The orders: every hour, 12.75 kW at five homes, all on C's meters. The orders did target the false line.
- C's fit: x = 0, and r falls from 0.0030 to 0.0018 pu (2.4 to 1.4 mOhm) over the day, its sd from 0.0010 to 0.0007
  (true units; first given in the code's doubled units, section 11). The line stays
  about 3 sd from 0, so the passive data do see it, and the orders only partly move it.
- The refit changes H_T and H_R by the same amount each hour (0.2-2.7, equal and opposite in the two columns). So the
  refit absorbs nothing. The whole realised change is the new hour at fixed fits.
- Hours 2-22 under the false leader (hour 9 had another leader): eq. 13 predicted 7.8 against the line if T is right.
  The realised change was -1.4 (0.18 of it). Hourly changes swing by 0.3-0.8, as the noise of about sqrt(2e)
  says.

So the shortfall is in the new data itself: the hours with orders on C's meters look less unlike C than eq. 13
expects. This day alone is 1.6 sd short; pooled over all such pairs it is about 4 sd short (section 4). The likely
cause (not proven) is that the false line absorbs a real, load-dependent misfit of the linear model, which the
orders' extra load on the same meters also shows. Two observations support this. In N0_1 a false line beat the
truth by m on passive hours alone. And `extra_line_check.py` found the same kind of shared misfit for M2s_0's line
above the outer cabinet (CASE_STUDIES.md). Even at eq. 13's full rate the cap holds: T could lead T + C by at most
the price, 2.78, below m. So the day could not decide the line by evidence either way.

## 6. What probing can and cannot fix

Probing can separate trees with real errors (eq. 13 calibrated). Probing cannot decide a false extra line against
the truth: the evidence is capped by the line's price, below m on p_s = 1 feeders. Orders spent on such pairs are
wasted.

Proposal (to test on seed 81 first; labelled, not adopted):

- **P1, lead by the decided rule.** In the hourly day, score each question tree by H + m per line, the rule of the
  decided step at the day's end. A tree with an extra line then leads only if the line gains m. Expected effects:
  - The sub-m false leaders (A1_1, A1_0, M2s_0, A2s2_1) do not lead; T leads.
  - A question T + C gets the cap price + m (7.2-7.4), above its need (about 5), so it can be answered once C's chance
    gain fades, and the orders move to real errors.
  - N0_1's line, which beat the truth by m, would still lead from hour 9. P1 does not cover a line that absorbs a
    shared misfit; the day's end still removes it.
  - Side effect: a true line of T that has not yet gained m also leaves the leader (as the decided step drops it at
    the day's end). The question T then holds that line, and orders can decide it.
  - First-order check on the logs (the same data and orders; the real day's orders would change). Builds whose T is
    the truth, the leader P1 would pick each hour:

    | logged leader | hours | P1 picks the truth | truth + line | truth - line | another error |
    | --- | ---: | ---: | ---: | ---: | ---: |
    | the truth | 248 | 248 | 0 | 0 | 0 |
    | truth + a false line | 228 | 218 | 0 | 4 | 6 |
    | another error | 4 | 0 | 0 | 3 | 1 |

    The 7 "truth - line" hours are all N0_1's.
- Not proposed: p_s = 2 on these feeders. It would change the registered score.
- **The same price as Algorithm 1 (the user's question, 2026-12-04).** The hourly score already uses Algorithm 1's
  base price, (p_s ln N - 2 lambda)/2 per line. Algorithm 1 adds two rules on top, and the hourly leader uses
  neither:
  - the wide-node price, 0.5 ln(2^c - c - 2), for a line found at a node with more than K = 9 children (charged
    while the line is searched);
  - the decided step, which reports a line only if removing it raises H by at least m.

  So a line that Algorithm 1 reports gains at least m, and at least max(m, wide-node price) when it was found at a
  wide node. Probing's `new_lines` pays no wide-node price. At the false leaders' nodes (start trees):

  | day | node | children | wide-node price |
  | --- | --- | ---: | ---: |
  | A1_1, A1_0 | L17 / L16 | 12 | 4.16 |
  | N0_1 | root | 16 | 5.55 |
  | A2s2_1 | L23 | 10 | 3.46 |
  | A1_1, A1_0, M2s_0 | root, L23 | 5-6 | 0 (c <= 9) |

  Aligned version of P1: a question that adds a line to another question leads over it only if the line gains
  max(m, wide-node price). This likely also covers N0_1, whose line gained just over m (5.55 needed); the rest are
  covered by m alone.

Test: the 16 days of seed 81 at 7 + 1 (PHI + KAPPA_HALF), P1 on against off. Compare case by case, MAST accuracy
first, 7 + 1 against 8 + 0, and the aims (false-leader hours, the CNY under false leaders, the calibration split).

## 7. Why the questions stay open, and why kappa does not cut the orders (the user, 2026-12-04)

The user: p_s stays (changing it would need many retests). The day's end (Algorithm 1) rejects these lines anyway.
The real questions are: why the day keeps these questions all day, why probing makes no difference to them, and
why a falling kappa does not reduce the effort put into them. Same 32 days.

### Why the questions stay open

A question enters a build if it scores within m of T (`questions`, `within=M`). Adding a line raises H by at most
the price, so on p_s = 1 feeders (price 2.64-2.82 < m) every candidate addition enters, even one whose line fits
nothing. On p_s = 2 feeders (price 7.3-7.6 > m) an addition enters only if its line explains a fit gain of at
least price - m (about 2.7).

| feeders | days | questions per build at hour 0 | of them "add" / "new" | days without a rebuild: open at hour 0 | still open at hour 23 |
| --- | ---: | ---: | ---: | ---: | ---: |
| p_s = 1 | 18 | 65.5 | 61.4 | 813 | 678 (83%) |
| p_s = 2 | 14 | 10.0 | 4.6 | 60 | 19 (32%) |

When T is the truth, these added-line questions all hold the truth, and section 3's cap applies: none of them can
reach its need. Under a false leader T + C the questions are not rebuilt either, because the leader is within m of
T (STEADY), so the same questions stay all day.

### Why probing makes no difference

- 94% of the orders' value (eq. 15, sum of w_R kappa_R e_R) on p_s = 1 days went to "add" / "new" questions
  (p_s = 2: 47%).
- These questions differ from the leader only by lines that do not exist. An order can only show that such a line
  has no effect, and a tree with the line can always match that with r = x = 0. The evidence is capped by the price,
  and in practice arrived at 0.18 (A2s2_1) to -0.02 (pooled) of eq. 13's prediction.
- So the money goes to questions that no order can answer. The order rule is not the failure; the question set is.

### Why a falling kappa does not cut the effort

1. kappa learns too slowly for one question in one day. With no evidence arriving at all (S = 0), `kappa_of` gives:

   | E (predicted evidence so far) | 0.5 | 1 | 2 | 4 | 8 | 16 | 32 |
   | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
   | kappa | 0.93 | 0.87 | 0.75 | 0.60 | 0.44 | 0.31 | 0.22 |

   An hour's gap change has noise sd about sqrt(2 e), larger than e itself, so the day cannot tell "arrives" from
   "does not" until E is about 8 or more, and the prior N(1, 1) holds kappa near 1 until then. A question's e is
   0.01-0.9 an hour, so most kappas end the day between 0.6 and 1. A2s2_1's T: E = 4.1, S = -0.5, kappa 0.60.
2. The sums restart at every leader change. A1_1's leader changed at hours 10, 15, 19 and 22, and its mean kappa
   stayed 0.92-1.00 all day.
3. The floor KAPPA_MIN = 0.25 still pays. At 20,000 CNY per resolved question (psi = 4,348 CNY per H), A2s2_1's
   hourly order is worth 54-408 CNY at its cost of 15.3 CNY. With every kappa at the floor 0.25 it is still worth
   26-133 CNY in hours 2-22, and at the measured 0.18 still 18-100. It would stop only near kappa 0.05-0.1.
4. The value is a sum over about 60 questions that share one untested line. Every question built from T lacks the
   leader's false line C, so an order on C's meters is predicted to inform all of them at once. Each weight is small
   (about 0.005-0.009), but the sum is large. kappa is learned separately in each question, so the shared failure is
   never seen as one fact. Also, as a question's gap shrinks, its p_R and so its weight rise, which offsets kappa's
   fall.

### What would change it (proposals, not adopted; p_s unchanged)

- **Q1, the question filter.** An added line becomes a question only if it explains a fit gain (RSS/2) of at least
  2.7, the threshold that p_s = 2 feeders apply now through "within m". Under noise a one-parameter line passes with
  about 2% chance (chi-square, 1 degree of freedom). A real weak lateral passes: M1_0's 37-39 scored 1.89 worse than
  T in H but had a fit gain of about 5.4, and the orders confirmed it.
- **P1, the leader by the decided rule (section 6).** It removes the false leaders, so the questions are built and
  weighed around T.
- **kappa** (per line instead of per question, no restart at leader changes, a lower floor) would only slow the
  waste; the filter and P1 remove its cause.
- E4b's queued arms on the server show part of this: A2-A (no "add" questions) and A2-K (kappa = 1).

## 8. Is p_s right, and how true added lines differ from false ones (the user, 2026-12-04)

### p_s is measured, not a hyperparameter

Each line has r and x, and the drop is V0^2 - V^2 = 2 sum (r P + x Q). If a home's Q moves with its P (a fixed power
factor), the r and x columns are copies of each other, and the data can identify only r + x tan(phi): one parameter
per line. BIC charges (1/2) ln N per identifiable parameter. `parameters_per_line` counts the meters whose Q moves
apart from P beyond the meter class, and sets p_s = 2 when most do. On the 16 seed-81 feeders (7 passive days):

| feeders | meters with Q apart from P | p_s |
| --- | --- | ---: |
| A1, A2s2, A2p, N0 (8 feeders) | 0 of n | 1 |
| M0, M1, M2p, M2s_1 (7 feeders) | 29-46 of 52-74 (over half) | 2 |
| M2s_0 | 33 of 68 (one short of half) | 1 |

So p_s = 1 is the right BIC price where Q follows P. The one borderline case is M2s_0: half its meters have their own
Q, but its lines are priced as one parameter.

### True against false added lines, 7 passive days

Each true line L is scored as the question "add L" to the truth without L. Every `additions` and `new_lines` candidate
is scored added to the truth, where it is false. "Fit" is the line's fit gain RSS/2 (= gain in H + the price).

| lines | n | fit, 10% / 50% / 90% | fit above 6 |
| --- | ---: | --- | ---: |
| true, p_s = 1 | 205 | 28.7 / 103 / 428 | 203 |
| true, p_s = 2 | 155 | 22.1 / 80 / 410 | 153 |
| false "add", p_s = 1 | 518 | 0.00 / 0.00 / 0.76 | 0 |
| false "add", p_s = 2 | 469 | 0.00 / 0.02 / 0.97 | 0 |
| false "new", p_s = 1 | 21 | 1.0 / 3.1 / 4.4 | 0 |
| false "new", p_s = 2 | 15 | 1.4 / 2.5 / 5.0 | 0 |

- Every false line fits at most 5.55. 356 of the 360 true lines fit 6 or more.
- 72-75% of the false additions are fitted at r = x = 0: the line explains nothing.
- The strongest false lines are "new" lines of 10-62 meters at wide nodes, where the node MIQP picks the best of
  thousands of unions. They are fitted with near-zero impedance.
- The four weak true lines are three sub-laterals of 3 homes (M2s_0 3.4, A1_0 4.2, M1_0 5.8; all three led during
  the probing day in the logs, M1_0's was confirmed) and a 4-home lateral of M2p_1 (1.6).
- Not a usable discriminator: the impedance shape (on p_s = 1 feeders r = 0 or x = 0 for 40-45% of the true lines
  too, since r and x cannot be told apart), and the split between the two halves of the hours (uneven in both
  classes).

### Why we can hardly reject an added line

1. The score cannot say "no" more strongly than the price. Against a nested line, the evidence for "no line" is at
   most the price (BIC's limit for a nested model), 2.6-2.8 on p_s = 1 feeders, below m. So "no at m" is impossible
   there. On p_s = 2 feeders, "no at m" means fit at most price - m, about 2.6, and it is reachable.
2. The false lines that lead are the best of many unions (the node MIQP at wide nodes): fits 3-5.5. On p_s = 2
   feeders the price 7.1-7.5 is above all of them, so none leads. On p_s = 1 feeders the price 2.6 is below half of
   them.

### Adjustment the data support (proposal, not adopted; p_s unchanged; its 2.6 withdrawn in section 9)

Decide an added-line question on the line's own fit, with one rule for both kinds of feeder:
- "yes": the line gains m over the tree without it (fit at least price + m; for a line found at a wide node, price +
  max(m, wide-node price), as Algorithm 1 needs both the search and the decided step to keep it). This is the decided
  step, as in P1.
- "no": the line's fit is 2.6 or less, the level at which p_s = 2 feeders already answer "no". On p_s = 1 feeders this
  is a gap H_R - H_T of at least price - 2.6, about 0, which data can reach.

On the 7 passive days, at the start of the probing day:

| fit > 2.6 (asked) | true | false "add" | false "new" |
| --- | ---: | ---: | ---: |
| p_s = 1 | 205 / 205 | 8 / 518 | 11 / 21 |
| p_s = 2 | 154 / 155 | 6 / 469 | 7 / 15 |

So 991 of the 1,023 false candidates (97%) are answered "no" before any order. The orders then work in the overlap: the
weak true sub-laterals (3.4-5.8), whose fit grows under orders (M1_0's 37-39 was decided), and about 30 false lines
(2.6-5.6), whose fit falls (A2s2_1's false 13-meter line went from 4.7 to 3.3 over 20 hours of orders).

## 9. The numbers on a line's fit: which are needed (the user, 2026-12-04)

The user: lambda = 1.96, p_s, the line price (1/2) p_s ln N - lambda, the wide-node price gamma ln(2^d - d - 2), 1.64
and the proposed 2.6 appear in similar places; reduce them, and clarify whether each is needed.

They all act on one quantity, a line's fit gain (RSS/2): each sets how much fit a line needs before something
happens. On the seed-81 feeders (1/2) ln N = 4.6-4.8:

| a line needs a fit of | p_s = 1 | p_s = 2 | for | made of |
| --- | ---: | ---: | --- | --- |
| at most 2.6 | 2.6 | 2.6 | "no" (section 8's proposal) | borrowed: the p_s = 2 price - m |
| more than the price | 2.7 | 7.3 | lowering H: its tree leads the hour | (1/2) p_s ln N - lambda |
| more than the price + wide-node price | 6.2-8.3 (c = 10-16) | 10.8-12.9 | Algorithm 1's search keeps it at a node of c > K = 9 children | + gamma ln(2^c - c - 2), gamma = 0.5 |
| at least the price + m | 7.3 | 12.0 | decided: Algorithm 1's decided step keeps it | + m = 4.6 |
| at least the price + m + up to Z^2/2 | up to 8.6 | up to 13.3 | probing counts the question answered for the rest of the day | + Z_DAY = 1.64 |
| at most the price - m | never | 2.7 | "no" by m, today | - m |

### Each number

- **p_s**: measured from the data (section 8), not tuned. Needed.
- **(1/2) ln N**: BIC, the score's unit of evidence. Needed.
- **lambda = 1.96**: the registered method's structural prior, ln(1/rho) with rho = 0.141 measured on 84 real LV
  feeders (paper, Proposition "Structural prior"). It belongs to the score, not to probing, and stays. Its side effect
  in probing: without it the p_s = 1 price would be (1/2) ln N = 4.6-4.8, about m. Lambda is what puts the p_s = 1
  price below m, so the cap of section 3 bites.
- **The line price**: not a number of its own, (1/2) p_s ln N - lambda.
- **The wide-node price**: Algorithm 1's (X240: the extended BIC, gamma = 0.5, at nodes of more than K = 9 children,
  during the search). Algorithm 1 needs it. Probing does not: with the decided rule (m), it would matter only where it
  exceeds m, at nodes of 14 or more children (c = 13: 4.50; c = 14: 4.85), on seed 81 only N0_1's root, whose false
  line the day's end removes anyway (end tree 55/55).
- **1.64 (Z_DAY)**: probing only. "Answered" is gap >= m + max(0, 1.64 sqrt(2E) - E), which is exactly "gap >= m and
  pi_R >= 95%" (the same N(E, 2E) that gives pi_R in the weights). In the logged days (`e4_x7P.jsonl`) the questions
  it alone holds open (m <= gap < need) are 12% of the p_s = 1 question-hours and 34% of the p_s = 2 ones, but carry
  0.9% and 0.1% of the orders' value. Not needed: answered = gap >= m, checked every hour; pi_R stays in the weight.
- **2.6**: withdrawn. It borrowed the p_s = 2 "no" level for p_s = 1 feeders, a new number.

### Reduced rule (proposal, not adopted): probing's line decisions use only the score and m

1. **Lead (P1)**: a tree with an extra line leads only if the line gains m (fit >= price + m), Algorithm 1's decided
   step.
2. **Answered**: gap >= m now, checked every hour (no 1.64).
3. **The cap**: when a question R is the leader plus one line and the price is below m, H_R - H_lead can never reach m
   (section 3). Then pi_R = phi_R = 0 exactly, and its weight 2 p_R (phi_R - pi_R) is 0. No number: a property of the
   score. On p_s = 2 feeders (price above m) nothing changes.

Every level is then the price, the price + m or the price - m.

Expected effect, from the logged orders (a first-order check; the real day's orders would change). With P1, T leads
in 218 of the 228 false-leader hours (section 6), so the "add" / "new" questions are T plus one line, and on p_s = 1
feeders rule 3 sets their weight to 0:

| p_s = 1 day | order hours | CNY | hours with no weighted question left | CNY in them | value left |
| --- | ---: | ---: | ---: | ---: | ---: |
| A1_0 | 17 | 163 | 17 | 163 | 0% |
| A1_1 | 23 | 300 | 23 | 300 | 0% |
| A2p_0 | 17 | 265 | 1 | 7 | 2.5% |
| A2p_1 | 12 | 210 | 3 | 22 | 4.0% |
| A2s2_0 | 16 | 193 | 5 | 65 | 0.2% |
| A2s2_1 | 24 | 438 | 11 | 204 | 0.3% |
| M2s_0 | 23 | 300 | 7 | 85 | 2.0% |
| N0_0 | 19 | 382 | 19 | 382 | 0% |
| N0_1 | 14 | 157 | 2 | 14 | 13.8% |
| all nine | 165 | 2,408 | 88 | 1,241 | 1.6% |

- On p_s = 1 feeders the day becomes almost passive: 98% of the orders' value was on questions the score cannot
  decide. 7 + 1 there should come close to 8 + 0 (the comparison to make).
- Cost: a true line missing from the start tree of a p_s = 1 feeder gets no order aimed at it (the weight counts only
  decisions for the leader, and that side is capped). Today the day's end also keeps it only if it gains m, so it then
  rests on passive data and orders aimed elsewhere. The two weak true sub-laterals of p_s = 1 feeders (M2s_0 3.4,
  A1_0 4.2) are of this kind. The confirmed missing lateral (M1_0's 37-39) is on a p_s = 2 feeder, untouched.

Probing's other numbers (not on a line's fit; for a later pass): kappa's prior N(1, 1) on [0, 2], KAPPA_MIN 0.25 and
p0 = 1/2; NEW_LINE_KIDS 5; additions of 2-4 single-meter children with a flexible meter; SAMPLE_HOURS (3, 9, 13, 19,
21); AGG_SHARE 0.25; RB_MAX 0.025 pu (0.05 in the code's earlier doubled units; section 11); the floor 0.1 on delta_R in the weight; the value 20,000 CNY (psi = value / m);
CLIMB 10. With rule 3, kappa no longer has to stop the orders on capped questions; on real-error questions eq. 13 is
calibrated (0.94-1.01, section 4), so kappa's three numbers are the next to test for removal.

Test: seed 81's 16 days at 7 + 1, rules 1-3 against the default, case by case: MAST accuracy first, 7 + 1 against
8 + 0, and the aims (false-leader hours, CNY on questions the score cannot decide).

## 10. What can be dropped, and a minimum impedance for "no" (the user, 2026-12-04)

The user: can we drop some of the coefficients (`probing_coefficients.md`), and how do we deal with "an added line
cannot be rejected as a probing question"? A simple idea: set r_min and x_min.

### What E4b says (all seven arms done, 16 seed-81 days each; `e4b_<arm>.jsonl`)

MAST accuracy at 7 + 1, against 8 + 0 case by case (better / worse / equal), and the day's spend:

| day | M set | A set | CNY a day, A / M feeders |
| --- | --- | --- | --- |
| default (`e4_x7P`) | 100.0% (4 / 0 / 4) | 99.8% (0 / 0 / 8) | 264 / 97 |
| A2-K, kappa_R = 1 | 100.0% (4 / 0 / 4) | 99.8% (0 / 0 / 8) | 296 / 109 |
| A2-A, no "add" questions | 99.6% (3 / 0 / 5) | 99.8% (0 / 0 / 8) | 53 / 62 |
| A2-N, no "new" questions | 99.8% (4 / 0 / 4) | 99.8% (0 / 0 / 8) | 174 / 70 |
| A2-PHI, phi_R = 1 | 99.8% (4 / 0 / 4) | 99.8% (0 / 0 / 8) | 368 / 111 |
| A2-W, equal weights | 100.0% (4 / 0 / 4) | 96.8% (1 / 2 / 5) | 663 / 617 |
| A2-S, not steady | 97.4% (3 / 1 / 4) | 100.0% (1 / 0 / 7) | 199 / 126 |
| A2-E, no end climb | 100.0% (4 / 0 / 4) | 99.8% (0 / 0 / 8) | 264 / 98 |

- **kappa (prior N(1, 1), KAPPA_MIN 0.25, p0 1/2)**: the same end tree in all 16 days without it, for 12% more CNY.
  Its forecast aim holds (Brier score of pi_R 0.045 against 0.157 without kappa); its spending aim does not (CNY on
  questions whose evidence does not arrive: 32% against 33%). Droppable at about 12% of the spend; to retest with
  the fix below, which removes most of those questions.
- **"add" questions**: on the A feeders the same trees for a fifth of the money; on the M feeders they find M1_0's
  lateral (37-39) and one meter of M2p_1 (true laterals added by the end: 5 with, 4 without; false: 0 either way).
  Needed, but almost all their cost on p_s = 1 feeders buys nothing.
- **Z_DAY 1.64**: 0.9% / 0.1% of the orders' value (section 9). Droppable.
- The end climb never acted (A2-E identical); it has no number. Weights and STEADY matter (A2-W: two A cases worse;
  A2-S: M2s_0 66 -> 55).

### Why an added line cannot be rejected, and what r_min changes

T + C can set C's r = x = 0 and copy T, so the evidence for "no line" is capped at the price (section 3). With
r_C >= r_min, x_C >= x_min, T + C can no longer copy T: the pair is not nested, the cap is gone, and "no" can reach m
when the data show that a cable of at least r_min is not there. The question becomes physical: "is there a cable of
at least r_min here?"

Checked on the 7 passive days of the 16 feeders (`rmin_study.py`, session scratchpad): every true line as the
question "add L" to T - L, every false `additions` / `new_lines` candidate added to the truth, refitted with the added
line's r >= r_min, x >= x_min (mOhm, true units; corrected in section 11: the first version labelled each level
with the code's doubled value, twice the impedance; the cases' smallest real line is a root cable of 2.5 + j1.0, the
last row):

| r_min, x_min | true lines answered "no" | false "add" answered "no", p_s = 1 / 2 | false "new" answered "no", p_s = 1 / 2 |
| --- | ---: | ---: | ---: |
| none (today) | 1 of 360 (M2p_1's, p_s = 2) | 0 of 518 / 465 of 469 | 0 of 21 / 8 of 15 |
| 0.5, 0.2 | 1 | 0 / 465 | 0 / 9 |
| 1.0, 0.4 | 1 | 0 / 465 | 2 / 9 |
| 1.25, 0.5 | 1 | 0 / 465 | 3 / 9 |
| 1.25, 0 | 1 | 0 / 465 | 2 / 9 |
| 2.5, 1.0 (root cable) | 1 | 4 / 465 | 7 / 12 |

- **Safe**: no true line is lost at any of these levels. True lines are fitted at 34-57 mOhm (r + x tan(phi),
  10-90%; smallest 2.6), the weak ones too (M2s_0's 3-home sub-lateral 23 mOhm, fit 3.4).
- **Little effect on passive data**: at the root cable (2.5 + j1.0) it answers, on p_s = 1 feeders, 7 of 21 false
  "new" lines (the largest ones) and 4 of the 518 false "add" laterals; on p_s = 2 feeders 12 of 15 "new". A cable
  of 2.5 mOhm under 2-4 homes moves their voltages far below the meter noise. A2s2_1's leading 13-meter false line is
  fitted at 2.3 mOhm with x = 0; the floor lowers its fit only from 4.2 to 4.0, so it stays open.
- **Under orders** (rough: an hour's order spread over C's meters within the participants' room and the hour's cap,
  sigma of Y 0.00103 pu; the whitening and the parameters' covariance left out), evidence per hour against a line
  held at 2.5 + j1.0 mOhm:

  | line size (meters) | 2 | 3 | 4 | 13 | 40 |
  | --- | ---: | ---: | ---: | ---: | ---: |
  | A2s2_1 | 0.01 | 0.04 | 0.09 | 1.3 | 4.1 |
  | A1_1 | 0.007 | 0.02 | 0.06 | 0.5 | 1.7 |
  | M1_0 | 0.03 | 0.10 | 0.19 | 0.6 | 1.9 |

  So a large false line (13 or more meters, the kind that leads) can be answered "no" within hours of orders once its
  fit reaches the floor; a false lateral of 2-4 homes cannot be answered within a day. The weights see this without a
  rule: with the floor, eq. 13 predicts that little evidence for such a lateral, its phi_R stays near pi_R, and the
  orders go elsewhere. The day's end leaves it out unless it was decided, as now.
- x_min adds little (1.25 / 0.5 against 1.25 / 0: 3 against 2 lines), and on p_s = 1 feeders r and x cannot be told
  apart anyway: one number, r_min, is enough.

### Proposal (not adopted; to test)

(2026-12-04, later: the user decided not to apply r_min in probing; the test sets p_s = 2 on every feeder instead, section 12.)

Probing's line decisions with the score, m and one physical number:
1. **P1**: a tree with an extra line leads only if the line gains m (Algorithm 1's decided step).
2. **r_min**: in probing's fits every line has r >= r_min, the smallest cable impedance a real line can have (2.5 mOhm
   in these cases, the root cables). An added-line question can then be answered "no"; no cap rule is needed.
3. **Answered**: gap >= m, checked every hour (no Z_DAY).
4. Then test kappa off with it (A2-K: no tree changed, 12% more spend).

Gone: Z_DAY, section 8's 2.6, section 9's cap rule, and (if 4 holds) kappa's prior, floor and p0. Added: r_min.
Algorithm 1's score is unchanged (r_min in probing only), so the day's end still runs the registered score.
Risk: r_min must stay below every real line; a real feeder can have shorter sections (10 m of 150 mm2 copper is about
1.2 mOhm), and at 1 mOhm the evidence is a sixth of that at 2.5.

Test: seed 81's 16 days at 7 + 1, rules 1-3 against the default (and with 4), case by case: MAST accuracy first, 7 + 1
against 8 + 0, and the aims (false-leader hours, CNY on questions that stay open, "no" answers on false lines).

## 11. LinDistFlow on V or on V^2, and the units of r and x (the user, 2026-12-04)

The user: we use LinDistFlow on V^2; should we use it on V instead? It has more systematic error but halves the random
noise. And the code's r_C, x_C are twice the per-unit impedances: give them their own meaning, and write the factor as
2 P R + 2 Q X.

### V or V^2: keep V^2

The same readings fed to the model both ways on the 16 seed-81 feeders, 7 passive days (`vform_check.py`, session
scratchpad). The V form uses Y' = 2 V0 (V0 - V), so V0 - V = sum (r P + x Q) / V0 is in the same units as
Y = V0^2 - V^2 = 2 sum (r P + x Q), and Y' = Y + (V0 - V)^2.

| feeder | p_s | largest drop | (V0 - V)^2 / noise sd, largest | noise sd, V^2 / V | truth's misfit, V^2 / V | true lines' evidence, V^2 / V | weakest true line, V^2 / V |
| --- | ---: | ---: | ---: | --- | --- | --- | --- |
| A1_0 | 1 | 1.4% | 0.20 | 0.00103 / 0.00104 | 1.017 / 1.018 | 2190 / 2197 | 4.2 / 4.2 |
| A1_1 | 1 | 1.2% | 0.14 | 0.00103 / 0.00103 | 1.033 / 1.034 | 2857 / 2867 | 23.5 / 23.5 |
| A2p_0 | 1 | 2.4% | 0.55 | 0.00103 / 0.00103 | 1.009 / 1.010 | 5316 / 5338 | 22.7 / 22.4 |
| A2p_1 | 1 | 2.0% | 0.40 | 0.00101 / 0.00102 | 1.038 / 1.039 | 4733 / 4752 | 15.4 / 15.4 |
| A2s2_0 | 1 | 2.1% | 0.43 | 0.00104 / 0.00105 | 1.009 / 1.010 | 4304 / 4331 | 13.8 / 13.8 |
| A2s2_1 | 1 | 2.0% | 0.40 | 0.00103 / 0.00104 | 1.024 / 1.025 | 6452 / 6475 | 16.3 / 16.3 |
| M0_0 | 2 | 1.8% | 0.30 | 0.00103 / 0.00103 | 1.022 / 1.022 | 4047 / 4065 | 12.2 / 12.3 |
| M0_1 | 2 | 1.1% | 0.12 | 0.00104 / 0.00104 | 1.010 / 1.011 | 2010 / 2015 | 14.8 / 14.8 |
| M1_0 | 2 | 1.3% | 0.15 | 0.00103 / 0.00104 | 1.019 / 1.019 | 1864 / 1869 | 5.8 / 5.8 |
| M1_1 | 2 | 1.0% | 0.10 | 0.00104 / 0.00104 | 1.009 / 1.009 | 2283 / 2288 | 16.0 / 16.1 |
| M2p_0 | 2 | 2.3% | 0.52 | 0.00103 / 0.00103 | 1.006 / 1.006 | 4925 / 4946 | 14.8 / 14.6 |
| M2p_1 | 2 | 1.6% | 0.24 | 0.00103 / 0.00103 | 1.012 / 1.012 | 3856 / 3867 | 1.6 / 1.5 |
| M2s_0 | 1 | 1.7% | 0.29 | 0.00104 / 0.00105 | 1.018 / 1.019 | 3445 / 3461 | 3.4 / 3.4 |
| M2s_1 | 2 | 1.7% | 0.27 | 0.00103 / 0.00104 | 1.039 / 1.040 | 5592 / 5608 | 9.1 / 9.1 |
| N0_0 | 1 | 2.1% | 0.41 | 0.00103 / 0.00103 | 1.022 / 1.023 | 4941 / 4966 | 16.1 / 16.3 |
| N0_1 | 1 | 1.3% | 0.17 | 0.00103 / 0.00103 | 1.027 / 1.028 | 2771 / 2783 | 17.3 / 17.2 |

- **The noise does halve, but so does the signal.** A reading of V0 - V carries half the noise of V0^2 - V^2, and
  also half the drop: sum (r P + x Q) instead of 2 sum (r P + x Q). In the same units the noise is the same (sd
  0.00101-0.00105 in both forms), and the signal-to-noise ratio does not change. The score re-estimates sigma^2 and is
  scale-free, so the evidence is the same: all true lines together V / V^2 = 1.004; the weakest line, the weakest
  meter's placement and the count of meters below m are the same on every feeder.
- **The V form adds an error.** Its curvature (V0 - V)^2 reaches 0.10-0.55 noise sd at these feeders' largest drops
  (1.0-2.4%), and grows with the drop squared (about 2.4 sd at a 5% drop). The truth's misfit is slightly worse
  (mean 1.0203 against 1.0197). V^2 is exact up to the losses.
- **Keep V^2.** It loses nothing on noise and has no curvature error.

### r and x now mean the impedances (done)

- `Model.gram`'s columns are now 2 P_C and 2 Q_C (the drop 2 P r + 2 Q x); the same for `search.columns` and the node
  MIQP's pair columns. `BOUND` is 1 pu (0.8 ohm), the same box as the old 2. `probe.prediction` carries the 2 in s, ds,
  y and dy; RB_MAX is written 0.025, the same clamp as the old 0.05. The same factor is in `checks.fitted`, the
  designs of `pool_audit`, `node_mechanism`, `node_pairs` and `four_offline`, and `evidence_calibration.design`.
  `builders.r_hat` stays in Y's units (twice the path resistance), as the registered builder, so its trees stay the
  same. The paper's eq. (model), PROPOSED_METHOD.md and PROTOCOL.md now say 2 sum (r P + x Q) with a bound of 1 pu.
- **Checked:** on two seed-81 feeders, every score (the truth and 7 rivals), the node MIQP's line and value, and
  probing's predictions (s, ds, y, dy, cov) equal the old code's to 1e-11, and theta is exactly half. All 435 ptid
  tests pass; the standalone was regenerated, and `check_equivalence.py --quick` and `correspondence.py` pass.
- **What the doubled units got wrong in these notes** (corrected above): section 5's r of the false line (0.0030 pu,
  not 0.0060); section 10's r_min levels (each half its first label, so the root cable 2.5 + j1.0 is the last row: it
  answers 7 of 21 false "new" lines on p_s = 1 feeders, not 3) and its fitted impedances (true lines 34-57 mOhm;
  A2s2_1's false line 2.3 mOhm, below the root cable).

### RB_MAX cuts the real cables (found in the conversion)

RB_MAX was meant as 0.04 ohm, "above every cable of the cases"; in the code's doubled units it was 0.02 ohm. The cases'
cables are: services 0.015-0.025 ohm, laterals and sub-laterals 0.03-0.05 ohm, root cables 0.0025-0.0035 ohm. On the
16 feeders' true trees at 7 passive days:

- Lines of 2 or more meters: 17-26 of 19-29 per feeder are clamped; their median r + x tan(phi) is 2.2-2.4 times
  RB_MAX.
- Services: 33-51 of 52-74 are clamped.
- At the bound (the case RB_MAX was made for): 0-5 services per feeder, all on M feeders.

So every probing day so far predicted an order's effect through a lateral at about 1/2.3 of its fitted size. This
holds both in eq. 13's evidence (ds) and in the voltage band check (dy). The fit and the score are untouched. Kappa
scales q and may have absorbed part of it in the evidence. The band check's predicted voltage moves are low by the same
factor.

**Proposal (not adopted; to test):** RB_MAX = 0.1 pu (0.08 ohm). It sits above every cable of the cases (the largest
r + x tan(phi), a 0.05-ohm lateral, is 0.071 pu) and is still a tenth of the bound that the microgrids' unfixed service
cables reach. Test: seed 81's 16 days at 7 + 1 against the default, case by case (MAST accuracy first, 7 + 1 against
8 + 0, the aims), before the P1 + r_min test of section 10, whose orders depend on these predictions. Queued as E9's A2-RB (section 12).

## 12. Audit for problems like RB_MAX, and the tests (the user, 2026-12-04)

The user: first check RB_MAX and any other similar problems, especially in the standalone code; then do not apply
r_min in probing, but run the tests with p_s = 2 on every feeder.

### The audit (standalone `topo/`, and the same code in `ptid/`)

Every number that carries a unit, and every guard on a fitted value, was checked:

- **Consistent:**
  - The power flow: ohm over the 0.8 ohm base.
  - Loads, the participants' 3 kW and the microgrids' room: kW over the 200 kVA base.
  - An order's cost: pu x 200 kW x CNY/kWh.
  - The meter classes: V 0.05% and P, Q 0.5% per hourly reading, against `sigma_v` 5e-4 and `parameters_per_line`'s 0.005.
  - The voltage band: in V0^2 - V^2 with z sigma_V margin, sigma_V = sigma / 2 (sigma of Y 0.00103, about
    2 x 0.0005 x 1.02^2). The order MIQP's band equals `band_interval`'s.
  - The response bounds and McCormick bounds: in theta's units.
  - The builders: R-hat in Y's units, with relative thresholds only.
  - `prediction`'s `free` test: 1e-9 against theta of about 0.03.
- **RB_MAX:** the only guard that binds on real values (section 11). Its comment now states the cases' cable classes.
- **Minor, not changed:** the transformer check compares the PCC's active power with the 200 kVA rating. With the
  loads' Q, S = P / 0.95, so the check is 5% optimistic. It matters only within 5% of the rating.
- **Doubled values in the notes (fixed):**
  - CASE_STUDIES.md: the A2p cabinet cable's x is 8 mOhm (not 16), A1's r is 2.8 (not 5.6), and M2s_0's spurious line
    has x = 0.0023 pu (not 0.0046).
  - Sections 5 and 10 above.
  - In rows written before 7c989bf, every logged r, x or theta is doubled.

### The tests (E9 in EXPERIMENTS.md)

r_min is not applied (the user). Two arms on seed 81's 16 days, each one change from the proposed version:

- **A2-RB:** the proposed day with RB_MAX = 0.1 pu, replayed from E4's 7-day start trees against `e4_x7P` (only the
  day differs).
- **PS2:** p_s = 2 on every feeder (`main_cases --p-s 2`), in Algorithm 1 and in probing.
  - Algorithm 1 at 8 days, 8 + 0 and 7 + 1 all run with it.
  - On the 9 feeders where the measured rule gives 1, the line price rises from 2.6-2.8 to 7.1-7.5. "No" at m is
    then reachable for every added line (section 8: a fit of 2.6 or less).
  - The risk is Algorithm 1's weak true lines. On those 9 feeders, the true lines below the decided step stay the
    same two: M2s_0's and A1_0's 3-home sub-laterals, with fits 3.4 and 4.2. Both are already below the decided step
    today (fit < price + m), and with p_s = 2 they also fall below the price. The other 203 true lines there fit above
    p_s = 2's price + m (11.7-12.1).

Read case by case:
1. MAST accuracy first.
2. 7 + 1 against 8 + 0 within each arm.
3. The aims: hours with a false leader, false added lines answered "no", true lines lost, and CNY on questions that
   stay open.

P1, Z_DAY = 0 and kappa off (sections 9-10) are not in these arms. They can follow on whichever arm holds.
