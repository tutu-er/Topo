# False hourly leaders and the missing evidence of eq. 13 (2026-12-04)

The user asked: check the two faults of the probing day, and whether probing can solve them.
1. The hourly leader holds a false line in 5 of 16 days.
2. The realised gap changes are about 0 against eq. 13's prediction (pooled ratio -0.02).

Data: the 32 logged days of seed 81 at 7 + 1, PHI on: `e4_x7P.jsonl` (KAPPA_HALF) and `e4_x7.jsonl` (p0 = p_R).
Both logs hold the build's `toward` (each question's MAST distance to the truth against the build's tree T), so the
truth side of every pair is known. The analysis scripts are in the session scratchpad, not in the repo.

## 1. Short answer

- The two faults have one cause. The day compares trees that differ only by a false extra line: the true tree T
  against T + C. No data can separate such a pair, because T + C can set the line's r = x = 0 and copy T exactly.
- So probing cannot solve them. The evidence against a false line is capped at the line's price in H. On the nine
  p_s = 1 feeders the price is 2.64-2.82, below m = 4.6. No number of orders and no better order changes the cap.
- Eq. 13 is right wherever evidence can exist. With the true tree as the leader and a question with a real error,
  the realised/predicted ratio is 0.94-0.97. With the true tree as the question, it is -0.84 (the right sign).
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

- 80% of all predicted evidence (2,152 of 2,701) went to pairs where both trees hold the truth. Data cannot
  separate these pairs. Their realised change was -0.02 of the prediction.
- Eq. 13 predicts a large separation for them because it takes the false line's fitted r and x as real. When an
  order tests the line, the line refits toward 0 and the gap does not move.
- With the truth as the leader against a real error, eq. 13 is calibrated (0.94-1.01). This matches the earlier
  replay (CASE_STUDIES.md: 1.36 with the leader nearer the truth).
- Money: on the p_s = 1 feeders, 3,183 of the 5,502 CNY of the 32 days (58%) was spent in hours whose leader was
  the truth plus a false line.

## 5. One day recomputed: A2s2_1

Running (2026-12-04). A2s2_1 is replayed hour by hour from the logged orders: T (the truth) against the leader
T + C (C = the false 13-meter line). Each hour's gap change is split into two parts: the new hour under the fits held
fixed (what eq. 13 predicts), and what refitting both trees then changes. The split will show how much of the
predicted evidence the false line's refit absorbs. The result will be added here.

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

Test: the 16 days of seed 81 at 7 + 1 (PHI + KAPPA_HALF), P1 on against off. Compare case by case, MAST accuracy
first, 7 + 1 against 8 + 0, and the aims (false-leader hours, the CNY under false leaders, the calibration split).
