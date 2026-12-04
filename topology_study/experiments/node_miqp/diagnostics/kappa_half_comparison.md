# KAPPA_HALF: p0 = 1/2 against p0 = p_R in the probing day (2026-12-04)

The default probing day since 2026-12-04 is PHI with KAPPA_HALF. This note compares it with the same day with
p0 = p_R, using every paired day we have. It is a comparison only: the decision is open.

## 1. What the switch changes

One statement in the day (`ptid/runs/probe_cert.py`, `probe_day`, step 3b). When a question's evidence sums start
under a leader, they get a third entry p0:

    a = acc.setdefault(k, [0., 0., .5 if KAPPA_HALF else 1./(1.+math.exp(min(50., g)))])

p0 is used only by `kappa_of`. With KAPPA_HALF, p0 = 1/2. Without it, p0 = p_R = 1/(1 + e^gap), the chance that the
rival is right when the sums start (0.01 at gap 4.6, 0.1 at gap 2.2).

`kappa_of` estimates kappa_R, the share of eq. 13's predicted evidence that actually arrives. It uses S, the sum of
the question's hourly gap changes, and E, the sum of their predictions. If the leader is right, the gap moves by about
+kappa E; if the rival is right, by about -kappa E. p0 is the weight on "the rival is right":

    posterior(kappa) ~ exp(-(kappa - 1)^2 / 2 - kappa^2 E / 4) [(1 - p0) e^(kappa S / 2) + p0 e^(-kappa S / 2)]

kappa_R then acts in five places in the hour:
1. the stop rule: need_R = margin(kappa_R x passive rate, hours left);
2. pi_R, the chance the question is decided by the end with no more orders (passive rate times kappa_R);
3. phi_R, the same chance with the best order for R every hour (order rate times kappa_R);
4. the weight w_R = 2 p_R max(0, phi_R - pi_R) m / (n max(delta_R, 0.1)), through pi_R, phi_R and delta_R;
5. the order itself: `shrink` moves the rival's prediction toward the leader's, so the order sees kappa_R times
   eq. 13's evidence.

### What p0 does to kappa_R

From `kappa_of` itself. S/E = 1 means the gap moved as predicted toward the leader; -1 means as predicted toward the
rival; 0 means it did not move.

| E | S/E | p0 = 0.01 (gap 4.6) | p0 = 0.10 (gap 2.2) | p0 = 1/2 |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 1 | 1.00 | 0.99 | 0.92 |
| 2 | 0.5 | 0.87 | 0.86 | 0.80 |
| 2 | 0 | 0.75 | 0.75 | 0.75 |
| 2 | -0.5 | 0.65 | 0.69 | 0.80 |
| 2 | -1 | 0.57 | 0.71 | 0.92 |
| 6 | 1 | 1.00 | 1.00 | 0.97 |
| 6 | 0.5 | 0.72 | 0.71 | 0.66 |
| 6 | 0 | 0.50 | 0.50 | 0.50 |
| 6 | -0.5 | 0.37 | 0.48 | 0.66 |
| 6 | -1 | 0.42 | 0.81 | 0.97 |

- **Gap does not move (S = 0):** the same kappa for both. Both lower kappa as unanswered predictions pile up.
- **Gap moves toward the leader:** p0 = 1/2 gives a slightly lower kappa (0.80 against 0.87 at half the predicted
  change).
- **Gap moves toward the rival:** this is the real difference.
  - With p0 = p_R, the day reads it as useless probing and cuts the question's predicted evidence (0.57, 0.42).
  - With p0 = 1/2, the day reads it as evidence that went the other way and keeps kappa high (0.92, 0.97). The
    question keeps its weight, so the day goes on testing a leader that is losing. The loss itself is followed by
    p_R and pi_R through the gap.

The design aim (the user, 2026-12-03): "if probing is harmful the probability decreases till the leader changes; only
if probing is useless may it be helped by kappa". p0 = 1/2 is the version that does not mistake harmful-to-the-leader
evidence for useless probing.

## 2. The data: one sample of 16 days, not two

- **E4 and stage 0 are the same days.** `e4_x7` (p0 = p_R) and `e4_x7P` (p0 = 1/2) are the 16 seed-81 7 + 1 days of
  E4, run from the same 7-day start trees on the same data. Stage 0's replays (`phi_a81_on`, `phi_m81_on` with p_R;
  `p0half_a81`, `p0half_m81` with 1/2) share their start trees in 14 of 16 cases. Their hourly logs are identical
  hour for hour in 12 of the 14 with p0 = p_R, and in 13 of the 14 with p0 = 1/2.
- **Correction.** Stage 0 and E4 are therefore one sample. EXPERIMENTS.md read E4 as confirming stage 0; that was
  wrong, and it is corrected.
- **The day is not exactly repeatable.** Two runs with the same p0 and the same start differ in N0_0 from hour 5, and
  in M1_0 from hour 0. The order MIQP stops at 20 s, and the machine's load changes where it stops. So some
  differences below are solver noise, not p0. In M1_0 the two p0 days already order differently at hour 0, where
  kappa is 1 for every question, so its difference is not p0 at all.

## 3. Case by case (E4, seed 81, 7 + 1; p0 = p_R / p0 = 1/2)

| case | end tree | certified | wrong | CNY | order hours | questions | decided | answered, end below m | first hour with a different order |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A1_0 | same | 1 / 1 | 0 / 0 | 163 / 163 | 17 / 17 | 104 / 104 | 5 / 5 | 0 / 0 | none |
| A1_1 | same | 1 / 1 | 0 / 0 | 295 / 300 | 23 / 23 | 49 / 49 | 4 / 4 | 0 / 0 | 2 |
| A2p_0 | same | 0 / 0 | 0 / 0 | 265 / 265 | 17 / 17 | 69 / 69 | 3 / 3 | 0 / 0 | none |
| A2p_1 | same | 0 / 0 | 0 / 0 | 210 / 210 | 12 / 12 | 72 / 72 | 5 / 5 | 0 / 0 | none |
| A2s2_0 | same | 1 / 1 | 0 / 0 | 220 / 193 | 18 / 16 | 70 / 70 | 7 / 7 | 0 / 0 | 3 |
| A2s2_1 | same | 1 / 2 | 0 / 0 | 352 / 438 | 17 / 24 | 68 / 69 | **61 / 4** | 0 / 0 | 5 |
| N0_0 | same | 0 / 0 | 0 / 0 | 337 / 382 | 20 / 19 | 58 / 58 | 3 / 4 | 0 / 0 | 1 (also differs between two p_R runs) |
| N0_1 | same | 0 / 0 | 0 / 0 | 36 / 157 | 4 / 14 | 57 / 132 | 54 / 58 | 0 / 2 | 2 |
| M0_0 | same | 0 / 0 | 0 / 0 | 48 / 48 | 5 / 5 | 11 / 11 | 7 / 7 | 1 / 1 | none |
| M0_1 | same | 0 / 0 | 0 / 0 | 45 / 56 | 4 / 5 | 3 / 3 | 1 / 2 | 1 / 0 | 6 |
| M1_0 | same | 0 / 0 | 0 / 0 | 199 / 188 | 12 / 11 | 10 / 10 | 7 / 7 | 0 / 0 | 0 (solver noise: kappa = 1 at hour 0) |
| M1_1 | same | 0 / 0 | 0 / 0 | 16 / 16 | 2 / 2 | 9 / 9 | 8 / 8 | 0 / 0 | none |
| M2p_0 | same | 0 / 0 | 0 / 0 | 28 / 28 | 4 / 4 | 8 / 8 | 5 / 5 | 1 / 1 | none |
| M2p_1 | same | 0 / 0 | 0 / 0 | 115 / 115 | 9 / 9 | 51 / 51 | 23 / 23 | 0 / 0 | none |
| M2s_0 | same | 1 / 0 | 0 / 0 | 263 / 300 | 19 / 23 | 155 / 155 | 10 / 11 | 0 / 0 | 15 |
| M2s_1 | same | 2 / 2 | 0 / 0 | 25 / 25 | 2 / 2 | 18 / 18 | 3 / 3 | 0 / 0 | none |

Pooled:

| | A, p0 = p_R | A, p0 = 1/2 | M, p0 = p_R | M, p0 = 1/2 |
| --- | ---: | ---: | ---: | ---: |
| MAST accuracy at the end of the day | 99.8% | 99.8% | 100.0% | 100.0% |
| 7 + 1 against 8 + 0 (better / worse / equal) | 0 / 0 / 8 | 0 / 0 / 8 | 4 / 0 / 4 | 4 / 0 / 4 |
| certified cabinet lines (of 10) | 4 | 5 | 3 | 2 |
| wrong certificates | 0 | 0 | 0 | 0 |
| CNY a day | 235 | 264 | 92 | 97 |
| order hours a day | 16.0 | 17.8 | 7.1 | 7.6 |
| questions decided / asked | 142 / 547 (26%) | 90 / 623 (14%) | 64 / 265 (24%) | 66 / 265 (25%) |
| **decided for an end leader that is right** | **18 (3%)** | **19 (3%)** | **54 (20%)** | **55 (21%)** |
| decided for an end leader holding a false line | 124 | 71 | 10 | 11 |
| answered, but the gap ends below m | 0 | 2 | 3 | 2 |
| mean kappa over question-hours | 0.93 | 0.94 | 0.94 | 0.96 |
| realised / predicted gap change (A2-K) | 0.06 | -0.09 | -0.15 | 0.14 |

- **Same trees in all 16 days.** The end-of-day tree is identical with either p0, and so is the MAST accuracy and
  7 + 1 against 8 + 0.
- **Days that differ.** Eight of the 16 days place the same orders all day. Of the eight with any difference, M1_0 is
  solver noise (it differs at hour 0). N0_0 differs between two runs with the same p0 too.
- **Certified cabinet lines: 7 in all, either way.** A2s2_1 gains one with 1/2; M2s_0 loses one.
- **Cost: 1/2 spends more.** +12% on A and +5% on M, mostly in N0_1 (+121 CNY) and A2s2_1 (+86 CNY).

## 4. Why "half the decided share on A" is not what it looks like

"Decided" is attention_check's count: a question is decided when it led, or ended at least m behind the end leader.
It does not ask whether the leader is right.

- **The day's leader often holds a false line.** In 5 of the 16 days, the end leader holds a false line under both
  p0: A1_0 (15 meters), A1_1 (2), A2s2_1 (13), M2s_0 (62 with p_R, 5 with 1/2) and N0_1 (19; with 1/2 also 25). The
  hourly leader is the best-scored tree, with no decided step. Algorithm 1 at the end of the day removes those lines
  with its decided step: no end tree holds one.
- **The difference is entirely such decisions.** Counted only for a right end leader, decisions are equal: A 18
  against 19, M 54 against 55. All of the A gap is decisions for a leader with a false line, and almost all of it is
  one day.

**A2s2_1.** The start tree is the truth. From hour 2 on, the leader is the truth plus a false 13-meter line ("new at
L23"). The 63 "add" questions are the truth plus one lateral, so their gaps all move together with the false line's
advantage. The two days diverge at hour 5: p0 = p_R orders 12.8 kW down (51 CNY), p0 = 1/2 orders 12.8 kW up (15 CNY).
- **With p0 = p_R:** the gaps hover around 4.6. kappa falls from 1 to 0.5 and the need falls with the hours left.
  At hour 17, 50 questions are answered and the orders stop. The rivals end at 5.4 on average behind the false
  leader, so 61 count as "decided", all of them for the wrong tree.
- **With p0 = 1/2:** the orders bring evidence against the false line. The rivals' mean gap falls from 4.6 to about
  3.1, and kappa stays at 0.6-1.0 because the movement is toward the rival. The day keeps ordering all 24 hours, and
  only 4 questions end decided. The day also certifies the second true cabinet line, which the p_R day does not.
- **Reading:** this is the behaviour KAPPA_HALF was meant to have. It does not give up on a question because the
  evidence goes against the leader.

**N0_1 (a control, no cabinet).** The start tree is the truth. With p0 = p_R, the leader is the truth plus a false
19-meter line. The day spends 36 CNY in 4 hours, and 54 questions end decided for that leader. With p0 = 1/2, the
orders find a second false line (25 meters) better by m: the working tree is rebuilt from a leader with two false
lines, 132 questions are asked, 157 CNY are spent, and 2 questions are answered that end below m.
- **Reading:** here p0 = 1/2 does worse. Evidence that drifts toward a rival also keeps the day testing, and here
  the rival was a worse tree. In the end, Algorithm 1's decided step removes both false lines.

**M2s_0.** With 1/2, the end leader is much closer to the truth (67 against 54 of 68 meters by MAST), but one cabinet
line fewer is certified, at +37 CNY.

## 5. What this means for the decision

- **Accuracy and certificates:** no difference on these 16 days. The trees are the same, and 7 cabinet lines are
  certified either way (A +1, M -1).
- **Cost:** 1/2 spends 5-12% more, from two days.
- **The aim (do the day's decisions go the right way):** the earlier reason against KAPPA_HALF ("halves the decided
  share on A") does not hold. It comes from one day where p0 = p_R decided 57 more questions in favor of a false
  leader. For right leaders the two are equal. The days that differ go both ways: A2s2_1 favors 1/2, N0_1 favors p_R.
- **Sample:** the sample is one set of 16 days. The switch changes the orders in only about 6 of them (8 differ, and
  at least M1_0's difference is solver noise). That is too few to tell the two apart.

What would decide it:
1. **More paired days.** E4's planned 7 + 1 on seeds 82-83 (16 more days), replayed with both p0 by `day_replay.py`
   (`KAPPA_HALF=0`).
2. **A better aim measure.** Count decisions as settled right or wrong against the truth, as A2-W's "toward" log
   allows, instead of the raw decided share, which counts decisions for false leaders as successes.
3. **The larger, separate question.** The day's hourly leader holds a false line in 5 of 16 days, under either p0.
   And the realised gap change is close to 0 against eq. 13's prediction under both (A2-K). These matter more than
   p0.

How the numbers were made: the rows above; `diagnostics/attention_check.py`'s `day_aims` per day (questions,
decided, answered below m); `ptid.method.mast` for the leaders' and trees' MAST; the hourly logs for kappa, the
orders and the first different hour.
