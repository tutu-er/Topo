# The last probing results that need the adopted settings

Written 2026-12-31, before any run. The user: "Yes, prepare it". **LAUNCHED 2027-01-01 05:50:06 UTC on the user's own "Signed in, start it"; all six groups PASSED, last at 12:51:37 UTC. Results at the end.** Development evidence only; no freeze or tag; seeds 93-94 stay untouched.

## What the paper keeps, and what the new settings change

| Result in the paper | New runs? |
|---|---|
| E2, ablations of PROP (search steps, vote, swaps, greedy search) | **No.** Passive days only; no order is placed, so the probing settings do not enter |
| E3 and E4, PROP, no orders, RAND-H, RAND-F, EXC | No: done (CLN81, CLN8286, BMK81, BMK8286) |
| E5, value of the evidence psi | **Yes, part A** |
| E6, one probing day on four other layouts | **Yes, part B** |
| E4, every method on the data of every rule | **Yes, part C**, because the probing days themselves changed |
| E6, real feeders with probing days | Not here: their power limit is still to be decided |
| Appendix, order problem (formulations, longer solves) | No: stored problems with the earlier limits, labelled so |

This corrects an earlier sentence of mine, that the paper's ablations use the old probing settings. Those in the ablation table do not.

## Runs

| Part | Groups | What runs | Jobs | Core-hours |
|---|---|---|---|---|
| A | PSN81, PSN8286 | PROP's probing day with psi/4 and with 4 psi, all 96 cases | 192 days | 232 |
| B | LYN81, LYN8286 | PROP's probing day on layouts A2s, A1b, A2s3, A2p2 (homes), 48 cases | 48 days | 52 |
| C | TRN81, TRN8286 | nine tree builders, tuned RNJ and RG on the data of PROP, RAND-H (5), RAND-F (2), EXC; SB on the first repeat | 864 short calculations | 61 |

Code d10a7409, PROP's stored starts after five passive days with only the budget changed, and the same seven steps on every day as in CLN and BMK. Each day must have the same start, demand and noise as the stored day of its case. The day without orders, the passive results and PROP at the present psi are not run again.

Part A now has the 48 residential cases too. The old study had microgrids only, and psi is now the only price that limits spending: there are no budgets.

Seed 81 runs first in every part (184 jobs). Seeds 82-86 of a part start only when its seed 81 group has passed every check. This is a check of correctness; no result decides whether the rest runs.

## Reading, fixed now

1. **Valid** only if every check passes.
2. **Part A.** psi stays as it is whatever comes out: this is a sensitivity study, not a tuning. MAST accuracy is **insensitive** to psi if both differences (psi/4 less psi, 4 psi less psi) have their 95% interval within 0.5 points of 0. It is **sensitive** if an interval excludes 0 or a mean differs by more than 0.5 points. Otherwise: no difference shown, but not excluded. The main reading is over all 96 cases; A and M are given apart. Spending is reported beside it.
3. **Part B**, the rule of the old study: the framework **generalises** if PROP less the day without orders has its interval above 0 and no layout is worse on average. The new days are also compared with the old ones.
4. **Part C** is descriptive, as before: for each method, PROP's data less the day without orders and less RAND-H's data; for each rule's data, PROP's day end less SB.

Also reported: right path, behind cabinets, F1, cabinet lines, false lines, certificates correct and wrong, spending, customers, stopped solves.

For orientation, the old settings gave 99.6% at all three values of psi on the 48 microgrid cases, with 18% less spending at psi/4 and 5% more at 4 psi; on the four layouts 99.6% with orders against 98.5% without, +1.08 points [0.24, 2.54].

## Cost

About 345 core-hours, at most 2.1 GB a job: 7 to 9 hours of the server on 58 cores, about 30 USD by the rate used for BMK8286. The server then stops itself.

## Not planned

No new variant of the probing algorithm is added. The paper has no ablation of the feedback factor kappa or of the shared-question weights, and the review did not find that it needs one.

## Checks done on the PC

- All 1,104 jobs are different and belong to the right cases; every data file that part C reads exists.
- The settings check passes for both kinds of day.
- One real job of each part ran to its end and passed all its steps (A: layout A1, draw 0, seed 81 at 4 psi; B: A1b, draw 0, seed 81; C: M1, draw 0, seed 81). The offer, limit and payment check passed on both days. These test runs are not used as results; the server runs them again.
- The offer, limit and payment check also accepts a day on which PROP has nothing to ask and orders nothing (A2p2, draw 1, seed 86).
- The reader, run on the stored days with the old settings, gives the published numbers of all three studies on all six seeds.

Files: ab_job.py, ab_server.sh, ab_read.py.

## Result (read 2027-01-01)

All 1,104 jobs passed every check; the copies on the PC have equal checksums. Read with the frozen scripts (d2dab70d) and with the current ones: identical output for all three parts. Stopped node MIQPs on PROP's days: part A 1 of 4,236 at psi/4, none at psi and 4 psi; part B none of 2,524.

**Part A, 96 cases, 5,976 meters.**

| | MAST % | right path % | behind cabinets % | F1 | cabinet lines | false lines | certified | wrong cert. | settled CNY |
|---|---|---|---|---|---|---|---|---|---|
| no orders | 97.93 | 83.95 | 72.64 | 0.975 | 92/120 | 36 | 38 | 0 | 0 |
| psi/4 | 99.67 | 96.00 | 92.96 | 0.995 | 112/120 | 8 | 64 | 0 | 40,932 |
| psi | 99.46 | 94.04 | 89.52 | 0.993 | 108/120 | 13 | 63 | 0 | 55,165 |
| 4 psi | 99.51 | 94.93 | 91.12 | 0.994 | 110/120 | 11 | 61 | 1 | 63,989 |

- psi/4 less psi: +0.20 [+0.03, +0.46], 6 better, 0 worse, 90 equal (p 0.031; groups p 0.062). 4 psi less psi: +0.05 [+0.00, +0.15], 3 better, 1 worse.
- **The written rule is not clear here.** Both intervals lie within 0.5 points of 0 ("insensitive"), and the one of psi/4 also excludes 0 ("sensitive"). The reader, written before any result, tests the first condition first and prints "insensitive". Say it in full: the effect is at most half a point, and the lower psi is slightly better here, with 26% less spending; 4 psi spends 16% more.
- Microgrids alone: +0.13 [0.00, 0.31] and +0.07 [0.00, 0.21], insensitive. Homes alone: +0.27 [0.00, 0.76] and +0.03 [-0.20, 0.29], no difference shown but not excluded.
- psi stays as it is, as fixed in advance. This is a sensitivity study, not a tuning.

**Part B, 48 cases, four other layouts.** PROP with orders 99.24% (right path 96.85, behind cabinets 96.02, F1 0.996, 82/84 cabinet lines, 4 false lines, 54 certificates, 0 wrong); without orders 98.54%; 6 + 0 98.95%.

- PROP less no orders: +0.70 [-0.94, +2.35], 10 better, 1 worse, 37 equal. No layout is worse on average (A2s 99.51 against 98.77, A1b 97.12 against 96.79, A2s3 100.00 against 99.75, A2p2 99.77 against 98.42). **By the rule, a gain from the orders is not shown**, where the old settings had shown one (+1.08 [0.24, 2.54]).
- New less old settings: -0.38 [-1.67, +0.26], 2 better, 1 worse, 45 equal.
- One case decides both: A1b_1_s82 has one extra false line of 20 meters, which puts 16 of 52 meters in the wrong place (0 wrong without orders and with the old settings). The correct tree was found too, by the second search, and lost by 0.22 in H (3,770.87 against 3,770.65), so this is close to a tie in the data, not a search failure. Without this case the gain would be about +1.4 points; that is a remark made after seeing the result, not a reading.

**Part C, 96 cases, descriptive.** MAST % by the data of each rule (no orders, RAND-H, RAND-F, EXC, PROP): our method with both starts 97.93, 99.02, 99.05, 98.64, 99.46; SB 54.12, 56.33, 54.48, 54.90, 57.41; RNJ tuned 45.20, 47.78, 47.77, 45.35, 47.84; RG tuned 36.68, 39.39, 39.70, 39.73, 38.24; best untuned builder 16.06, 17.01, 16.77, 16.88, 17.03. PROP's data less no orders: our method +1.54 [0.92, 2.24], SB +3.30 [1.87, 4.95]. PROP's data less RAND-H's: our method +0.45 [0.21, 0.72]; not shown for SB and the builders.
