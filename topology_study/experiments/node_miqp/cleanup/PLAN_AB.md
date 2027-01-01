# The last probing results that need the adopted settings

Written 2026-12-31, before any run. The user: "Yes, prepare it". **LAUNCHED 2027-01-01 05:50:06 UTC on the user's own "Signed in, start it"; no results yet.** Development evidence only; no freeze or tag; seeds 93-94 stay untouched.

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
