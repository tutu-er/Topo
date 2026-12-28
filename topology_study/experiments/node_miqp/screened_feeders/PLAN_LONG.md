# Plan: more days of readings and more probing days on F101 and F34 (LONG)

Registered 2026-12-28 (UTC), before any of these runs. Asked for by the user on 2026-12-28 ("prepare more test on these cases, consider longer time and longer probing"). **Started 2026-12-28 03:46 UTC on the user's "Yes, start it"** (the full version). **All 70 runs finished 11:50 UTC the same day: `RESULTS_LONG.md`.**
The two cases are the selected illustrative case studies (`case_study/README.md`): F101 and F34, scenario 0, load x 3. No other case, no reserved feeder, no seeds 93-94, no freeze, no change of PROP, of its settings or of the paper.

"Longer time" is read as more days of readings, not as more solver time: in the stored results every tree that was kept came from searches whose problems were all solved to the end, so more solver time would not change them (too strong: see the corrections at the end). "Longer probing" is read as more probing days in a row.

## Runs

X+0: X ordinary days. X+k: then k probing days in a row, with orders (PROP) or without (NOORD).

| group | what | runs | job-hours |
|---|---|---:|---:|
| LONGP | PROP on 6, 7, 8, 9, 11, 12, 13, 16 and 20 ordinary days; SB, RNJ, RG and the other builders on 5 to 13, 16 and 20 | 18 + 22 | 56 |
| LONG5 | probing days 2 to 5 after the stored 5+1 days, with and without orders | 16 | 46 |
| LONG10 | PROP on 10 ordinary days, then probing days 1 to 3, with and without orders | 2 + 12 | 40 |

20 days is the length of the load record. The hours are those of the stored runs of the same kind. A chain is one day after the other: about 12 hours in all, whatever the number of cores, so about 41 USD at 3.44 USD an hour. Only to 5+3 and 10+1 it would be about 6 hours and 21 USD (`CHAIN` in `long_job.py`).

## What a later probing day is

The method's own loop over several days, as in the unscreened feeders' test (`remaining/multi_day.py`):

- It starts from PROP's tree at the end of the day before. Its history holds the ordinary days and the chain's own probing days as they ran. The information ratio of the penalty stays that of the ordinary days (5 or 10).
- The hour's cap (25% of the mean gross demand) is taken over all the days before.
- NOORD continues from its own trees, not from PROP's. Both chains have the same demand, sun, noise and first tree.
- **New here: the batteries.** The study's code starts a probing day from the charge of the ordinary days, and refuses a second day for that reason. `long_tool.py` gives every battery the charge that the days before left. This is needed: after the stored first day 8 of 25 batteries on F101 and
  13 of 44 on F34 hold up to 19 kWh more or less than on an ordinary day, and the readings of the next day then differ by up to 4.7 kW. It is a change of the simulated customers' bookkeeping, not of PROP.

## Known before these runs

- The first day (MAST accuracy, %): F101 5+0 51.3, NOORD 5+1 51.3, PROP 5+1 89.7; F34 59.0, 59.0, 73.8. **The cases were chosen because of these results**, so 5+1 is left out of the comparison of orders and no orders below.
- F101's gain rests on line A, whose support was small even with orders (+1.1). It can be lost again.
- How well ordinary days alone support each true line: what the score gets worse by without it (4.6 counts as decided; below 0 the readings do not show the line). A calculation with the known truth, no search:

| ordinary days | F101: A (38) | B (19) | C (19) | D (10) | E (9) | F34: A (51) | B (40) | C (28) | D (12) | E (12) | F (11) | G (10) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | +0.3 | +21 | +828 | +10 | +17 | +363 | +364 | +7012 | +1.5 | +212 | +3.0 | -7.0 |
| 6 | +0.2 | +25 | +902 | +13 | +18 | +488 | +436 | +8453 | +0.7 | +231 | +0.6 | -7.2 |
| 8 | +3.7 | +30 | +972 | +19 | +20 | +569 | +568 | +9999 | -2.1 | +253 | +4.4 | -7.4 |
| 10 | +5.0 | +42 | +1065 | +24 | +21 | +672 | +672 | +12036 | +0.9 | +318 | +2.3 | -6.8 |
| 12 | +4.7 | +51 | +1111 | +33 | +21 | +877 | +846 | +15110 | +4.5 | +417 | +1.3 | -7.3 |
| 16 | +11.5 | +62 | +1190 | +46 | +23 | +1133 | +1158 | +19707 | +13.7 | +530 | -0.7 | -7.6 |
| 20 | +17.8 | +73 | +1287 | +70 | +25 | +1431 | +1466 | +24593 | +23.7 | +610 | +0.8 | -7.0 |

So the readings of 16 to 20 ordinary days should be enough for F101's line A and F34's line D, and F34's line F should stay out of reach without orders (one day with orders gave it +16.6). Line G has no support in any run so far. These are expectations, not rules.

**Seen after the rules below were written, before any run of the plan:** the test of the scripts on F101, with 2 seconds a search problem in place of up to an hour. Such trees are never results. They kept 92% of the customers after 5+2 and 97% after 5+3 **without orders**, and 95% after 10 ordinary days.
So the longer tests may show that one or two more ordinary days do for F101 what the orders did. The rules were not changed after this.

## Reading, fixed now

MAST accuracy first, each feeder by itself. A difference of 3 points or more is "ahead" or "behind", less is "no clear difference" (one customer is 2.6 points on F101, 1.6 on F34).

1. **Longer time.** The number of ordinary days from which PROP does as well as PROP 5+1, at that length and at every longer one tested.
2. **Longer probing.** PROP after four and five days with orders (the mean of both, because one near tie can flip a tree) against PROP 5+1.
3. **The orders.** PROP against NOORD, mean over 5+2 to 5+5, and over 10+1 to 10+3.
4. **Orders or waiting.** PROP X+k against PROP on X+k ordinary days, over the same lengths.

Reported beside it for every run: true lines found, false lines, certificates right and wrong, support of each true line, money, energy, solver problems stopped at a limit, and SB and the builders on the same days. All runs are reported, whatever they say.
**Two selected cases with one noise and one resource draw each prove nothing about feeders in general**; no interval and no test is given.

## Checks

- Same code as the first days: commit eb22a6ac, all its tests, on the server.
- `long_test.py`: chained days without orders are the ordinary days bit for bit; with orders they are those of one world that runs through all the days, bit for bit, and of the battery rules written out by hand.
- Every case built on both machines and compared.
- After every day: settings, 24 hours, participants and battery limits; the log replayed from the charge the day before left; its data against one world through all the days; the two chains' days share demand, sun, noise and voltages.
- The whole path once with short limits on the PC (`RESULTS_LONG_AUDIT.md`).

## Corrections of wording and additions, 2026-12-28 (no rule, run or setting changed)

- "4.6 counts as decided" above is wrong for the support of a true line. Support is what the *true* tree's score gets worse by without the line; it needs the truth and decides nothing. 4.6 is the method's margin for closing a question or certifying a line. The tables of `long_read.py` keep three things apart:
  lines *found* exactly, their *support*, and junction lines *certified* (correct / wrong, full check).
- The 5+0 and 10+0 trees get their full certificate check from the first probing day that begins from them. Until that day is finished the tables say "not verified".
- Tree searches, questions, certificates and local fits stopped at a limit are counted apart.
- "More solver time would not change them" above says too much. The kept trees came from searches with every problem proved. But NOORD on F101 also had two stopped problems in its other search, and with more time that search could have ended at a better-scoring tree. The hourly order problems all stopped at 20 s.
  The study tests more readings; it does not test more solver time.
- Certificates, correct and wrong alike, are counted for junction lines of the *found* tree only (`../certificates/certificates.py`).
- Added to the tables after the last run: the score of the true tree less that of the found one, and the comparison of NOORD X+k with PROP on X+k ordinary days, which have the same readings.
