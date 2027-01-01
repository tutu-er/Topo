# P1: how much does the value of evidence have to be? Seed 81, first results

Written 2027-01-01. Eight M cases of development seed 81, one day with orders after five ordinary days. New: V = psi m = 312.5, 625, 1,250 and 2,500 CNY; reused: NOORD (V = 0), 5,000, 20,000 (the default) and 80,000. Only V differs.
Rules: `EXPERIMENTS.md`, "Probing effectiveness and spending". Tables: `results/P1_seed81.md`.

**Checks.** All 32 new days passed: settings and value of each row, same world and same start tree as the stored day, offers and delivery, the day end's rules, the full check of certificates, digests after the copy. No tree problem was stopped by time at the new values. Seeds 82 to 86 (160 days) started at once by rule, whatever these numbers say.

| V, CNY | settled, CNY a day | MAST, % | customers misplaced (of 498) | complete paths, % | cabinet lines | exact trees | certified: correct / wrong |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 (NOORD) | 0 | 96.99 | 15 | 74.7 | 6 / 10 | 3 / 8 | 1 / 0 |
| 312.5 | 176 | 99.80 | 1 | 94.8 | 9 / 10 | 7 / 8 | 2 / 0 |
| 625 | 224 | 99.80 | 1 | 93.8 | 9 / 10 | 7 / 8 | 2 / 0 |
| 1,250 | 376 | 100 | 0 | 100 | 10 / 10 | 8 / 8 | 3 / 0 |
| 2,500 | 420 | 100 | 0 | 100 | 10 / 10 | 8 / 8 | 3 / 0 |
| 5,000 | 528 | 100 | 0 | 100 | 10 / 10 | 8 / 8 | 4 / 0 |
| 20,000 (default) | 608 | 99.80 | 1 | 99.6 | 10 / 10 | 7 / 8 | 5 / 0 |
| 80,000 | 686 | 99.80 | 1 | 99.6 | 10 / 10 | 7 / 8 | 5 / 0 |

**What seed 81 shows**
- *The first 176 CNY a day bring almost the whole gain*: 14 of the 15 customers that NOORD misplaces, +2.81 points [+0.92, +4.37], about 100 CNY for each customer placed right. No later step shows a change.
- *By the fixed rule* the lowest setting practically comparable with the default is V = 1,250: 376 CNY a day, 38% less than the 608 CNY of the default. V = 312.5 and 625 misplace as many customers as the default (one), but their interval reaches -0.54 points, just past the limit of -0.5.
- *Little money still goes early.* At V = 312.5 there is no order in 105 of 192 hours, and 130 of the 176 CNY are spent in the first eight hours. At the default there is no order in 6 of 192 hours.
- *The errors left at low V are not missed by the search.* The two wrong trees (V = 312.5 on M2p_0, V = 625 on M2p_1) score 0.1 and 0.4 below the true tree on their own readings: the readings do not yet tell the two apart.
- *Certificates grow with the money*: 2 correct at 176 CNY, 5 at 608 CNY, none wrong.

**How far this carries.** Eight cases in four groups: the intervals are rough, and settings from 312.5 to 80,000 differ by one customer, which is within what the 20-second limit of the orders can do alone. Seed 81 is also easier than the other seeds for the default (1 of 15 customers that it misplaces in all 48 cases). The curve is read on all 48 cases. The default psi is not changed.
