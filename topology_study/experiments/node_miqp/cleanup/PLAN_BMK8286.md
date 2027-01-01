# BMK8286: the spending benchmarks with the adopted probing settings, seeds 82-86

Written 2026-12-29, before any run. The user, asked "Run the benchmarks on seeds 82-86 (640 days) on the AWS server?": "Yes, run them". **Launched 2026-12-29 09:03:18 UTC on the user's "Signed in, start it".** Development evidence only; no freeze or tag; seeds 93-94 stay untouched.

## Runs

80 cases (40 residential, 40 microgrid, 4,980 meters), 8 days a case: RAND-H 5 repeats, RAND-F 2, EXC 1. 640 days in group BMK8286. Everything else is as in PLAN_BMK81.md: code d10a7409, PROP's start and world, the same checks on every day. The spending plans come from PROP's 80 days with the new settings (CLN8286): 45,696 CNY in 1,788 order hours. PROP and the day without orders are not run again.

Six days run first (A1_0 and M1_0 of seed 82, one for each benchmark); the other 634 start only when these have passed.

## Reading, fixed now

1. **Valid** only if every check passes.
2. **Spending is matched** if the middle (median) ratio to PROP's spending is at least 0.95 for RAND-H and for RAND-F. If not, it is reported as it is and the user decides; nothing is tuned.
3. **Main result:** MAST accuracy over all 96 cases (seed 81 with seeds 82-86), PROP less each benchmark, repeats averaged within a case first. PROP is **shown better** than a benchmark if the 95% interval over the groups of cases (same seed and size) lies above 0. Otherwise the difference is reported as not shown.
4. Also given: seeds 82-86 alone, residential and microgrid cases apart, and only the cases with matched spending. A result for one part is not used in place of the main one.
5. If a benchmark misplaces at least 3 meters fewer than PROP over the cases read, its causes are studied before anything else.

Also reported: right path, behind cabinets, F1, cabinet lines, false lines, certificates, spending, most customers in an hour, why orders stopped, stopped solves.

For orientation, the old settings on all 96 cases misplaced 29.0 of 5,976 meters (PROP), 57.0 (RAND-F), 63.0 (EXC), 64.4 (RAND-H) and 124.0 (no orders). PROP with the new settings misplaces 32.

## Cost

806 core-hours by the times of BMK81; at most 2.1 GB a job; 15 to 16 hours on 58 cores. The server then stops itself.

## Checks done on the PC

640 different jobs; all 640 spending plans built, none refused; a case of another seed is refused; the steps of one day in the right order; the reader, run on the stored days with the old settings, gives the published numbers of all 96 cases.

Files: bm_job.py and bm_server.sh with BM_PART=8286, bm_read.py --seeds 8286 or all.

## Result, 2026-12-31 (UTC)

Finished 2026-12-29 23:35:52 UTC. All 640 days passed every check; copied 2026-12-31 with equal checksums (the copy was delayed by a lost connection).

**Reading by the fixed rule: spending matched, and PROP is shown better than all three benchmarks in MAST accuracy over all 96 cases.** The advantage comes from the microgrid cases; it is not shown for the residential cases.

All 96 cases (seeds 81-86, 5,976 meters), repeats averaged within a case first:

| Method | MAST % (meters misplaced) | Right path % | Behind cabinets % | F1 | Cabinet lines of 120 | False lines | Certified: correct / wrong | Settled, CNY |
|---|---|---|---|---|---|---|---|---|
| No orders | 97.93 (124.0) | 83.9 | 72.6 | 0.975 | 92.0 | 36.0 | 38.0 / 0 | 0 |
| RAND-H | 99.02 (58.6) | 90.1 | 82.9 | 0.986 | 101.4 | 23.2 | 42.4 / 0.6 | 54,744 |
| RAND-F | 99.05 (57.0) | 90.5 | 83.4 | 0.987 | 103.0 | 22.0 | 42.0 / 1.0 | 54,481 |
| EXC | 98.64 (81.0) | 85.9 | 76.1 | 0.981 | 94.0 | 35.0 | 37.0 / 0 | 55,063 |
| **PROP** | **99.46 (32.0)** | 94.0 | 89.5 | 0.993 | 108.0 | 13.0 | 63.0 / 0 | 55,165 |

MAST difference in points, PROP less each, with its 95% interval:

| PROP less | All 96 cases | Better / worse / equal | Seeds 82-86 (80 cases) | Residential (48) | Microgrid (48) |
|---|---|---|---|---|---|
| RAND-H | +0.45 [+0.21, +0.72] | 28 / 8 / 60 | +0.46 [+0.18, +0.79] | +0.10 [-0.20, +0.45] | +0.79 [+0.45, +1.14] |
| RAND-F | +0.42 [+0.06, +0.91] | 21 / 7 / 68 | +0.44 [+0.01, +1.02] | +0.17 [-0.29, +0.66] | +0.67 [+0.17, +1.34] |
| EXC | +0.82 [+0.30, +1.39] | 24 / 3 / 69 | +0.86 [+0.26, +1.53] | +0.33 [-0.10, +0.84] | +1.31 [+0.56, +2.19] |
| No orders | +1.54 [+0.92, +2.24] | 31 / 2 / 63 | +1.57 [+0.86, +2.36] | +0.23 [-0.09, +0.70] | +2.84 [+1.76, +4.08] |

- **Weakest comparison: RAND-F.** Its interval only just clears 0. The sign test over cases gives p 0.013, but over the 24 groups p 0.12 (11 better, 4 worse). For RAND-H the group test gives p 0.019, for EXC p 0.007.
- **Meters misplaced, residential / microgrid:** no orders 24.0 / 100.0, RAND-H 20.0 / 38.6, RAND-F 22.0 / 35.0, EXC 27.0 / 54.0, PROP 17.0 / 15.0 (of 2,988 each).
- **Largest cases against PROP:** A2p_1 of seed 83 (PROP 6 meters, RAND-F 2.5, RAND-H 3.4) and A2p_0 of seed 86 (PROP 4, EXC 0, RAND-F 1.5, RAND-H 2.4), M2p_0 of seed 86 (PROP 3, EXC 0).
- **Spending matches.** Middle ratio to PROP: RAND-H 0.999, RAND-F 0.997, EXC 1.000. Below 0.95 are 11 of 480 RAND-H days and 10 of 192 RAND-F days (least 0.789 and 0.801). Leaving out the cases without matched spending changes little: RAND-H +0.47 [+0.23, +0.75], RAND-F +0.45 [+0.07, +0.97].
- **Wrong certificates** (average number per repeat): RAND-H 0.6, RAND-F 1.0, none for EXC, PROP and no orders.
- **Most customers in one hour:** RAND-H 28, RAND-F 28, EXC 34, PROP 24.
- **Solver** (all repeats counted): stopped before proof were 4 of 24,068 topology problems for RAND-H, 3 of 9,809 for RAND-F, 4 of 5,052 for EXC, 12 of 5,675 without orders, none of 4,346 for PROP.

PROP and EXC were run once per case. These are development cases, not independent confirmation.
