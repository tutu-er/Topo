# BMK81: the spending benchmarks with the adopted probing settings, seed 81

Written 2026-12-28, before any run. **Launched 2026-12-28 05:15:48 UTC on the user's "Yes, start it".** Development evidence only: seed 81, 16 cases (8 residential, 8 microgrid, 996 meters). No freeze or tag; seeds 93-94 stay untouched.

## Question

With the adopted settings (power limit round(0.2 N) kW, no limit on customers, no budgets), does PROP's choice of customers still give better trees than spending the same money without looking at the open questions?

## Runs

| Benchmark | Repeats | Same as PROP's day | What it chooses |
|---|---|---|---|
| RAND-H | 5 | hours and spending in each hour | random customers and directions |
| RAND-F | 2 | spending of the day | random hours, customers and directions |
| EXC | 1 | hours and spending in each hour | the most power for the money |

That is 8 days a case, 128 days: the same rules and repeats as the earlier comparison (P1.3). PROP is not run again. Its 16 days with the new settings (group CLN81) give the spending plans, 9,469 CNY in 372 order hours. The day without orders is the stored one, because it does not depend on these settings.

**Kept equal to PROP's day:** the start after 5 passive days, demand, noise, customers' offers, power limit, transformer and voltage limits, and the final identification. Every day is checked for this (start, demand and noise compared with PROP's day; offers, limits and payments; spending never above the plan; false certificates).

**Order:** six days first (A1_0 and M1_0, one for each benchmark). The other 122 start only when these six have passed.

## Reading, fixed now

1. **Valid** only if every check passes.
2. **Spending is matched** if the middle (median) ratio of benchmark to PROP spending is at least 0.95 for RAND-H and for RAND-F. If it is not, it is reported as it is and the user decides; the benchmarks are not tuned.
3. **Main result:** MAST accuracy, PROP less each benchmark, repeats averaged within a case first. Residential and microgrid cases are also shown apart, and again on only the cases with matched spending.
4. If a benchmark misplaces at least 3 meters fewer than PROP over the 16 cases, its causes are studied before any other run.
5. Otherwise, with matched spending, seeds 82-86 (640 days) are worth asking for.

Also reported: right path, behind cabinets, F1, cabinet lines, false lines, certificates, spending, most customers in an hour, why orders stopped, stopped solves.

**What seed 81 cannot show.** The day without orders already leaves only 1 of 498 residential meters wrong, so no method can show a gain there. With 16 cases a difference will probably not be significant. This is a check of the setup and a first look; the comparison for the paper needs seeds 82-86.

For orientation, the old settings on the same 16 cases misplaced 2.0 meters (PROP), 8.4 (RAND-H), 7.5 (RAND-F), 7.0 (EXC) and 16 (no orders).

## Cost

About 123 core-hours by PROP's own times; at most 2.1 GB a job. Beside the running LONG jobs (15 cores busy at 05:14 UTC) about 3.5 to 4.5 hours. LONG keeps the first right to free cores. LONG is expected to hold the server until 15:30-18:00 UTC on 2026-12-28, so a start before about 11:00 UTC adds little or no server time. After that the server has stopped, and a start needs the user's separate yes.

If seeds 82-86 follow: 640 days, about 770 core-hours, 14 to 17 hours on the whole server.

## Files and checks done on the PC

bm_job.py (one day; final check), bm_server.sh (checks, then launch), bm_read.py (the reading). Code: ~/Topo_CLn at d10a7409, whose 1,228 tests passed on the server on 2026-12-28. Nothing in PROP's or the benchmarks' code changes.

- The plan file has 128 different jobs. All 128 spending plans were built from PROP's 16 days, none refused.
- The settings check passes for all three benchmarks.
- The steps of one day were listed in the right order with stand-ins. No benchmark day was computed on the PC; the six first days are the real test.
- The reader, run on the stored days with the old settings, gives P1.3's published seed-81 numbers.

## Result, 2026-12-28

Finished 09:50:18 UTC. All 128 days passed every check; copied with equal checksums. **Reading by the fixed rule: spending matched, no benchmark ahead of PROP; seeds 82-86 are worth asking for.**

| Method | MAST % (meters misplaced) | Right path % | Behind cabinets % | F1 | Cabinet lines | False lines | Certified: correct / wrong | Settled, CNY |
|---|---|---|---|---|---|---|---|---|
| No orders | 98.39 (16.0 of 996) | 87.1 | 77.9 | 0.981 | 16.0 of 20 | 4.0 | 5.0 / 0 | 0 |
| RAND-H | 99.42 (5.8) | 94.4 | 90.3 | 0.991 | 18.6 | 1.4 | 5.2 / 0.2 | 9,367 |
| RAND-F | 99.50 (5.0) | 94.5 | 90.7 | 0.992 | 18.5 | 1.5 | 5.0 / 0 | 9,292 |
| EXC | 99.20 (8.0) | 90.0 | 82.6 | 0.986 | 17.0 | 3.0 | 5.0 / 0 | 9,456 |
| **PROP** | **99.80 (2.0)** | 99.5 | 99.1 | 0.997 | 20.0 | 1.0 | 9.0 / 0 | 9,469 |

Repeats are averaged within a case first.

- **Difference in MAST, PROP less each:** RAND-H +0.38 points [+0.09, +0.85], 5 cases better, 1 worse, 10 equal; RAND-F +0.30 [+0.10, +0.56], 4 / 1 / 11; EXC +0.60 [-0.20, +1.39], 4 / 1 / 11; no orders +1.41 [+0.41, +2.38], 4 / 0 / 12. None is significant by the paired test (p 0.12 to 0.38).
- **All of it comes from the microgrid cases:** 1.0 of 498 meters misplaced by PROP, 4.8 by RAND-H, 4.0 by RAND-F, 7.0 by EXC, 15.0 without orders. In the residential cases every method misplaces the same single meter.
- **The one worse case is M2s_1:** PROP misplaces 1 meter; RAND-H 0.2, RAND-F 0.5, EXC 0.
- **Spending matches.** Middle ratio to PROP: RAND-H 0.999, RAND-F 0.998, EXC 1.000; 5 of 128 days are below 0.95, the least 0.929. On matched cases only: RAND-H the same, RAND-F +0.38 [+0.12, +0.61].
- **Wrong certificate:** one, in one of the 80 RAND-H days (M2p_0, repeat 5). None for the others.
- **Solver** (all repeats counted): stopped before proof were 1 of 1,667 topology problems for RAND-F, 1 of 882 for EXC, 2 of 978 without orders, none of 4,116 for RAND-H and none of 741 for PROP.

Reader: after this plan was written the project moved to one definition of a certificate count (`../certificates/`), and its functions now need the day's own row. One argument was added in bm_read.py and cl_read.py; no rule and no accuracy measure changed. The comparison on seeds 82-86 (section 5 of the review), read again, gives the same numbers.
