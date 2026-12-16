# R4 report: zero margin at the day's end

96 fixed day ends (VAL0's days, dev seeds 81-86), the five arms of the pre-registration (notes 30323f5). Run on the
server 2026-12-16 09:30-12:02 UTC (`leader_fixed.py --r4 --certs`, code d8cae77); rows copied 12:52 UTC, md5 equal.
A recommendation only; nothing is adopted.

## Summary

1. **Reproduction: 96 of 96 pass (a), (b) and (c).** All 28 rivals that the logs show below the leader were rebuilt,
   including N0_1 s81, which failed (b) on the PC smoke. No case is excluded.
2. **MAST (first):** B (VAL0) 98.6% (5894/5976). B3 +1 (1 better, 0 worse). R4-A -4 (4 better, 3 worse),
   comparable. R4-B and R4-C -25 (5 better, 6 worse), **not comparable** (exact trees -4, false lines +5).
3. **The recorded rule:** R4-C is not better than B, so the arm better than B with the largest net MAST is
   recommended: **B3** (both trees polished at 10^-3). This repeats R2's B3 reading, on the same single case
   (M2p_1 s84, +1 meter).
4. **What it says about the m principle** (zero margin for estimation, m for evidence decisions):
   - ③ the polish (moving meters within a fixed structure): zero margin is fine (B3).
   - ① the final leader check at 0: comparable, not better. It gains on a flip, a meter move, an added line and a
     new line at a narrow node (+17), and loses on new lines at the root, a node with 12-13 children (-21).
   - ② the end climb at 10^-3: harmful. All 6 losses add a false line at a wide node (9-13 children) for an H gain of
     only 0.16-3.47, below m. The climb's new-line rivals do not pay Algorithm 1's wide-node price
     (M_THEORY.md 5.2 d), so for structural changes m stands in for the missing complexity price.
   - Once ② runs at 10^-3, ① changes nothing: R4-B's trees equal R4-C's in all 96 cases.
5. **Post hoc, not pre-registered** (found on these 96 day ends, so they cannot test it): of R4-C's changed trees,
   the 2 that beat B's tree by m or more both gained (+21, +5). The 9 that beat it by less than m lost 51 net
   (6 worse). "Climb at 10^-3, but accept a different tree only if it beats B's by m" would give +26 here. It
   matches the principle (zero for search, m for the decision), but it needs its own pre-registered test on other
   day ends.
6. **Certificates (apart):** 53 in every arm; 0 wrong in the full check of every tree that differs from the logged one.
7. **Solver check:** R4-C's climbs solved 394 node MIQPs to proof and stopped 30. 6 of its 11 MAST differences have a
   stopped climb solve (relative MIP gaps 0.09-1.6%). Each tree found is scored by a fresh fit, so its H gain is
   exact, but a proved solve might have found another tree.
8. **Time:** R4-C's end climb costs 287 s per day end (mean); B's ending costs nothing extra.

---


## Reproduction

- (a) refit and own end: 96 of 96; (b) rivals below the leader rebuilt: 96; (c) end climb: 96
- cases with a logged rival below the leader: 28
- compared: 96 cases

## The arms (MAST first)

| arm | MAST | net vs B | better / worse / equal | right paths | behind cabinets | cabinet lines | false lines | exact | certified | wrong (rows') | wrong (full check) |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B | 98.6% (5894/5976) | +0 | 0 / 0 / 96 | 92.8% | 87.4% | 107/120 | 14 | 74 | 53 | 0 | 0 (+84 logged trees: the rows' check) |
| B3 | 98.6% (5895/5976) | +1 | 1 / 0 / 95 | 92.8% | 87.4% | 107/120 | 14 | 74 | 53 | 0 | 0 (+84 logged trees: the rows' check) |
| R4A | 98.6% (5890/5976) | -4 | 4 / 3 / 89 | 92.6% | 88.1% | 107/120 | 16 | 73 | 53 | 0 | 0 (+79 logged trees: the rows' check) |
| R4B | 98.2% (5869/5976) | -25 | 5 / 6 / 85 | 91.9% | 88.8% | 108/120 | 19 | 70 | 53 | 0 | 0 (+75 logged trees: the rows' check) |
| R4C | 98.2% (5869/5976) | -25 | 5 / 6 / 85 | 91.9% | 88.8% | 108/120 | 19 | 70 | 53 | 0 | 0 (+75 logged trees: the rows' check) |

## Against B (R1's rule)

- B3: comparable; BETTER (net +1, 1 better, 0 worse)
- R4A: comparable; not better (net -4, 4 better, 3 worse)
- R4B: NOT comparable (exact >= -2; false lines <= +3); not better (net -25, 5 better, 6 worse)
- R4C: NOT comparable (exact >= -2; false lines <= +3); not better (net -25, 5 better, 6 worse)

Recorded rule: R4-C recommended if better than B and comparable to each of B3, R4-A and R4-B (the last read against B here; see the pairwise table below for R4-C against each).
- the better arm with the largest net MAST: B3

## R4-C against each other arm (MAST)

- R4-C vs B: net -25, better 5, worse 6
- R4-C vs B3: net -26, better 5, worse 6
- R4-C vs R4A: net -21, better 2, worse 3
- R4-C vs R4B: net +0, better 0, worse 0

## Cases where the arms differ (MAST kept; the step; false lines added against the reference)

- A2p_1_n74_s83 (n 74): B 68 (L; check T; climb -; polish -); B3 68 (L; check T; climb -; polish -); R4A 70 (L; check add 71 72 73; climb -; polish -); R4B 70 (L; check T; climb moved; polish -); R4C 70 (L; check add 71 72 73; climb -; polish -)
- A2p_1_n74_s84 (n 74): B 52 (L; check T; climb -; polish -); B3 52 (L; check T; climb -; polish -); R4A 52 (L; check T; climb -; polish -); R4B 73 (L; check T; climb moved, stopped 1; polish -; false+ 30m/7k,23m/7k); R4C 73 (L; check T; climb moved, stopped 1; polish -; false+ 30m/7k,23m/7k)
- M0_0_n55_s83 (n 55): B 55 (L; check T; climb -; polish -); B3 55 (L; check T; climb -; polish -); R4A 55 (L; check T; climb -; polish -); R4B 32 (L; check T; climb moved, stopped 2; polish -; false+ 28m/9k); R4C 32 (L; check T; climb moved, stopped 2; polish -; false+ 28m/9k)
- M0_0_n55_s84 (n 55): B 55 (L; check T; climb -; polish -); B3 55 (L; check T; climb -; polish -); R4A 49 (L; check new at root; climb -, stopped 1; polish -; false+ 11m/13k); R4B 49 (L; check T; climb moved, stopped 1; polish -; false+ 11m/13k); R4C 49 (L; check new at root; climb -, stopped 1; polish -; false+ 11m/13k)
- M0_1_n55_s81 (n 55): B 55 (L; check T; climb -; polish -); B3 55 (L; check T; climb -; polish -); R4A 55 (L; check T; climb -; polish -); R4B 41 (L; check T; climb moved, stopped 2; polish -; false+ 19m/11k); R4C 41 (L; check T; climb moved, stopped 2; polish -; false+ 19m/11k)
- M2p_1_n74_s83 (n 74): B 62 (N; check T; climb -; polish -); B3 62 (N; check T; climb -; polish -); R4A 74 (L; check L26 flip 8; climb -; polish -); R4B 74 (L; check T; climb moved; polish -); R4C 74 (L; check L26 flip 8; climb -; polish -)
- M2p_1_n74_s84 (n 74): B 68 (L; check T; climb -; polish -); B3 69 (L; check T; climb -; polish moved; false+ 18m/8k,34m/8k); R4A 69 (L; check L26 meter 28; climb -; polish -; false+ 18m/8k,34m/8k); R4B 73 (L; check T; climb moved; polish -; false+ 30m/8k); R4C 73 (L; check L26 meter 28; climb moved; polish -; false+ 30m/8k)
- M2s_1_n68_s84 (n 68): B 66 (L; check T; climb -; polish -); B3 66 (L; check T; climb -; polish -); R4A 68 (L; check new at L22; climb -; polish -); R4B 68 (L; check T; climb moved; polish -); R4C 68 (L; check new at L22; climb -; polish -)
- N0_0_n55_s83 (n 55): B 55 (L; check T; climb -; polish -); B3 55 (L; check T; climb -; polish -); R4A 55 (L; check T; climb -; polish -); R4B 46 (L; check T; climb moved, stopped 2; polish -; false+ 14m/13k); R4C 46 (L; check T; climb moved, stopped 2; polish -; false+ 14m/13k)
- N0_0_n55_s84 (n 55): B 55 (L; check T; climb -; polish -); B3 55 (L; check T; climb -; polish -); R4A 49 (L; check new at root; climb -; polish -; false+ 11m/13k); R4B 49 (L; check T; climb moved; polish -; false+ 11m/13k); R4C 49 (L; check new at root; climb -; polish -; false+ 11m/13k)
- N0_1_n55_s81 (n 55): B 55 (L; check T; climb -; polish -); B3 55 (L; check T; climb -; polish -); R4A 46 (L; check new at root; climb -, stopped 1; polish moved; false+ 14m/12k); R4B 46 (L; check T; climb moved, stopped 2; polish -; false+ 14m/12k); R4C 46 (L; check new at root; climb moved, stopped 1; polish -; false+ 14m/12k)

## Post hoc (not pre-registered): each changed tree's H against B's final tree

| case | arm | MAST vs B | H vs B | the step | stopped climb solves (MIP gaps) |
| --- | --- | ---: | ---: | --- | --- |
| A2p_1_n74_s83 | R4A | +2 | -2.49 | add 71 72 73 | - |
| A2p_1_n74_s83 | R4C | +2 | -2.49 | add 71 72 73 | - |
| A2p_1_n74_s84 | R4C | +21 | -27.89 | T; climb moved | [0.016284] |
| M0_0_n55_s83 | R4C | -23 | -0.80 | T; climb moved | [0.003747, 0.004184] |
| M0_0_n55_s84 | R4A | -6 | -3.47 | new at root | [0.001485] |
| M0_0_n55_s84 | R4C | -6 | -3.47 | new at root | [0.000913] |
| M0_1_n55_s81 | R4C | -14 | -1.96 | T; climb moved | [0.003453, 0.003387] |
| M2p_1_n74_s83 | R4A | +12 | -0.63 | L26 flip 8 | - |
| M2p_1_n74_s83 | R4C | +12 | -0.63 | L26 flip 8 | - |
| M2p_1_n74_s84 | B3 | +1 | -1.14 | T | - |
| M2p_1_n74_s84 | R4A | +1 | -1.14 | L26 meter 28 | - |
| M2p_1_n74_s84 | R4C | +5 | -8.55 | L26 meter 28; climb moved | - |
| M2s_1_n68_s84 | R4A | +2 | -0.24 | new at L22 | - |
| M2s_1_n68_s84 | R4C | +2 | -0.24 | new at L22 | - |
| N0_0_n55_s83 | R4C | -9 | -0.16 | T; climb moved | [0.004602, 0.003747] |
| N0_0_n55_s84 | R4A | -6 | -2.92 | new at root | - |
| N0_0_n55_s84 | R4C | -6 | -2.92 | new at root | - |
| N0_1_n55_s81 | R4A | -9 | -1.78 | new at root | [0.001083] |
| N0_1_n55_s81 | R4C | -9 | -1.78 | new at root; climb moved | [0.002468] |

Split by the H gain (R4-B's trees equal R4-C's in every case):
- B3: gain below m = 4.6: 1 trees, MAST net +1, 0 worse; gain of m or more: 0 trees, MAST net +0, 0 worse
- R4A: gain below m = 4.6: 7 trees, MAST net -4, 3 worse; gain of m or more: 0 trees, MAST net +0, 0 worse
- R4B: gain below m = 4.6: 9 trees, MAST net -51, 6 worse; gain of m or more: 2 trees, MAST net +26, 0 worse
- R4C: gain below m = 4.6: 9 trees, MAST net -51, 6 worse; gain of m or more: 2 trees, MAST net +26, 0 worse

## Day-end time and the solver check

- the logged end climb redone (check c): mean 240 s over 96 cases
- B: own climbs 0, 0 s mean; node MIQPs 0 proved, 0 stopped; MAST differences from B with a stopped climb solve: 0
- B3: own climbs 0, 0 s mean; node MIQPs 0 proved, 0 stopped; MAST differences from B with a stopped climb solve: 0
- R4A: own climbs 28, 306 s mean; node MIQPs 127 proved, 5 stopped; MAST differences from B with a stopped climb solve: 2
- R4B: own climbs 96, 332 s mean; node MIQPs 452 proved, 30 stopped; MAST differences from B with a stopped climb solve: 6
- R4C: own climbs 96, 287 s mean; node MIQPs 394 proved, 30 stopped; MAST differences from B with a stopped climb solve: 6
- record seconds: mean 1248 s per day end
