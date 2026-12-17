# R4-W report: the end climb at 10^-3 with Algorithm 1's wide-node price

96 fixed day ends (VAL0's days, dev seeds 81-86), the same as R4's. B, B3, R4-C and R4-W were run together (pre-registered
2026-12-16 13:28 UTC, notes 04af4c6). Server run 2026-12-16 15:08-17:37 UTC (`leader_fixed.py --r4 --certs`, code
576d7e3, scheduler phaseR2b.sh). Rows copied 2026-12-17 02:05 UTC; md5 equal. This is a recommendation only; nothing is
adopted, and VAL0 is unchanged.

## Summary

1. **Reproduction: 96 of 96 pass (a), (b), (c) and (d).** R4-C's trees equal R4's records in all 96 cases, so the
   solver noise between the two runs is zero.
2. **MAST (first):**

   | arm | MAST | net vs B | better / worse |
   | --- | --- | --- | --- |
   | B (VAL0) | 98.6% (5894/5976) | | |
   | B3 | | +1 | 1 / 0 |
   | R4-C | | -25 | 5 / 6 |
   | **R4-W** | **98.9% (5913/5976)** | **+19** | **3 / 0** |

   R4-W is comparable to B, B3 and R4-C by R1's criteria:
   - exact trees 75 (B 74);
   - false lines 12 (B 14);
   - against B3: net +18 (3 better, 0 worse);
   - against R4-C: net +44 (6 better, 2 worse).
3. **The recorded rule:** R4-W is comparable to B3, with net MAST +18 (at least 0) against it, so **R4-W is recommended
   in place of B3**.
4. **Where the gains come from:**
   - All three come from ①, the final leader check at margin 0:
     - M2p_1 s83, a meter flip at L26: +12;
     - M2p_1 s84, a meter move at L26, then the climb's flips: +5;
     - A2p_1 s83, three meters added to a line: +2.
   - R4-A (① at 0, climb at m) took the same ① steps in R4's run (+12, +2, +1).
5. **What the price does:** it kept 8 plain-H moves out of R4-W's climbs (plain H gains 0.16-3.47; prices 4.2-5.5) and
   took 4 removals.
   - **R4-C's 6 losses are all accounted for:**
     - In 3 (M0_0 s83, M0_1 s81, N0_0 s83), R4-C's climb added a false line at the root (plain gains 0.16-1.96). The
       price (5.5) kept it out.
     - In 3 (M0_0 s84, N0_0 s84, N0_1 s81), ① at 0 (unpriced) let in a new line at the root. R4-C's and R4-A's
       climbs kept it. R4-W's priced climb removed it, because the price credited (5.5) was more than the H lost
       (1.8-3.5).
   - **The 4th removal** costs 2 meters (M2s_1 s84). There ① let in a new line at L22, and the removed line had only
     0.24 of H behind it.
   - **R4-W gives up R4-C's +21 on A2p_1 s84.** There the plain climb's new line at L26 (gain 2.85, price 5.2) came
     with 21 meters fixed and 2 false lines; this is the case the deferred post-hoc rule would keep.
   - **R4-W against R4-A** on these day ends: net +23 (4 better, 1 worse). R4-A comes from R4's run, not this one.
6. **The treatment, as run:**
   - Evidence threshold: about zero everywhere (① at margin 0; ② and ③ at 10^-3).
   - Structural complexity: Algorithm 1's price, but in ② only. ① and ③ are unpriced. ③ is unpriced in
     Algorithm 1 as well (polish moves meters only).
   - ① is the one place left where a structure change is unpriced. In these 96 day ends, each new wide-node line it
     let in (4) was removed again by ②.
7. **Certificates (apart):** 53 in every arm; 0 wrong in the full check of every tree that differs from the logged one.
8. **Solver check:**
   - R4-W's climbs: 387 node MIQPs proved, 27 stopped.
   - None of R4-W's MAST differences from B has a stopped climb solve. 5 of R4-C's have one.
9. **Time:** R4-W's end climb costs 279 s per day end (mean); R4-C's costs 287 s.
10. **Limits:**
    - These are the 96 day ends on which R4 found the wide-node losses that motivated R4-W, so R4-W is not tested
      out of sample here.
    - Of the +19, 12 come from one case.
    - The price itself is Algorithm 1's, with nothing fitted to these rows.

---

# R4: the day-end arms on 96 fixed day ends (r4w_s8186.json)

## Reproduction

- (a) refit and own end: 96 of 96; (b) rivals below the leader rebuilt: 96; (c) end climb: 96; (d) the check at m redone: 96
- cases with a logged rival below the leader: 28
- compared: 96 cases

## The arms (MAST first)

| arm | MAST | net vs B | better / worse / equal | right paths | behind cabinets | cabinet lines | false lines | exact | certified | wrong (rows') | wrong (full check) |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B | 98.6% (5894/5976) | +0 | 0 / 0 / 96 | 92.8% | 87.4% | 107/120 | 14 | 74 | 53 | 0 | 0 (+84 logged trees: the rows' check) |
| B3 | 98.6% (5895/5976) | +1 | 1 / 0 / 95 | 92.8% | 87.4% | 107/120 | 14 | 74 | 53 | 0 | 0 (+84 logged trees: the rows' check) |
| R4C | 98.2% (5869/5976) | -25 | 5 / 6 / 85 | 91.9% | 88.8% | 108/120 | 19 | 70 | 53 | 0 | 0 (+75 logged trees: the rows' check) |
| R4W | 98.9% (5913/5976) | +19 | 3 / 0 / 93 | 93.5% | 88.7% | 108/120 | 12 | 75 | 53 | 0 | 0 (+83 logged trees: the rows' check) |

## Against B (R1's rule)

- B3: comparable; BETTER (net +1, 1 better, 0 worse)
- R4C: NOT comparable (exact >= -2; false lines <= +3); not better (net -25, 5 better, 6 worse)
- R4W: comparable; BETTER (net +19, 3 better, 0 worse)

## R4-W against B, B3 and R4-C (R1's criteria, each as the reference)

- R4-W vs B: comparable; BETTER (net +19, 3 better, 0 worse)
- R4-W vs B3: comparable; BETTER (net +18, 3 better, 0 worse)
- R4-W vs R4C: comparable; BETTER (net +44, 6 better, 2 worse)

Recorded rule: R4-W in place of B3 when comparable to B3 with net MAST >= 0 against it: **R4-W recommended** (comparable True, net +18).

The price in R4-W's climbs: 115 passes; a plain-H move the price kept out: 8; moves taken that removed priced lines (credited): 4.

Solver noise: R4-C's trees in this run equal R4's records in 96 of 96 cases

## R4-C against each other arm (MAST)

- R4-C vs B: net -25, better 5, worse 6
- R4-C vs B3: net -26, better 5, worse 6
- R4-C vs R4W: net -44, better 2, worse 6

## Cases where the arms differ (MAST kept; the step; false lines added against the reference)

- A2p_1_n74_s83 (n 74): B 68 (L; check T; climb -; polish -); B3 68 (L; check T; climb -; polish -); R4C 70 (L; check add 71 72 73; climb -; polish -); R4W 70 (L; check add 71 72 73; climb -; polish -)
- A2p_1_n74_s84 (n 74): B 52 (L; check T; climb -; polish -); B3 52 (L; check T; climb -; polish -); R4C 73 (L; check T; climb moved, stopped 2; polish -; false+ 30m/7k,23m/7k); R4W 52 (L; check T; climb -, stopped 1; polish -)
- M0_0_n55_s83 (n 55): B 55 (L; check T; climb -; polish -); B3 55 (L; check T; climb -; polish -); R4C 32 (L; check T; climb moved, stopped 2; polish -; false+ 28m/9k); R4W 55 (L; check T; climb -, stopped 1; polish -)
- M0_0_n55_s84 (n 55): B 55 (L; check T; climb -; polish -); B3 55 (L; check T; climb -; polish -); R4C 49 (L; check new at root; climb -; polish -; false+ 11m/13k); R4W 55 (L; check new at root; climb moved; polish -)
- M0_1_n55_s81 (n 55): B 55 (L; check T; climb -; polish -); B3 55 (L; check T; climb -; polish -); R4C 41 (L; check T; climb moved, stopped 2; polish -; false+ 19m/11k); R4W 55 (L; check T; climb -, stopped 1; polish -)
- M2p_1_n74_s83 (n 74): B 62 (N; check T; climb -; polish -); B3 62 (N; check T; climb -; polish -); R4C 74 (L; check L26 flip 8; climb -; polish -); R4W 74 (L; check L26 flip 8; climb -; polish -)
- M2p_1_n74_s84 (n 74): B 68 (L; check T; climb -; polish -); B3 69 (L; check T; climb -; polish moved; false+ 18m/8k,34m/8k); R4C 73 (L; check L26 meter 28; climb moved; polish -; false+ 30m/8k); R4W 73 (L; check L26 meter 28; climb moved; polish -; false+ 30m/8k)
- M2s_1_n68_s84 (n 68): B 66 (L; check T; climb -; polish -); B3 66 (L; check T; climb -; polish -); R4C 68 (L; check new at L22; climb -; polish -); R4W 66 (L; check new at L22; climb moved; polish -)
- N0_0_n55_s83 (n 55): B 55 (L; check T; climb -; polish -); B3 55 (L; check T; climb -; polish -); R4C 46 (L; check T; climb moved, stopped 2; polish -; false+ 14m/13k); R4W 55 (L; check T; climb -, stopped 1; polish -)
- N0_0_n55_s84 (n 55): B 55 (L; check T; climb -; polish -); B3 55 (L; check T; climb -; polish -); R4C 49 (L; check new at root; climb -; polish -; false+ 11m/13k); R4W 55 (L; check new at root; climb moved; polish -)
- N0_1_n55_s81 (n 55): B 55 (L; check T; climb -; polish -); B3 55 (L; check T; climb -; polish -); R4C 46 (L; check new at root; climb moved, stopped 1; polish -; false+ 14m/12k); R4W 55 (L; check new at root; climb moved, stopped 2; polish -)

## Day-end time and the solver check

- the logged end climb redone (check c): mean 240 s over 96 cases
- B: own climbs 0, 0 s mean; node MIQPs 0 proved, 0 stopped; MAST differences from B with a stopped climb solve: 0
- B3: own climbs 0, 0 s mean; node MIQPs 0 proved, 0 stopped; MAST differences from B with a stopped climb solve: 0
- R4C: own climbs 96, 287 s mean; node MIQPs 394 proved, 30 stopped; MAST differences from B with a stopped climb solve: 5
- R4W: own climbs 96, 279 s mean; node MIQPs 387 proved, 27 stopped; MAST differences from B with a stopped climb solve: 0
- record seconds: mean 1285 s per day end
