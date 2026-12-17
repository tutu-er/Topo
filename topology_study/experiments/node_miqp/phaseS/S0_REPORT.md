# S0: the dual initialisation 2 x 2 on 96 fixed day ends

## Reproduction and settings

- check (a), the logged T_N's H on the rebuilt model and the row's own final: 96 of 96; VAL0's search settings in the row: 96
- compared: 96 cases (48 A, 48 M); with the references (VAL0 = rule B, B3, R4-W on the same days): 96

## The arms (MAST first)

### All (96 cases; against A)

| arm | MAST | net vs A | better / worse / equal | right paths | behind cabinets | cabinet lines | false lines | exact | certified | wrong (rows') | wrong (full check) |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 98.6% (5895/5976) | +0 | 0 / 0 / 96 | 93.6% | 88.9% | 109/120 | 13 | 78 | 67 | 0 | 0 (+86 logged trees: the rows' check) |
| B | 99.1% (5922/5976) | +27 | 3 / 1 / 92 | 94.8% | 91.4% | 110/120 | 12 | 79 | 67 | 0 | 0 (+89 logged trees: the rows' check) |
| C | 98.8% (5906/5976) | +11 | 2 / 0 / 94 | 94.7% | 90.7% | 109/120 | 11 | 80 | 67 | 0 | 0 (+88 logged trees: the rows' check) |
| D | 99.1% (5922/5976) | +27 | 3 / 1 / 92 | 94.8% | 91.4% | 110/120 | 12 | 79 | 67 | 0 | 0 (+89 logged trees: the rows' check) |
| VAL0 | 99.0% (5919/5976) | +24 | 3 / 2 / 91 | 94.5% | 90.7% | 109/120 | 13 | 79 | 67 | 0 | 0 (+91 logged trees: the rows' check) |
| B3 | 99.1% (5920/5976) | +25 | 3 / 2 / 91 | 94.8% | 91.4% | 110/120 | 12 | 79 | 67 | 0 | 0 (+90 logged trees: the rows' check) |
| R4W | 99.2% (5928/5976) | +33 | 3 / 0 / 93 | 95.0% | 91.4% | 110/120 | 11 | 80 | 67 | 0 | 0 (+88 logged trees: the rows' check) |

### A set (48 cases; against A)

| arm | MAST | net vs A | better / worse / equal | right paths | behind cabinets | cabinet lines | false lines | exact | certified | wrong (rows') | wrong (full check) |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 98.4% (2940/2988) | +0 | 0 / 0 / 48 | 93.0% | 87.8% | 55/60 | 6 | 38 | 32 | 0 | 0 (+40 logged trees: the rows' check) |
| B | 98.8% (2951/2988) | +11 | 2 / 0 / 46 | 95.1% | 91.4% | 55/60 | 4 | 40 | 32 | 0 | 0 (+42 logged trees: the rows' check) |
| C | 98.8% (2951/2988) | +11 | 2 / 0 / 46 | 95.1% | 91.4% | 55/60 | 4 | 40 | 32 | 0 | 0 (+42 logged trees: the rows' check) |
| D | 98.8% (2951/2988) | +11 | 2 / 0 / 46 | 95.1% | 91.4% | 55/60 | 4 | 40 | 32 | 0 | 0 (+42 logged trees: the rows' check) |
| VAL0 | 98.7% (2949/2988) | +9 | 2 / 1 / 45 | 95.1% | 91.4% | 55/60 | 4 | 40 | 32 | 0 | 0 (+43 logged trees: the rows' check) |
| B3 | 98.7% (2949/2988) | +9 | 2 / 1 / 45 | 95.1% | 91.4% | 55/60 | 4 | 40 | 32 | 0 | 0 (+43 logged trees: the rows' check) |
| R4W | 98.8% (2951/2988) | +11 | 2 / 0 / 46 | 95.1% | 91.4% | 55/60 | 4 | 40 | 32 | 0 | 0 (+42 logged trees: the rows' check) |

### M set (48 cases; against A)

| arm | MAST | net vs A | better / worse / equal | right paths | behind cabinets | cabinet lines | false lines | exact | certified | wrong (rows') | wrong (full check) |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 98.9% (2955/2988) | +0 | 0 / 0 / 48 | 94.2% | 90.0% | 54/60 | 7 | 40 | 35 | 0 | 0 (+46 logged trees: the rows' check) |
| B | 99.4% (2971/2988) | +16 | 1 / 1 / 46 | 94.6% | 91.4% | 55/60 | 8 | 39 | 35 | 0 | 0 (+47 logged trees: the rows' check) |
| C | 98.9% (2955/2988) | +0 | 0 / 0 / 48 | 94.2% | 90.0% | 54/60 | 7 | 40 | 35 | 0 | 0 (+46 logged trees: the rows' check) |
| D | 99.4% (2971/2988) | +16 | 1 / 1 / 46 | 94.6% | 91.4% | 55/60 | 8 | 39 | 35 | 0 | 0 (+47 logged trees: the rows' check) |
| VAL0 | 99.4% (2970/2988) | +15 | 1 / 1 / 46 | 93.8% | 90.0% | 54/60 | 9 | 39 | 35 | 0 | 0 (+48 logged trees: the rows' check) |
| B3 | 99.4% (2971/2988) | +16 | 1 / 1 / 46 | 94.6% | 91.4% | 55/60 | 8 | 39 | 35 | 0 | 0 (+47 logged trees: the rows' check) |
| R4W | 99.6% (2977/2988) | +22 | 1 / 0 / 47 | 94.9% | 91.4% | 55/60 | 7 | 40 | 35 | 0 | 0 (+46 logged trees: the rows' check) |

## The registered comparisons (R1's criteria, pooled)

- B vs A (the second start): comparable; BETTER (net +27, 3 better / 1 worse / 92 equal); seconds 978 vs 768 mean (1.27 x)
- C vs A (every-pass re-selection, one start): comparable; BETTER (net +11, 2 better / 0 worse / 94 equal); seconds 792 vs 768 mean (1.03 x)
- D vs B (every-pass re-selection, two starts): comparable; not better (net +0, 0 better / 0 worse / 96 equal); seconds 1027 vs 978 mean (1.05 x)
- A vs VAL0: NOT comparable (behind cabinets >= -1 pt); not better (net -24, 2 / 3 / 91)
- A vs B3: NOT comparable (right paths >= -1 pt; behind cabinets >= -1 pt); not better (net -25, 2 / 3 / 91)
- A vs R4W: NOT comparable (MAST net >= -0.5%; worse <= better + 2; right paths >= -1 pt; behind cabinets >= -1 pt); not better (net -33, 0 / 3 / 93)
- B vs VAL0: comparable; BETTER (net +3, 2 / 0 / 94)
- B vs B3: comparable; BETTER (net +2, 1 / 0 / 95)
- B vs R4W: comparable; not better (net -6, 0 / 1 / 95)
- C vs VAL0: comparable; not better (net -13, 2 / 1 / 93)
- C vs B3: comparable; not better (net -14, 2 / 1 / 93)
- C vs R4W: comparable; not better (net -22, 0 / 1 / 95)
- D vs VAL0: comparable; BETTER (net +3, 2 / 0 / 94)
- D vs B3: comparable; BETTER (net +2, 1 / 0 / 95)
- D vs R4W: comparable; not better (net -6, 0 / 1 / 95)

## The two starts

- re-selection cond: T_L^0 = T_N^0 at the start in 19 cases; identical refined trees in 83 of 96; different in 13 (within 10⁻³ H: 0); T_L's path kept (strictly lower H) in 4, T_N's in 9
  - A1_0_n52_s82: H_N 3681.187, H_L 3682.509 -> N; MAST T_N path 52, T_L path 49 of 52 (kept the more accurate)
  - A1_0_n52_s86: H_N 3740.309, H_L 3737.63 -> L; MAST T_N path 45, T_L path 52 of 52 (kept the more accurate)
  - A2p_0_n74_s81: H_N 5490.87, H_L 5499.557 -> N; MAST T_N path 74, T_L path 73 of 74 (kept the more accurate)
  - A2s2_0_n68_s81: H_N 4898.468, H_L 4895.101 -> L; MAST T_N path 64, T_L path 68 of 68 (kept the more accurate)
  - A2s2_0_n68_s86: H_N 4852.494, H_L 4856.927 -> N; MAST T_N path 68, T_L path 62 of 68 (kept the more accurate)
  - M0_0_n55_s82: H_N 4033.553, H_L 4033.714 -> N; MAST T_N path 55, T_L path 22 of 55 (kept the more accurate)
  - M0_0_n55_s84: H_N 4024.359, H_L 4020.197 -> L; MAST T_N path 55, T_L path 49 of 55 (kept the LESS accurate)
  - M1_0_n52_s84: H_N 3763.158, H_L 3765.299 -> N; MAST T_N path 51, T_L path 50 of 52 (kept the more accurate)
  - M1_0_n52_s86: H_N 3735.727, H_L 3739.0 -> N; MAST T_N path 52, T_L path 41 of 52 (kept the more accurate)
  - M2p_1_n74_s84: H_N 5436.818, H_L 5414.073 -> L; MAST T_N path 51, T_L path 73 of 74 (kept the more accurate)
  - M2p_1_n74_s86: H_N 5359.526, H_L 5375.278 -> N; MAST T_N path 74, T_L path 67 of 74 (kept the more accurate)
  - M2s_1_n68_s81: H_N 4980.039, H_L 4982.374 -> N; MAST T_N path 68, T_L path 61 of 68 (kept the more accurate)
  - M2s_1_n68_s86: H_N 4891.789, H_L 4895.907 -> N; MAST T_N path 68, T_L path 65 of 68 (kept the more accurate)
  - T_L^0 has lines outside the vote pool in 77 cases

- re-selection every: T_L^0 = T_N^0 at the start in 19 cases; identical refined trees in 90 of 96; different in 6 (within 10⁻³ H: 0); T_L's path kept (strictly lower H) in 2, T_N's in 4
  - A1_0_n52_s82: H_N 3681.187, H_L 3682.509 -> N; MAST T_N path 52, T_L path 49 of 52 (kept the more accurate)
  - A2p_0_n74_s81: H_N 5490.87, H_L 5499.557 -> N; MAST T_N path 74, T_L path 73 of 74 (kept the more accurate)
  - M0_0_n55_s84: H_N 4024.359, H_L 4020.197 -> L; MAST T_N path 55, T_L path 49 of 55 (kept the LESS accurate)
  - M1_0_n52_s84: H_N 3763.158, H_L 3765.299 -> N; MAST T_N path 51, T_L path 50 of 52 (kept the more accurate)
  - M2p_1_n74_s84: H_N 5436.818, H_L 5414.073 -> L; MAST T_N path 51, T_L path 73 of 74 (kept the more accurate)
  - M2p_1_n74_s86: H_N 5359.526, H_L 5375.278 -> N; MAST T_N path 74, T_L path 67 of 74 (kept the more accurate)
  - T_L^0 has lines outside the vote pool in 77 cases

## Re-selection in every pass, and the single-line deletions left

- loops with re-selection cond: redundant lines removed (re-selections in passes that added none) 0 in 0 loops of 173
- loops with re-selection every: redundant lines removed (re-selections in passes that added none) 7 in 7 loops of 173
- A: trees with a profitable single-line deletion above 10⁻³ H: plain 2 (2 lines; the largest -3.366 H), with the wide-node refund 4 (4 lines)
- B: trees with a profitable single-line deletion above 10⁻³ H: plain 0 (0 lines; the largest 2.141 H), with the wide-node refund 3 (3 lines)
- C: trees with a profitable single-line deletion above 10⁻³ H: plain 0 (0 lines; the largest 2.141 H), with the wide-node refund 2 (2 lines)
- D: trees with a profitable single-line deletion above 10⁻³ H: plain 0 (0 lines; the largest 2.141 H), with the wide-node refund 3 (3 lines)
- logged: trees with a profitable single-line deletion above 10⁻³ H: plain 1 (1 lines; the largest -4.527 H), with the wide-node refund 4 (4 lines)

## Algorithm 1's loop: passes and stop reasons (limit 8 passes)

| path | re-selection | loops | passes: distribution | mean | max | at the limit | stop reasons |
| --- | --- | ---: | --- | ---: | ---: | ---: | --- |
| T_N^0 | every | 96 | 1: 20, 2: 72, 3: 4 | 1.83 | 3 | 0 | stable 96 |
| T_L^0 | every | 77 | 1: 55, 2: 18, 3: 4 | 1.34 | 3 | 0 | stable 77 |
| T_N^0 | cond | 96 | 1: 20, 2: 74, 3: 2 | 1.81 | 3 | 0 | stable 96 |
| T_L^0 | cond | 77 | 1: 57, 2: 16, 3: 4 | 1.31 | 3 | 0 | stable 77 |

(A pass that leaves the tree unchanged ends the loop and is counted: a loop that changes the tree in k passes runs k + 1. T_L^0 loops equal to T_N^0 at the start are not run twice and not counted.)

## Time and solver status

- N path, re-selection cond: 96 loops, 532 s mean, 1894 max; passes 1.8 mean; stopped at the pass limit 0; node MIQPs 2569 proved / 25 stopped; re-selection MIQPs 76 (0 not optimal)
- L path, re-selection cond: 77 loops, 262 s mean, 912 max; passes 1.3 mean; stopped at the pass limit 0; node MIQPs 1363 proved / 2 stopped; re-selection MIQPs 7 (0 not optimal)
- N path, re-selection every: 96 loops, 556 s mean, 2084 max; passes 1.8 mean; stopped at the pass limit 0; node MIQPs 2594 proved / 28 stopped; re-selection MIQPs 176 (0 not optimal)
- L path, re-selection every: 77 loops, 293 s mean, 1033 max; passes 1.3 mean; stopped at the pass limit 0; node MIQPs 1379 proved / 3 stopped; re-selection MIQPs 103 (0 not optimal)
- T_N^0 (first tree MIQP): 236 s mean; status not optimal 0
- arm A: 768 s mean per day end
- arm B: 978 s mean per day end
- arm C: 792 s mean per day end
- arm D: 1027 s mean per day end
- VAL0's logged Algorithm 1 at the day end (search and end steps): 673 s mean

## Cases where the arms differ (MAST kept)

- A1_0_n52_s86 (n 52): A 45, B 52, C 52, D 52, VAL0 52, B3 52, R4W 52
- A2p_1_n74_s83 (n 74): A 70, B 70, C 70, D 70, VAL0 68, B3 68, R4W 70
- A2s2_0_n68_s81 (n 68): A 64, B 68, C 68, D 68, VAL0 68, B3 68, R4W 68
- M0_0_n55_s84 (n 55): A 55, B 49, C 55, D 49, VAL0 49, B3 49, R4W 55
- M2p_1_n74_s84 (n 74): A 51, B 73, C 51, D 73, VAL0 72, B3 73, R4W 73
