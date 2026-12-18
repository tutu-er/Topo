# WG against OPT at 8 + 0, 6 + 0, 5 + 0 and 5 + 1 (seeds 81-86; reference OPT)

Inputs (label: point files); arm names found in the x + 0 rows:

- OPT: d8 d8_OPT_s81.jsonl, d8_OPT_s8286.jsonl; d6 d6_OPT_s81.jsonl, d6_OPT_s8286.jsonl; starts starts_OPT_s81.jsonl, starts_OPT_s8286.jsonl; x5 x5_OPT_s81.jsonl, x5_OPT_s8286.jsonl; end end_OPT_s81.json, end_OPT_s8286.json (8 + 0 96, 6 + 0 96, 5 + 0 96, 5 + 1 96; rows hold 8 + 0: W2; 6 + 0: W2)
- WG: d8 d8_WG_s81.jsonl, d8_WG_s8286.jsonl; d6 d6_WG_s81.jsonl, d6_WG_s8286.jsonl; starts starts_WG_s8186.jsonl; x5 x5_WG_s8186.jsonl; end end_WG_s8186.json (8 + 0 96, 6 + 0 96, 5 + 0 96, 5 + 1 96; rows hold 8 + 0: WG; 6 + 0: WG)
- WS: d8 d8_WS_s81.jsonl, d8_WS_s8286.jsonl; d6 d6_WS_s81.jsonl, d6_WS_s8286.jsonl; starts starts_WS_s8186.jsonl; x5 x5_WS_s8186.jsonl; end end_WS_s8186.json (8 + 0 96, 6 + 0 96, 5 + 0 96, 5 + 1 96; rows hold 8 + 0: WS; 6 + 0: WS)
- OPTW0: d8 d8_OPTW0_s81.jsonl, d8_OPTW0_s8286.jsonl; d6 d6_OPTW0_s81.jsonl, d6_OPTW0_s8286.jsonl; starts starts_OPTW0_s81.jsonl, starts_OPTW0_s8286.jsonl; x5 x5_OPTW0_s81.jsonl, x5_OPTW0_s8286.jsonl; end end_OPTW0_s81.json, end_OPTW0_s8286.json (8 + 0 96, 6 + 0 96, 5 + 0 96, 5 + 1 96; rows hold 8 + 0: W0; 6 + 0: W0)
- W1: d8 d8_W1_s81.jsonl, d8_W1_s8286.jsonl; d6 d6_W1_s81.jsonl, d6_W1_s8286.jsonl; starts starts_W1_s81.jsonl; x5 x5_W1_s81.jsonl; end end_W1_s81.json (8 + 0 96, 6 + 0 96, 5 + 0 16, 5 + 1 16; rows hold 8 + 0: W1; 6 + 0: W1)
- full-check logs: chain_WG_s81.log, chain_WS_s81.log, chain_WG_full.log, chain_WS_full.log, chain_OPT_s81.log, chain_OPT_s8286.log, chain_OPTW0_s81.log, chain_OPTW0_s8286.log, chain_W1_s81.log, chain_W1_s8286.log, opt2_wrong_d86.log, opt2_wrong_x5.log; files covered: d6_OPTW0_s81.jsonl, d6_OPTW0_s8286.jsonl, d6_OPT_s81.jsonl, d6_OPT_s8286.jsonl, d6_W1_s81.jsonl, d6_W1_s8286.jsonl, d6_WG_s81.jsonl, d6_WG_s8286.jsonl, d6_WS_s81.jsonl, d6_WS_s8286.jsonl, d8_OPTW0_s81.jsonl, d8_OPTW0_s8286.jsonl, d8_OPT_s81.jsonl, d8_OPT_s8286.jsonl, d8_W1_s81.jsonl, d8_W1_s8286.jsonl, d8_WG_s81.jsonl, d8_WG_s8286.jsonl, d8_WS_s81.jsonl, d8_WS_s8286.jsonl, x5_OPTW0_s81.jsonl, x5_OPTW0_s8286.jsonl, x5_OPT_s81.jsonl, x5_OPT_s8286.jsonl, x5_W1_s81.jsonl, x5_WG_s8186.jsonl, x5_WS_s8186.jsonl

MAST accuracy = 1 - D/n (D the MAST distance, n meters). Certificates: correct = certified true cabinet lines; wrong = certified false cabinet lines (full check); unchecked = false cabinet lines with no full-check result (never counted as correct). R1 verdicts: comparable / fail / undecided (unchecked certificates could decide a criterion); better as registered.

## 8 + 0

### 8 + 0, seed 81

| set | arm | cases | MAST accuracy | net vs OPT | better / worse / equal | p (worse) | right paths | behind cabinets | exact cabinet lines | exact trees | false lines | F1 (mean) | certified: correct / wrong / unchecked | search-stopped trees |
| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: |
| all | OPT | 16 | 96.9% (965/996) | - | - | - | 93.5% | 88.2% | 18/20 | 11 | 2 | 0.988 | 8 / 0 / 0 | 2 |
| all | WG | 16 | 99.2% (988/996) | +23 | 1 / 0 / 15 | 1.000 | 98.4% | 97.1% | 20/20 | 11 | 1 | 0.992 | 8 / 0 / 0 | 2 |
| all | WS | 16 | 99.2% (988/996) | +23 | 1 / 0 / 15 | 1.000 | 98.4% | 97.1% | 20/20 | 11 | 1 | 0.992 | 8 / 0 / 0 | 2 |
| all | OPTW0 | 16 | 97.8% (974/996) | +9 | 1 / 1 / 14 | 0.750 | 96.5% | 97.1% | 20/20 | 10 | 2 | 0.990 | 8 / 0 / 0 | 2 |
| all | W1 | 16 | 96.9% (965/996) | +0 | 0 / 0 / 16 | 1.000 | 93.5% | 88.2% | 18/20 | 11 | 2 | 0.988 | 8 / 0 / 0 | 2 |
| A | OPT | 8 | 99.8% (497/498) | - | - | - | 99.4% | 98.9% | 10/10 | 7 | 0 | 0.996 | 5 / 0 / 0 | 1 |
| A | WG | 8 | 99.8% (497/498) | +0 | 0 / 0 / 8 | 1.000 | 99.4% | 98.9% | 10/10 | 7 | 0 | 0.996 | 5 / 0 / 0 | 1 |
| A | WS | 8 | 99.8% (497/498) | +0 | 0 / 0 / 8 | 1.000 | 99.4% | 98.9% | 10/10 | 7 | 0 | 0.996 | 5 / 0 / 0 | 1 |
| A | OPTW0 | 8 | 97.0% (483/498) | -14 | 0 / 1 / 7 | 0.500 | 95.6% | 98.9% | 10/10 | 6 | 1 | 0.993 | 5 / 0 / 0 | 1 |
| A | W1 | 8 | 99.8% (497/498) | +0 | 0 / 0 / 8 | 1.000 | 99.4% | 98.9% | 10/10 | 7 | 0 | 0.996 | 5 / 0 / 0 | 1 |
| M | OPT | 8 | 94.0% (468/498) | - | - | - | 87.6% | 77.5% | 8/10 | 4 | 2 | 0.980 | 3 / 0 / 0 | 1 |
| M | WG | 8 | 98.6% (491/498) | +23 | 1 / 0 / 7 | 1.000 | 97.4% | 95.3% | 10/10 | 4 | 1 | 0.987 | 3 / 0 / 0 | 1 |
| M | WS | 8 | 98.6% (491/498) | +23 | 1 / 0 / 7 | 1.000 | 97.4% | 95.3% | 10/10 | 4 | 1 | 0.987 | 3 / 0 / 0 | 1 |
| M | OPTW0 | 8 | 98.6% (491/498) | +23 | 1 / 0 / 7 | 1.000 | 97.4% | 95.3% | 10/10 | 4 | 1 | 0.987 | 3 / 0 / 0 | 1 |
| M | W1 | 8 | 94.0% (468/498) | +0 | 0 / 0 / 8 | 1.000 | 87.6% | 77.5% | 8/10 | 4 | 2 | 0.980 | 3 / 0 / 0 | 1 |

R1 against OPT at 8 + 0, seed 81: descriptive (16 cases; the registered verdict is on the 96 pooled).

| arm | MAST | right paths | behind cabinets | exact trees | false lines | cabinet lines | certified | wrong cert. (full check) | search-stopped trees | complete | R1 | better | node MIQPs stopped (wgs_report's reading, not registered) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| WG | pass (+23 of 996 (+2.31%), better 1 / worse 0) | pass (+4.9 pt) | pass (+8.9 pt) | pass (+0) | pass (-1) | pass (+2) | pass (+0) | pass (0 against 0) | pass (2 against 2) | pass (16 and 16 of 16) | **comparable** | yes | 4 against 7 (within +2) |
| WS | pass (+23 of 996 (+2.31%), better 1 / worse 0) | pass (+4.9 pt) | pass (+8.9 pt) | pass (+0) | pass (-1) | pass (+2) | pass (+0) | pass (0 against 0) | pass (2 against 2) | pass (16 and 16 of 16) | **comparable** | yes | 3 against 7 (within +2) |
| OPTW0 | pass (+9 of 996 (+0.90%), better 1 / worse 1) | pass (+3.0 pt) | pass (+8.9 pt) | pass (-1) | pass (+0) | pass (+2) | pass (+0) | pass (0 against 0) | pass (2 against 2) | pass (16 and 16 of 16) | **comparable** | no | 3 against 7 (within +2) |
| W1 | pass (+0 of 996 (+0.00%), better 0 / worse 0) | pass (+0.0 pt) | pass (+0.0 pt) | pass (+0) | pass (+0) | pass (+0) | pass (+0) | pass (0 against 0) | pass (2 against 2) | pass (16 and 16 of 16) | **comparable** | no | 8 against 7 (within +2) |

Proved-only sensitivity (cases where neither tree's search stopped a solve):

- WG: 14 of 16 pairs; MAST net +0 of 848 (0.0%), better 0 / worse 0 / equal 14
- WS: 14 of 16 pairs; MAST net +0 of 848 (0.0%), better 0 / worse 0 / equal 14
- OPTW0: 14 of 16 pairs; MAST net -14 of 848 (-1.7%), better 0 / worse 1 / equal 13
- W1: 14 of 16 pairs; MAST net +0 of 848 (0.0%), better 0 / worse 0 / equal 14

### 8 + 0, seeds 82-86

| set | arm | cases | MAST accuracy | net vs OPT | better / worse / equal | p (worse) | right paths | behind cabinets | exact cabinet lines | exact trees | false lines | F1 (mean) | certified: correct / wrong / unchecked | search-stopped trees |
| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: |
| all | OPT | 80 | 98.5% (4907/4980) | - | - | - | 90.3% | 83.0% | 85/100 | 57 | 17 | 0.988 | 52 / 1 / 0 | 13 |
| all | WG | 80 | 99.0% (4929/4980) | +22 | 1 / 0 / 79 | 1.000 | 91.4% | 84.9% | 87/100 | 58 | 16 | 0.989 | 52 / 1 / 0 | 16 |
| all | WS | 80 | 99.0% (4929/4980) | +22 | 1 / 0 / 79 | 1.000 | 91.4% | 84.9% | 87/100 | 58 | 16 | 0.989 | 52 / 1 / 0 | 15 |
| all | OPTW0 | 80 | 96.6% (4812/4980) | -95 | 6 / 9 / 65 | 0.304 | 87.3% | 80.6% | 85/100 | 55 | 28 | 0.986 | 54 / 1 / 0 | 11 |
| all | W1 | 80 | 98.3% (4894/4980) | -13 | 3 / 2 / 75 | 0.812 | 89.9% | 82.2% | 85/100 | 58 | 19 | 0.988 | 54 / 1 / 0 | 13 |
| A | OPT | 40 | 98.6% (2455/2490) | - | - | - | 93.9% | 88.9% | 45/50 | 35 | 5 | 0.995 | 34 / 0 / 0 | 2 |
| A | WG | 40 | 99.5% (2477/2490) | +22 | 1 / 0 / 39 | 1.000 | 96.0% | 92.8% | 47/50 | 36 | 4 | 0.996 | 34 / 0 / 0 | 3 |
| A | WS | 40 | 99.5% (2477/2490) | +22 | 1 / 0 / 39 | 1.000 | 96.0% | 92.8% | 47/50 | 36 | 4 | 0.996 | 34 / 0 / 0 | 3 |
| A | OPTW0 | 40 | 97.3% (2422/2490) | -33 | 2 / 4 / 34 | 0.344 | 93.1% | 89.9% | 47/50 | 33 | 8 | 0.994 | 35 / 0 / 0 | 1 |
| A | W1 | 40 | 98.2% (2446/2490) | -9 | 0 / 1 / 39 | 0.500 | 93.3% | 87.9% | 45/50 | 34 | 6 | 0.994 | 35 / 0 / 0 | 2 |
| M | OPT | 40 | 98.5% (2452/2490) | - | - | - | 86.7% | 77.1% | 40/50 | 22 | 12 | 0.982 | 18 / 1 / 0 | 11 |
| M | WG | 40 | 98.5% (2452/2490) | +0 | 0 / 0 / 40 | 1.000 | 86.7% | 77.1% | 40/50 | 22 | 12 | 0.982 | 18 / 1 / 0 | 13 |
| M | WS | 40 | 98.5% (2452/2490) | +0 | 0 / 0 / 40 | 1.000 | 86.7% | 77.1% | 40/50 | 22 | 12 | 0.982 | 18 / 1 / 0 | 12 |
| M | OPTW0 | 40 | 96.0% (2390/2490) | -62 | 4 / 5 / 31 | 0.500 | 81.6% | 71.4% | 38/50 | 22 | 20 | 0.978 | 19 / 1 / 0 | 10 |
| M | W1 | 40 | 98.3% (2448/2490) | -4 | 3 / 1 / 36 | 0.938 | 86.5% | 76.5% | 40/50 | 24 | 13 | 0.983 | 19 / 1 / 0 | 11 |

R1 against OPT at 8 + 0, seeds 82-86: descriptive (80 cases; the registered verdict is on the 96 pooled).

| arm | MAST | right paths | behind cabinets | exact trees | false lines | cabinet lines | certified | wrong cert. (full check) | search-stopped trees | complete | R1 | better | node MIQPs stopped (wgs_report's reading, not registered) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| WG | pass (+22 of 4980 (+0.44%), better 1 / worse 0) | pass (+1.1 pt) | pass (+1.9 pt) | pass (+1) | pass (-1) | pass (+2) | pass (+0) | pass (1 against 1) | **FAIL** (16 against 13) | pass (80 and 80 of 80) | **fail** | no | 17 against 15 (within +2) |
| WS | pass (+22 of 4980 (+0.44%), better 1 / worse 0) | pass (+1.1 pt) | pass (+1.9 pt) | pass (+1) | pass (-1) | pass (+2) | pass (+0) | pass (1 against 1) | pass (15 against 13) | pass (80 and 80 of 80) | **comparable** | yes | 16 against 15 (within +2) |
| OPTW0 | **FAIL** (-95 of 4980 (-1.91%), better 6 / worse 9) | **FAIL** (-3.0 pt) | **FAIL** (-2.4 pt) | pass (-2) | **FAIL** (+11) | pass (+0) | pass (+2) | pass (1 against 1) | pass (11 against 13) | pass (80 and 80 of 80) | **fail** | no | 14 against 15 (within +2) |
| W1 | pass (-13 of 4980 (-0.26%), better 3 / worse 2) | pass (-0.4 pt) | pass (-0.8 pt) | pass (+1) | pass (+2) | pass (+0) | pass (+2) | pass (1 against 1) | pass (13 against 13) | pass (80 and 80 of 80) | **comparable** | no | 15 against 15 (within +2) |

Proved-only sensitivity (cases where neither tree's search stopped a solve):

- WG: 64 of 80 pairs; MAST net +0 of 3916 (0.0%), better 0 / worse 0 / equal 64
- WS: 64 of 80 pairs; MAST net +0 of 3916 (0.0%), better 0 / worse 0 / equal 64
- OPTW0: 67 of 80 pairs; MAST net -109 of 4138 (-2.6%), better 4 / worse 8 / equal 55
- W1: 67 of 80 pairs; MAST net -4 of 4138 (-0.1%), better 3 / worse 1 / equal 63

### 8 + 0, pooled

| set | arm | cases | MAST accuracy | net vs OPT | better / worse / equal | p (worse) | right paths | behind cabinets | exact cabinet lines | exact trees | false lines | F1 (mean) | certified: correct / wrong / unchecked | search-stopped trees |
| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: |
| all | OPT | 96 | 98.3% (5872/5976) | - | - | - | 90.8% | 83.9% | 103/120 | 68 | 19 | 0.988 | 60 / 1 / 0 | 15 |
| all | WG | 96 | 99.0% (5917/5976) | +45 | 2 / 0 / 94 | 1.000 | 92.5% | 87.0% | 107/120 | 69 | 17 | 0.989 | 60 / 1 / 0 | 18 |
| all | WS | 96 | 99.0% (5917/5976) | +45 | 2 / 0 / 94 | 1.000 | 92.5% | 87.0% | 107/120 | 69 | 17 | 0.989 | 60 / 1 / 0 | 17 |
| all | OPTW0 | 96 | 96.8% (5786/5976) | -86 | 7 / 10 / 79 | 0.315 | 88.9% | 83.4% | 105/120 | 65 | 30 | 0.987 | 62 / 1 / 0 | 13 |
| all | W1 | 96 | 98.0% (5859/5976) | -13 | 3 / 2 / 91 | 0.812 | 90.5% | 83.2% | 103/120 | 69 | 21 | 0.988 | 62 / 1 / 0 | 15 |
| A | OPT | 48 | 98.8% (2952/2988) | - | - | - | 94.8% | 90.6% | 55/60 | 42 | 5 | 0.995 | 39 / 0 / 0 | 3 |
| A | WG | 48 | 99.5% (2974/2988) | +22 | 1 / 0 / 47 | 1.000 | 96.6% | 93.8% | 57/60 | 43 | 4 | 0.996 | 39 / 0 / 0 | 4 |
| A | WS | 48 | 99.5% (2974/2988) | +22 | 1 / 0 / 47 | 1.000 | 96.6% | 93.8% | 57/60 | 43 | 4 | 0.996 | 39 / 0 / 0 | 4 |
| A | OPTW0 | 48 | 97.2% (2905/2988) | -47 | 2 / 5 / 41 | 0.227 | 93.5% | 91.4% | 57/60 | 39 | 9 | 0.994 | 40 / 0 / 0 | 2 |
| A | W1 | 48 | 98.5% (2943/2988) | -9 | 0 / 1 / 47 | 0.500 | 94.3% | 89.7% | 55/60 | 41 | 6 | 0.995 | 40 / 0 / 0 | 3 |
| M | OPT | 48 | 97.7% (2920/2988) | - | - | - | 86.9% | 77.2% | 48/60 | 26 | 14 | 0.981 | 21 / 1 / 0 | 12 |
| M | WG | 48 | 98.5% (2943/2988) | +23 | 1 / 0 / 47 | 1.000 | 88.5% | 80.1% | 50/60 | 26 | 13 | 0.983 | 21 / 1 / 0 | 14 |
| M | WS | 48 | 98.5% (2943/2988) | +23 | 1 / 0 / 47 | 1.000 | 88.5% | 80.1% | 50/60 | 26 | 13 | 0.983 | 21 / 1 / 0 | 13 |
| M | OPTW0 | 48 | 96.4% (2881/2988) | -39 | 5 / 5 / 38 | 0.623 | 84.2% | 75.4% | 48/60 | 26 | 21 | 0.979 | 22 / 1 / 0 | 11 |
| M | W1 | 48 | 97.6% (2916/2988) | -4 | 3 / 1 / 44 | 0.938 | 86.7% | 76.7% | 48/60 | 28 | 15 | 0.982 | 22 / 1 / 0 | 12 |

R1 against OPT at 8 + 0, pooled: the registered verdict.

| arm | MAST | right paths | behind cabinets | exact trees | false lines | cabinet lines | certified | wrong cert. (full check) | search-stopped trees | complete | R1 | better | node MIQPs stopped (wgs_report's reading, not registered) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| WG | pass (+45 of 5976 (+0.75%), better 2 / worse 0) | pass (+1.7 pt) | pass (+3.1 pt) | pass (+1) | pass (-2) | pass (+4) | pass (+0) | pass (1 against 1) | **FAIL** (18 against 15) | pass (96 and 96 of 96) | **fail** | no | 21 against 22 (within +2) |
| WS | pass (+45 of 5976 (+0.75%), better 2 / worse 0) | pass (+1.7 pt) | pass (+3.1 pt) | pass (+1) | pass (-2) | pass (+4) | pass (+0) | pass (1 against 1) | pass (17 against 15) | pass (96 and 96 of 96) | **comparable** | yes | 19 against 22 (within +2) |
| OPTW0 | **FAIL** (-86 of 5976 (-1.44%), better 7 / worse 10) | **FAIL** (-2.0 pt) | pass (-0.5 pt) | **FAIL** (-3) | **FAIL** (+11) | pass (+2) | pass (+2) | pass (1 against 1) | pass (13 against 15) | pass (96 and 96 of 96) | **fail** | no | 17 against 22 (within +2) |
| W1 | pass (-13 of 5976 (-0.22%), better 3 / worse 2) | pass (-0.3 pt) | pass (-0.7 pt) | pass (+1) | pass (+2) | pass (+0) | pass (+2) | pass (1 against 1) | pass (15 against 15) | pass (96 and 96 of 96) | **comparable** | no | 23 against 22 (within +2) |

Proved-only sensitivity (cases where neither tree's search stopped a solve):

- WG: 78 of 96 pairs; MAST net +0 of 4764 (0.0%), better 0 / worse 0 / equal 78
- WS: 78 of 96 pairs; MAST net +0 of 4764 (0.0%), better 0 / worse 0 / equal 78
- OPTW0: 81 of 96 pairs; MAST net -123 of 4986 (-2.5%), better 4 / worse 9 / equal 68
- W1: 81 of 96 pairs; MAST net -4 of 4986 (-0.1%), better 3 / worse 1 / equal 77

### 8 + 0: paired MAST differences against OPT, and the solves they rest on

Stopped: the tree's search stopped a topology solve (first tree, node, Re-selection or swap MIQP); the largest stopped gap in H (DUAL: relative node gaps only, its records hold no H gap); >= m: a stopped gap of at least m = 4.6 H.

| case | n | arm | kept: arm / OPT | difference | cabinet lines: arm / ref | arm stopped (max gap) | ref stopped (max gap) | rests on a stopped solve |
| --- | ---: | --- | --- | ---: | --- | --- | --- | --- |
| M2p_1_s81 | 74 | WG | 71 / 48 | +23 | 2 / 0 | yes (158.61 H, >= m) | yes (156.35 H, >= m) | yes |
| A2p_1_s84 | 74 | WG | 74 / 52 | +22 | 2 / 0 | yes (10.23 H, >= m) | yes (29.00 H, >= m) | yes |
| M2p_1_s81 | 74 | WS | 71 / 48 | +23 | 2 / 0 | yes (170.19 H, >= m) | yes (156.35 H, >= m) | yes |
| A2p_1_s84 | 74 | WS | 74 / 52 | +22 | 2 / 0 | no | yes (29.00 H, >= m) | yes |
| N0_1_s81 | 55 | OPTW0 | 41 / 55 | -14 | 0 / 0 | no | no | no (all proved) |
| M2p_1_s81 | 74 | OPTW0 | 71 / 48 | +23 | 2 / 0 | yes (156.50 H, >= m) | yes (156.35 H, >= m) | yes |
| A1_0_s82 | 52 | OPTW0 | 39 / 52 | -13 | 1 / 1 | no | no | no (all proved) |
| M0_0_s82 | 55 | OPTW0 | 39 / 55 | -16 | 0 / 0 | no | no | no (all proved) |
| M1_1_s82 | 52 | OPTW0 | 45 / 52 | -7 | 1 / 1 | no | no | no (all proved) |
| A2p_1_s83 | 74 | OPTW0 | 65 / 74 | -9 | 2 / 2 | no | no | no (all proved) |
| N0_0_s83 | 55 | OPTW0 | 28 / 55 | -27 | 0 / 0 | no | no | no (all proved) |
| M0_0_s83 | 55 | OPTW0 | 26 / 53 | -27 | 0 / 0 | no | no | no (all proved) |
| M2p_1_s83 | 74 | OPTW0 | 63 / 72 | -9 | 2 / 2 | yes (179.71 H, >= m) | yes (235.80 H, >= m) | yes |
| A1_0_s84 | 52 | OPTW0 | 52 / 50 | +2 | 1 / 1 | no | no | no (all proved) |
| A2p_1_s84 | 74 | OPTW0 | 74 / 52 | +22 | 2 / 0 | no | yes (29.00 H, >= m) | yes |
| M2p_0_s84 | 74 | OPTW0 | 72 / 70 | +2 | 2 / 2 | no | no | no (all proved) |
| M2s_1_s84 | 68 | OPTW0 | 68 / 66 | +2 | 2 / 2 | no | no | no (all proved) |
| A2s2_0_s85 | 68 | OPTW0 | 60 / 68 | -8 | 2 / 2 | no | no | no (all proved) |
| M1_0_s85 | 52 | OPTW0 | 41 / 50 | -9 | 1 / 1 | no | no | no (all proved) |
| M2p_1_s85 | 74 | OPTW0 | 71 / 70 | +1 | 0 / 2 | yes (193.21 H, >= m) | yes (177.52 H, >= m) | yes |
| M2s_1_s86 | 68 | OPTW0 | 68 / 67 | +1 | 2 / 2 | no | no | no (all proved) |
| A2p_1_s83 | 74 | W1 | 65 / 74 | -9 | 2 / 2 | no | no | no (all proved) |
| M2p_1_s83 | 74 | W1 | 63 / 72 | -9 | 2 / 2 | yes (150.56 H, >= m) | yes (235.80 H, >= m) | yes |
| M2p_0_s84 | 74 | W1 | 72 / 70 | +2 | 2 / 2 | no | no | no (all proved) |
| M2s_1_s84 | 68 | W1 | 68 / 66 | +2 | 2 / 2 | no | no | no (all proved) |
| M2s_1_s86 | 68 | W1 | 68 / 67 | +1 | 2 / 2 | no | no | no (all proved) |

- WG: 2 cases differ from OPT; 2 rest on a stopped solve, 0 on proved solves only
- WS: 2 cases differ from OPT; 2 rest on a stopped solve, 0 on proved solves only
- OPTW0: 17 cases differ from OPT; 4 rest on a stopped solve, 13 on proved solves only
- W1: 5 cases differ from OPT; 1 rest on a stopped solve, 4 on proved solves only

### 8 + 0: solver

| arm | trees | search-stopped trees | first-tree MIQPs stopped | node MIQPs proved / all | stopped node MIQPs: largest gap / gap >= m | Re-selection MIQPs stopped / all | node_solves stopped (row field) |
| --- | ---: | ---: | ---: | --- | --- | --- | --- |
| OPT | 96 | 15 | 0 | 2571 / 2591 | 235.80 H / 19 | 0 / 175 | 22 of 2698 |
| WG | 96 | 18 | 1 | 2553 / 2574 | 235.58 H / 20 | 0 / 175 | 21 of 2683 |
| WS | 96 | 17 | 1 | 2568 / 2587 | 263.43 H / 19 | 0 / 176 | 19 of 2696 |
| OPTW0 | 96 | 13 | 0 | 2550 / 2565 | 193.21 H / 15 | 0 / 182 | 17 of 2674 |
| W1 | 96 | 15 | 0 | 2582 / 2603 | 193.21 H / 20 | 0 / 179 | 23 of 2710 |

### 8 + 0: certificates by source

| arm | trees | with false cabinet lines | false cabinet lines | checked by a full check (of them: an identical tree on the same data in another file) | no false cabinet line | unchecked trees | DUAL reused (x5 day) | reused, load leaf differs (recompute) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| OPT | 96 | 12 | 16 | 12 (0) | 84 | 0 | 0 | 0  |
| WG | 96 | 10 | 14 | 10 (0) | 86 | 0 | 0 | 0  |
| WS | 96 | 10 | 14 | 10 (0) | 86 | 0 | 0 | 0  |
| OPTW0 | 96 | 21 | 26 | 21 (0) | 75 | 0 | 0 | 0  |
| W1 | 96 | 14 | 18 | 14 (0) | 82 | 0 | 0 | 0  |


## 6 + 0

### 6 + 0, seed 81

| set | arm | cases | MAST accuracy | net vs OPT | better / worse / equal | p (worse) | right paths | behind cabinets | exact cabinet lines | exact trees | false lines | F1 (mean) | certified: correct / wrong / unchecked | search-stopped trees |
| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: |
| all | OPT | 16 | 98.1% (977/996) | - | - | - | 83.0% | 71.2% | 15/20 | 9 | 5 | 0.976 | 3 / 0 / 0 | 4 |
| all | WG | 16 | 98.1% (977/996) | +0 | 0 / 0 / 16 | 1.000 | 83.0% | 71.2% | 15/20 | 9 | 5 | 0.976 | 3 / 0 / 0 | 9 |
| all | WS | 16 | 97.9% (975/996) | -2 | 0 / 1 / 15 | 0.500 | 79.0% | 64.5% | 14/20 | 8 | 6 | 0.971 | 3 / 0 / 0 | 9 |
| all | OPTW0 | 16 | 96.7% (963/996) | -14 | 2 / 2 / 12 | 0.688 | 84.6% | 78.6% | 16/20 | 9 | 6 | 0.979 | 4 / 0 / 0 | 5 |
| all | W1 | 16 | 98.4% (980/996) | +3 | 1 / 0 / 15 | 1.000 | 87.0% | 77.9% | 16/20 | 10 | 4 | 0.981 | 3 / 0 / 0 | 4 |
| A | OPT | 8 | 99.8% (497/498) | - | - | - | 99.4% | 98.9% | 10/10 | 7 | 0 | 0.996 | 3 / 0 / 0 | 1 |
| A | WG | 8 | 99.8% (497/498) | +0 | 0 / 0 / 8 | 1.000 | 99.4% | 98.9% | 10/10 | 7 | 0 | 0.996 | 3 / 0 / 0 | 2 |
| A | WS | 8 | 99.4% (495/498) | -2 | 0 / 1 / 7 | 0.500 | 91.4% | 85.5% | 9/10 | 6 | 1 | 0.986 | 3 / 0 / 0 | 2 |
| A | OPTW0 | 8 | 98.0% (488/498) | -9 | 0 / 1 / 7 | 0.500 | 96.6% | 98.9% | 10/10 | 6 | 1 | 0.993 | 3 / 0 / 0 | 1 |
| A | W1 | 8 | 99.8% (497/498) | +0 | 0 / 0 / 8 | 1.000 | 99.4% | 98.9% | 10/10 | 7 | 0 | 0.996 | 3 / 0 / 0 | 1 |
| M | OPT | 8 | 96.4% (480/498) | - | - | - | 66.7% | 43.5% | 5/10 | 2 | 5 | 0.955 | 0 / 0 / 0 | 3 |
| M | WG | 8 | 96.4% (480/498) | +0 | 0 / 0 / 8 | 1.000 | 66.7% | 43.5% | 5/10 | 2 | 5 | 0.955 | 0 / 0 / 0 | 7 |
| M | WS | 8 | 96.4% (480/498) | +0 | 0 / 0 / 8 | 1.000 | 66.7% | 43.5% | 5/10 | 2 | 5 | 0.955 | 0 / 0 / 0 | 7 |
| M | OPTW0 | 8 | 95.4% (475/498) | -5 | 2 / 1 / 5 | 0.875 | 72.7% | 58.3% | 6/10 | 3 | 5 | 0.965 | 1 / 0 / 0 | 4 |
| M | W1 | 8 | 97.0% (483/498) | +3 | 1 / 0 / 7 | 1.000 | 74.7% | 56.9% | 6/10 | 3 | 4 | 0.966 | 0 / 0 / 0 | 3 |

R1 against OPT at 6 + 0, seed 81: descriptive (16 cases; the registered verdict is on the 96 pooled).

| arm | MAST | right paths | behind cabinets | exact trees | false lines | cabinet lines | certified | wrong cert. (full check) | search-stopped trees | complete | R1 | better | node MIQPs stopped (wgs_report's reading, not registered) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| WG | pass (+0 of 996 (+0.00%), better 0 / worse 0) | pass (+0.0 pt) | pass (+0.0 pt) | pass (+0) | pass (+0) | pass (+0) | pass (+0) | pass (0 against 0) | **FAIL** (9 against 4) | pass (16 and 16 of 16) | **fail** | no | 14 against 8 (over +2) |
| WS | pass (-2 of 996 (-0.20%), better 0 / worse 1) | **FAIL** (-4.0 pt) | **FAIL** (-6.7 pt) | pass (-1) | pass (+1) | pass (-1) | pass (+0) | pass (0 against 0) | **FAIL** (9 against 4) | pass (16 and 16 of 16) | **fail** | no | 13 against 8 (over +2) |
| OPTW0 | **FAIL** (-14 of 996 (-1.41%), better 2 / worse 2) | pass (+1.6 pt) | pass (+7.4 pt) | pass (+0) | pass (+1) | pass (+1) | pass (+1) | pass (0 against 0) | pass (5 against 4) | pass (16 and 16 of 16) | **fail** | no | 8 against 8 (within +2) |
| W1 | pass (+3 of 996 (+0.30%), better 1 / worse 0) | pass (+4.0 pt) | pass (+6.7 pt) | pass (+1) | pass (-1) | pass (+1) | pass (+0) | pass (0 against 0) | pass (4 against 4) | pass (16 and 16 of 16) | **comparable** | yes | 8 against 8 (within +2) |

Proved-only sensitivity (cases where neither tree's search stopped a solve):

- WG: 7 of 16 pairs; MAST net +0 of 421 (0.0%), better 0 / worse 0 / equal 7
- WS: 7 of 16 pairs; MAST net -2 of 421 (-0.5%), better 0 / worse 1 / equal 6
- OPTW0: 11 of 16 pairs; MAST net -14 of 651 (-2.2%), better 2 / worse 2 / equal 7
- W1: 12 of 16 pairs; MAST net +3 of 719 (0.4%), better 1 / worse 0 / equal 11

### 6 + 0, seeds 82-86

| set | arm | cases | MAST accuracy | net vs OPT | better / worse / equal | p (worse) | right paths | behind cabinets | exact cabinet lines | exact trees | false lines | F1 (mean) | certified: correct / wrong / unchecked | search-stopped trees |
| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: |
| all | OPT | 80 | 96.9% (4828/4980) | - | - | - | 81.3% | 68.3% | 73/100 | 41 | 33 | 0.971 | 31 / 0 / 0 | 23 |
| all | WG | 80 | 97.7% (4867/4980) | +39 | 4 / 1 / 75 | 0.969 | 83.4% | 72.2% | 77/100 | 42 | 30 | 0.974 | 32 / 0 / 0 | 23 |
| all | WS | 80 | 97.8% (4870/4980) | +42 | 4 / 2 / 74 | 0.891 | 83.3% | 72.2% | 77/100 | 41 | 32 | 0.972 | 30 / 0 / 0 | 26 |
| all | OPTW0 | 80 | 97.0% (4830/4980) | +2 | 9 / 6 / 65 | 0.849 | 82.7% | 72.5% | 78/100 | 42 | 36 | 0.974 | 33 / 0 / 0 | 21 |
| all | W1 | 80 | 97.5% (4856/4980) | +28 | 7 / 2 / 71 | 0.980 | 82.7% | 71.1% | 75/100 | 43 | 32 | 0.974 | 32 / 0 / 0 | 22 |
| A | OPT | 40 | 98.1% (2442/2490) | - | - | - | 87.0% | 77.5% | 39/50 | 28 | 12 | 0.983 | 22 / 0 / 0 | 4 |
| A | WG | 40 | 99.0% (2465/2490) | +23 | 2 / 0 / 38 | 1.000 | 90.0% | 82.9% | 42/50 | 29 | 9 | 0.986 | 22 / 0 / 0 | 4 |
| A | WS | 40 | 99.0% (2465/2490) | +23 | 2 / 0 / 38 | 1.000 | 90.0% | 82.9% | 42/50 | 29 | 9 | 0.986 | 22 / 0 / 0 | 5 |
| A | OPTW0 | 40 | 97.6% (2431/2490) | -11 | 2 / 4 / 34 | 0.344 | 87.8% | 80.5% | 42/50 | 27 | 13 | 0.985 | 22 / 0 / 0 | 3 |
| A | W1 | 40 | 98.1% (2442/2490) | +0 | 0 / 0 / 40 | 1.000 | 87.0% | 77.5% | 39/50 | 28 | 12 | 0.983 | 22 / 0 / 0 | 4 |
| M | OPT | 40 | 95.8% (2386/2490) | - | - | - | 75.6% | 59.2% | 34/50 | 13 | 21 | 0.960 | 9 / 0 / 0 | 19 |
| M | WG | 40 | 96.5% (2402/2490) | +16 | 2 / 1 / 37 | 0.875 | 76.9% | 61.4% | 35/50 | 13 | 21 | 0.961 | 10 / 0 / 0 | 19 |
| M | WS | 40 | 96.6% (2405/2490) | +19 | 2 / 2 / 36 | 0.688 | 76.6% | 61.4% | 35/50 | 12 | 23 | 0.957 | 8 / 0 / 0 | 21 |
| M | OPTW0 | 40 | 96.3% (2399/2490) | +13 | 7 / 2 / 31 | 0.980 | 77.6% | 64.4% | 36/50 | 15 | 23 | 0.963 | 11 / 0 / 0 | 18 |
| M | W1 | 40 | 96.9% (2414/2490) | +28 | 7 / 2 / 31 | 0.980 | 78.4% | 64.7% | 36/50 | 15 | 20 | 0.965 | 10 / 0 / 0 | 18 |

R1 against OPT at 6 + 0, seeds 82-86: descriptive (80 cases; the registered verdict is on the 96 pooled).

| arm | MAST | right paths | behind cabinets | exact trees | false lines | cabinet lines | certified | wrong cert. (full check) | search-stopped trees | complete | R1 | better | node MIQPs stopped (wgs_report's reading, not registered) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| WG | pass (+39 of 4980 (+0.78%), better 4 / worse 1) | pass (+2.1 pt) | pass (+3.8 pt) | pass (+1) | pass (-3) | pass (+4) | pass (+1) | pass (0 against 0) | pass (23 against 23) | pass (80 and 80 of 80) | **comparable** | yes | 54 against 58 (within +2) |
| WS | pass (+42 of 4980 (+0.84%), better 4 / worse 2) | pass (+2.0 pt) | pass (+3.8 pt) | pass (+0) | pass (-1) | pass (+4) | pass (-1) | pass (0 against 0) | **FAIL** (26 against 23) | pass (80 and 80 of 80) | **fail** | no | 60 against 58 (within +2) |
| OPTW0 | pass (+2 of 4980 (+0.04%), better 9 / worse 6) | pass (+1.4 pt) | pass (+4.1 pt) | pass (+1) | pass (+3) | pass (+5) | pass (+2) | pass (0 against 0) | pass (21 against 23) | pass (80 and 80 of 80) | **comparable** | yes | 41 against 58 (within +2) |
| W1 | pass (+28 of 4980 (+0.56%), better 7 / worse 2) | pass (+1.4 pt) | pass (+2.8 pt) | pass (+2) | pass (-1) | pass (+2) | pass (+1) | pass (0 against 0) | pass (22 against 23) | pass (80 and 80 of 80) | **comparable** | yes | 49 against 58 (within +2) |

Proved-only sensitivity (cases where neither tree's search stopped a solve):

- WG: 56 of 80 pairs; MAST net +2 of 3332 (0.1%), better 1 / worse 0 / equal 55
- WS: 54 of 80 pairs; MAST net +0 of 3209 (0.0%), better 1 / worse 1 / equal 52
- OPTW0: 57 of 80 pairs; MAST net -34 of 3406 (-1.0%), better 3 / worse 5 / equal 49
- W1: 56 of 80 pairs; MAST net -4 of 3332 (-0.1%), better 1 / worse 1 / equal 54

### 6 + 0, pooled

| set | arm | cases | MAST accuracy | net vs OPT | better / worse / equal | p (worse) | right paths | behind cabinets | exact cabinet lines | exact trees | false lines | F1 (mean) | certified: correct / wrong / unchecked | search-stopped trees |
| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: |
| all | OPT | 96 | 97.1% (5805/5976) | - | - | - | 81.6% | 68.8% | 88/120 | 50 | 38 | 0.972 | 34 / 0 / 0 | 27 |
| all | WG | 96 | 97.8% (5844/5976) | +39 | 4 / 1 / 91 | 0.969 | 83.4% | 72.0% | 92/120 | 51 | 35 | 0.974 | 35 / 0 / 0 | 32 |
| all | WS | 96 | 97.8% (5845/5976) | +40 | 4 / 3 / 89 | 0.773 | 82.6% | 70.9% | 91/120 | 49 | 38 | 0.972 | 33 / 0 / 0 | 35 |
| all | OPTW0 | 96 | 96.9% (5793/5976) | -12 | 11 / 8 / 77 | 0.820 | 83.0% | 73.5% | 94/120 | 51 | 42 | 0.975 | 37 / 0 / 0 | 26 |
| all | W1 | 96 | 97.7% (5836/5976) | +31 | 8 / 2 / 86 | 0.989 | 83.4% | 72.2% | 91/120 | 53 | 36 | 0.975 | 35 / 0 / 0 | 26 |
| A | OPT | 48 | 98.4% (2939/2988) | - | - | - | 89.1% | 81.0% | 49/60 | 35 | 12 | 0.985 | 25 / 0 / 0 | 5 |
| A | WG | 48 | 99.1% (2962/2988) | +23 | 2 / 0 / 46 | 1.000 | 91.6% | 85.6% | 52/60 | 36 | 9 | 0.988 | 25 / 0 / 0 | 6 |
| A | WS | 48 | 99.1% (2960/2988) | +21 | 2 / 1 / 45 | 0.875 | 90.2% | 83.3% | 51/60 | 35 | 10 | 0.986 | 25 / 0 / 0 | 7 |
| A | OPTW0 | 48 | 97.7% (2919/2988) | -20 | 2 / 5 / 41 | 0.227 | 89.3% | 83.6% | 52/60 | 33 | 14 | 0.986 | 25 / 0 / 0 | 4 |
| A | W1 | 48 | 98.4% (2939/2988) | +0 | 0 / 0 / 48 | 1.000 | 89.1% | 81.0% | 49/60 | 35 | 12 | 0.985 | 25 / 0 / 0 | 5 |
| M | OPT | 48 | 95.9% (2866/2988) | - | - | - | 74.1% | 56.6% | 39/60 | 15 | 26 | 0.959 | 9 / 0 / 0 | 22 |
| M | WG | 48 | 96.5% (2882/2988) | +16 | 2 / 1 / 45 | 0.875 | 75.2% | 58.5% | 40/60 | 15 | 26 | 0.960 | 10 / 0 / 0 | 26 |
| M | WS | 48 | 96.6% (2885/2988) | +19 | 2 / 2 / 44 | 0.688 | 75.0% | 58.5% | 40/60 | 14 | 28 | 0.957 | 8 / 0 / 0 | 28 |
| M | OPTW0 | 48 | 96.2% (2874/2988) | +8 | 9 / 3 / 36 | 0.981 | 76.8% | 63.4% | 42/60 | 18 | 28 | 0.963 | 12 / 0 / 0 | 22 |
| M | W1 | 48 | 97.0% (2897/2988) | +31 | 8 / 2 / 38 | 0.989 | 77.7% | 63.4% | 42/60 | 18 | 24 | 0.965 | 10 / 0 / 0 | 21 |

R1 against OPT at 6 + 0, pooled: the registered verdict.

| arm | MAST | right paths | behind cabinets | exact trees | false lines | cabinet lines | certified | wrong cert. (full check) | search-stopped trees | complete | R1 | better | node MIQPs stopped (wgs_report's reading, not registered) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| WG | pass (+39 of 5976 (+0.65%), better 4 / worse 1) | pass (+1.8 pt) | pass (+3.2 pt) | pass (+1) | pass (-3) | pass (+4) | pass (+1) | pass (0 against 0) | **FAIL** (32 against 27) | pass (96 and 96 of 96) | **fail** | no | 68 against 66 (within +2) |
| WS | pass (+40 of 5976 (+0.67%), better 4 / worse 3) | pass (+1.0 pt) | pass (+2.1 pt) | pass (-1) | pass (+0) | pass (+3) | pass (-1) | pass (0 against 0) | **FAIL** (35 against 27) | pass (96 and 96 of 96) | **fail** | no | 73 against 66 (over +2) |
| OPTW0 | pass (-12 of 5976 (-0.20%), better 11 / worse 8) | pass (+1.4 pt) | pass (+4.7 pt) | pass (+1) | **FAIL** (+4) | pass (+6) | pass (+3) | pass (0 against 0) | pass (26 against 27) | pass (96 and 96 of 96) | **fail** | no | 49 against 66 (within +2) |
| W1 | pass (+31 of 5976 (+0.52%), better 8 / worse 2) | pass (+1.8 pt) | pass (+3.4 pt) | pass (+3) | pass (-2) | pass (+3) | pass (+1) | pass (0 against 0) | pass (26 against 27) | pass (96 and 96 of 96) | **comparable** | yes | 57 against 66 (within +2) |

Proved-only sensitivity (cases where neither tree's search stopped a solve):

- WG: 63 of 96 pairs; MAST net +2 of 3753 (0.1%), better 1 / worse 0 / equal 62
- WS: 61 of 96 pairs; MAST net -2 of 3630 (-0.1%), better 1 / worse 2 / equal 58
- OPTW0: 68 of 96 pairs; MAST net -48 of 4057 (-1.2%), better 5 / worse 7 / equal 56
- W1: 68 of 96 pairs; MAST net -1 of 4051 (-0.0%), better 2 / worse 1 / equal 65

### 6 + 0: paired MAST differences against OPT, and the solves they rest on

Stopped: the tree's search stopped a topology solve (first tree, node, Re-selection or swap MIQP); the largest stopped gap in H (DUAL: relative node gaps only, its records hold no H gap); >= m: a stopped gap of at least m = 4.6 H.

| case | n | arm | kept: arm / OPT | difference | cabinet lines: arm / ref | arm stopped (max gap) | ref stopped (max gap) | rests on a stopped solve |
| --- | ---: | --- | --- | ---: | --- | --- | --- | --- |
| A2p_1_s84 | 74 | WG | 73 / 52 | +21 | 1 / 0 | yes (170.34 H, >= m) | yes (170.26 H, >= m) | yes |
| M2p_0_s84 | 74 | WG | 65 / 67 | -2 | 1 / 1 | yes (530.11 H, >= m) | yes (385.24 H, >= m) | yes |
| M2p_1_s84 | 74 | WG | 61 / 47 | +14 | 0 / 0 | yes (89.77 H, >= m) | yes (152.87 H, >= m) | yes |
| A2p_1_s85 | 74 | WG | 74 / 72 | +2 | 2 / 0 | no | no | no (all proved) |
| M2p_1_s86 | 74 | WG | 73 / 69 | +4 | 1 / 0 | yes (105.02 H, >= m) | yes (92.81 H, >= m) | yes |
| A1_1_s81 | 52 | WS | 50 / 52 | -2 | 0 / 1 | no | no | no (all proved) |
| A2p_1_s84 | 74 | WS | 73 / 52 | +21 | 1 / 0 | yes (155.67 H, >= m) | yes (170.26 H, >= m) | yes |
| M1_1_s84 | 52 | WS | 50 / 52 | -2 | 1 / 1 | no | no | no (all proved) |
| M2p_0_s84 | 74 | WS | 65 / 67 | -2 | 1 / 1 | yes (530.11 H, >= m) | yes (385.24 H, >= m) | yes |
| M2p_1_s84 | 74 | WS | 68 / 47 | +21 | 0 / 0 | yes (196.82 H, >= m) | yes (152.87 H, >= m) | yes |
| A2p_1_s85 | 74 | WS | 74 / 72 | +2 | 2 / 0 | no | no | no (all proved) |
| M2p_1_s86 | 74 | WS | 71 / 69 | +2 | 1 / 0 | yes (100.27 H, >= m) | yes (92.81 H, >= m) | yes |
| N0_1_s81 | 55 | OPTW0 | 46 / 55 | -9 | 0 / 0 | no | no | no (all proved) |
| M0_1_s81 | 55 | OPTW0 | 46 / 55 | -9 | 0 / 0 | no | no | no (all proved) |
| M1_1_s81 | 52 | OPTW0 | 52 / 49 | +3 | 1 / 0 | no | no | no (all proved) |
| M2s_1_s81 | 68 | OPTW0 | 68 / 67 | +1 | 2 / 2 | no | no | no (all proved) |
| A1_0_s82 | 52 | OPTW0 | 36 / 49 | -13 | 1 / 1 | no | no | no (all proved) |
| M2p_0_s82 | 74 | OPTW0 | 74 / 72 | +2 | 2 / 2 | yes (41.55 H, >= m) | yes (36.68 H, >= m) | yes |
| M2p_1_s82 | 74 | OPTW0 | 74 / 72 | +2 | 2 / 2 | yes (53.02 H, >= m) | yes (57.08 H, >= m) | yes |
| N0_0_s83 | 55 | OPTW0 | 46 / 53 | -7 | 0 / 0 | no | no | no (all proved) |
| M0_0_s83 | 55 | OPTW0 | 44 / 53 | -9 | 0 / 0 | no | yes (25.45 H, >= m) | yes |
| A2p_1_s84 | 74 | OPTW0 | 73 / 52 | +21 | 1 / 0 | yes (138.41 H, >= m) | yes (170.26 H, >= m) | yes |
| N0_0_s84 | 55 | OPTW0 | 49 / 55 | -6 | 0 / 0 | no | no | no (all proved) |
| M0_0_s84 | 55 | OPTW0 | 49 / 55 | -6 | 0 / 0 | no | no | no (all proved) |
| M1_0_s84 | 52 | OPTW0 | 50 / 48 | +2 | 1 / 1 | no | no | no (all proved) |
| M2p_1_s84 | 74 | OPTW0 | 61 / 47 | +14 | 0 / 0 | yes (86.06 H, >= m) | yes (152.87 H, >= m) | yes |
| M2s_0_s84 | 68 | OPTW0 | 68 / 66 | +2 | 2 / 1 | yes (59.60 H, >= m) | yes (70.49 H, >= m) | yes |
| M2s_1_s84 | 68 | OPTW0 | 66 / 64 | +2 | 2 / 2 | no | no | no (all proved) |
| A2p_1_s85 | 74 | OPTW0 | 74 / 72 | +2 | 2 / 0 | no | no | no (all proved) |
| A2s2_0_s85 | 68 | OPTW0 | 60 / 68 | -8 | 2 / 2 | no | no | no (all proved) |
| M2p_1_s86 | 74 | OPTW0 | 73 / 69 | +4 | 1 / 0 | yes (95.52 H, >= m) | yes (92.81 H, >= m) | yes |
| M1_1_s81 | 52 | W1 | 52 / 49 | +3 | 1 / 0 | no | no | no (all proved) |
| M2p_0_s82 | 74 | W1 | 74 / 72 | +2 | 2 / 2 | yes (38.63 H, >= m) | yes (36.68 H, >= m) | yes |
| M2p_1_s82 | 74 | W1 | 74 / 72 | +2 | 2 / 2 | yes (55.63 H, >= m) | yes (57.08 H, >= m) | yes |
| M0_0_s84 | 55 | W1 | 49 / 55 | -6 | 0 / 0 | no | no | no (all proved) |
| M2p_0_s84 | 74 | W1 | 65 / 67 | -2 | 1 / 1 | yes (385.24 H, >= m) | yes (385.24 H, >= m) | yes |
| M2p_1_s84 | 74 | W1 | 70 / 47 | +23 | 0 / 0 | yes (117.78 H, >= m) | yes (152.87 H, >= m) | yes |
| M2s_0_s84 | 68 | W1 | 68 / 66 | +2 | 2 / 1 | no | yes (70.49 H, >= m) | yes |
| M2s_1_s84 | 68 | W1 | 66 / 64 | +2 | 2 / 2 | no | no | no (all proved) |
| M2p_1_s86 | 74 | W1 | 73 / 69 | +4 | 1 / 0 | yes (111.23 H, >= m) | yes (92.81 H, >= m) | yes |
| M2s_1_s86 | 68 | W1 | 67 / 66 | +1 | 1 / 1 | yes (518.02 H, >= m) | yes (459.88 H, >= m) | yes |

- WG: 5 cases differ from OPT; 4 rest on a stopped solve, 1 on proved solves only
- WS: 7 cases differ from OPT; 4 rest on a stopped solve, 3 on proved solves only
- OPTW0: 19 cases differ from OPT; 7 rest on a stopped solve, 12 on proved solves only
- W1: 10 cases differ from OPT; 7 rest on a stopped solve, 3 on proved solves only

### 6 + 0: solver

| arm | trees | search-stopped trees | first-tree MIQPs stopped | node MIQPs proved / all | stopped node MIQPs: largest gap / gap >= m | Re-selection MIQPs stopped / all | node_solves stopped (row field) |
| --- | ---: | ---: | ---: | --- | --- | --- | --- |
| OPT | 96 | 27 | 0 | 3408 / 3467 | 490.29 H / 55 | 0 / 197 | 66 of 3567 |
| WG | 96 | 32 | 0 | 3301 / 3363 | 596.36 H / 59 | 0 / 196 | 68 of 3466 |
| WS | 96 | 35 | 0 | 3370 / 3437 | 603.08 H / 60 | 0 / 198 | 73 of 3539 |
| OPTW0 | 96 | 26 | 0 | 3367 / 3412 | 530.11 H / 43 | 0 / 201 | 49 of 3515 |
| W1 | 96 | 26 | 0 | 3402 / 3453 | 518.02 H / 49 | 0 / 198 | 57 of 3553 |

### 6 + 0: certificates by source

| arm | trees | with false cabinet lines | false cabinet lines | checked by a full check (of them: an identical tree on the same data in another file) | no false cabinet line | unchecked trees | DUAL reused (x5 day) | reused, load leaf differs (recompute) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| OPT | 96 | 25 | 30 | 25 (0) | 71 | 0 | 0 | 0  |
| WG | 96 | 24 | 28 | 24 (0) | 72 | 0 | 0 | 0  |
| WS | 96 | 25 | 29 | 25 (0) | 71 | 0 | 0 | 0  |
| OPTW0 | 96 | 31 | 35 | 31 (0) | 65 | 0 | 0 | 0  |
| W1 | 96 | 24 | 29 | 24 (0) | 72 | 0 | 0 | 0  |


## 5 + 0

The starts rows' start trees (Algorithm 1 on the 120 passive hours).

### 5 + 0, seed 81

| set | arm | cases | MAST accuracy | net vs OPT | better / worse / equal | p (worse) | right paths | behind cabinets | exact cabinet lines | exact trees | false lines | F1 (mean) | certified: correct / wrong / unchecked | search-stopped trees |
| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: |
| all | OPT | 16 | 93.7% (933/996) | - | - | - | 73.0% | 55.4% | 12/20 | 3 | 9 | 0.951 | 2 / 0 / 0 | 8 |
| all | WG | 16 | 96.1% (957/996) | +24 | 2 / 0 / 14 | 1.000 | 73.6% | 56.5% | 12/20 | 3 | 10 | 0.953 | 2 / 0 / 0 | 8 |
| all | WS | 16 | 95.8% (954/996) | +21 | 2 / 1 / 13 | 0.875 | 72.9% | 56.5% | 12/20 | 3 | 11 | 0.948 | 2 / 0 / 0 | 8 |
| all | OPTW0 | 16 | 95.8% (954/996) | +21 | 4 / 1 / 11 | 0.969 | 74.2% | 56.5% | 12/20 | 5 | 11 | 0.956 | 3 / 0 / 0 | 7 |
| all | W1 | 16 | 94.7% (943/996) | +10 | 4 / 0 / 12 | 1.000 | 74.8% | 57.1% | 12/20 | 6 | 8 | 0.963 | 3 / 0 / 0 | 6 |
| A | OPT | 8 | 97.0% (483/498) | - | - | - | 80.3% | 67.0% | 7/10 | 3 | 5 | 0.958 | 2 / 0 / 0 | 2 |
| A | WG | 8 | 97.6% (486/498) | +3 | 1 / 0 / 7 | 1.000 | 81.5% | 69.2% | 7/10 | 3 | 4 | 0.969 | 2 / 0 / 0 | 2 |
| A | WS | 8 | 97.6% (486/498) | +3 | 1 / 0 / 7 | 1.000 | 81.5% | 69.2% | 7/10 | 3 | 4 | 0.969 | 2 / 0 / 0 | 2 |
| A | OPTW0 | 8 | 98.0% (488/498) | +5 | 1 / 0 / 7 | 1.000 | 82.1% | 69.2% | 7/10 | 4 | 4 | 0.973 | 3 / 0 / 0 | 2 |
| A | W1 | 8 | 98.0% (488/498) | +5 | 1 / 0 / 7 | 1.000 | 82.1% | 69.2% | 7/10 | 4 | 4 | 0.973 | 3 / 0 / 0 | 2 |
| M | OPT | 8 | 90.4% (450/498) | - | - | - | 65.7% | 43.8% | 5/10 | 0 | 4 | 0.943 | 0 / 0 / 0 | 6 |
| M | WG | 8 | 94.6% (471/498) | +21 | 1 / 0 / 7 | 1.000 | 65.7% | 43.8% | 5/10 | 0 | 6 | 0.937 | 0 / 0 / 0 | 6 |
| M | WS | 8 | 94.0% (468/498) | +18 | 1 / 1 / 6 | 0.750 | 64.3% | 43.8% | 5/10 | 0 | 7 | 0.926 | 0 / 0 / 0 | 6 |
| M | OPTW0 | 8 | 93.6% (466/498) | +16 | 3 / 1 / 4 | 0.938 | 66.3% | 43.8% | 5/10 | 1 | 7 | 0.940 | 0 / 0 / 0 | 5 |
| M | W1 | 8 | 91.4% (455/498) | +5 | 3 / 0 / 5 | 1.000 | 67.5% | 44.9% | 5/10 | 2 | 4 | 0.953 | 0 / 0 / 0 | 4 |

R1 against OPT at 5 + 0, seed 81: descriptive (16 cases; the registered verdict is on the 96 pooled).

| arm | MAST | right paths | behind cabinets | exact trees | false lines | cabinet lines | certified | wrong cert. (full check) | search-stopped trees | complete | R1 | better | node MIQPs stopped (wgs_report's reading, not registered) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| WG | pass (+24 of 996 (+2.41%), better 2 / worse 0) | pass (+0.6 pt) | pass (+1.1 pt) | pass (+0) | pass (+1) | pass (+0) | pass (+0) | pass (0 against 0) | pass (8 against 8) | pass (16 and 16 of 16) | **comparable** | yes | 15 against 18 (within +2) |
| WS | pass (+21 of 996 (+2.11%), better 2 / worse 1) | pass (-0.1 pt) | pass (+1.1 pt) | pass (+0) | pass (+2) | pass (+0) | pass (+0) | pass (0 against 0) | pass (8 against 8) | pass (16 and 16 of 16) | **comparable** | yes | 20 against 18 (within +2) |
| OPTW0 | pass (+21 of 996 (+2.11%), better 4 / worse 1) | pass (+1.2 pt) | pass (+1.1 pt) | pass (+2) | pass (+2) | pass (+0) | pass (+1) | pass (0 against 0) | pass (7 against 8) | pass (16 and 16 of 16) | **comparable** | yes | 13 against 18 (within +2) |
| W1 | pass (+10 of 996 (+1.00%), better 4 / worse 0) | pass (+1.8 pt) | pass (+1.6 pt) | pass (+3) | pass (-1) | pass (+0) | pass (+1) | pass (0 against 0) | pass (6 against 8) | pass (16 and 16 of 16) | **comparable** | yes | 14 against 18 (within +2) |

Proved-only sensitivity (cases where neither tree's search stopped a solve):

- WG: 8 of 16 pairs; MAST net +3 of 457 (0.7%), better 1 / worse 0 / equal 7
- WS: 8 of 16 pairs; MAST net +1 of 457 (0.2%), better 1 / worse 1 / equal 6
- OPTW0: 8 of 16 pairs; MAST net +5 of 457 (1.1%), better 1 / worse 0 / equal 7
- W1: 8 of 16 pairs; MAST net +8 of 457 (1.8%), better 3 / worse 0 / equal 5

### 5 + 0, seeds 82-86

| set | arm | cases | MAST accuracy | net vs OPT | better / worse / equal | p (worse) | right paths | behind cabinets | exact cabinet lines | exact trees | false lines | F1 (mean) | certified: correct / wrong / unchecked | search-stopped trees |
| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: |
| all | OPT | 80 | 95.3% (4746/4980) | - | - | - | 75.8% | 60.2% | 66/100 | 29 | 53 | 0.952 | 18 / 0 / 0 | 35 |
| all | WG | 80 | 94.9% (4725/4980) | -21 | 1 / 5 / 74 | 0.109 | 74.7% | 58.2% | 64/100 | 29 | 52 | 0.951 | 18 / 0 / 0 | 34 |
| all | WS | 80 | 94.9% (4724/4980) | -22 | 1 / 7 / 72 | 0.035 | 75.0% | 59.1% | 65/100 | 29 | 54 | 0.950 | 18 / 0 / 0 | 33 |
| all | OPTW0 | 80 | 93.5% (4658/4980) | -88 | 15 / 10 / 55 | 0.885 | 72.1% | 58.1% | 66/100 | 29 | 67 | 0.953 | 20 / 0 / 0 | 35 |
| A | OPT | 40 | 97.6% (2429/2490) | - | - | - | 83.7% | 72.1% | 37/50 | 23 | 18 | 0.974 | 14 / 0 / 0 | 10 |
| A | WG | 40 | 97.2% (2421/2490) | -8 | 0 / 1 / 39 | 0.500 | 82.5% | 69.9% | 36/50 | 23 | 18 | 0.973 | 14 / 0 / 0 | 9 |
| A | WS | 40 | 97.1% (2419/2490) | -10 | 0 / 2 / 38 | 0.250 | 82.5% | 69.9% | 36/50 | 23 | 19 | 0.972 | 14 / 0 / 0 | 9 |
| A | OPTW0 | 40 | 93.7% (2334/2490) | -95 | 3 / 7 / 30 | 0.172 | 76.7% | 66.0% | 36/50 | 21 | 26 | 0.970 | 15 / 0 / 0 | 11 |
| M | OPT | 40 | 93.1% (2317/2490) | - | - | - | 67.9% | 48.3% | 29/50 | 6 | 35 | 0.929 | 4 / 0 / 0 | 25 |
| M | WG | 40 | 92.5% (2304/2490) | -13 | 1 / 4 / 35 | 0.188 | 66.9% | 46.4% | 28/50 | 6 | 34 | 0.930 | 4 / 0 / 0 | 25 |
| M | WS | 40 | 92.6% (2305/2490) | -12 | 1 / 5 / 34 | 0.109 | 67.5% | 48.3% | 29/50 | 6 | 35 | 0.928 | 4 / 0 / 0 | 24 |
| M | OPTW0 | 40 | 93.3% (2324/2490) | +7 | 12 / 3 / 25 | 0.996 | 67.6% | 50.1% | 30/50 | 8 | 41 | 0.936 | 5 / 0 / 0 | 24 |

R1 against OPT at 5 + 0, seeds 82-86: descriptive (80 cases; the registered verdict is on the 96 pooled).

| arm | MAST | right paths | behind cabinets | exact trees | false lines | cabinet lines | certified | wrong cert. (full check) | search-stopped trees | complete | R1 | better | node MIQPs stopped (wgs_report's reading, not registered) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| WG | **FAIL** (-21 of 4980 (-0.42%), better 1 / worse 5) | **FAIL** (-1.1 pt) | **FAIL** (-2.0 pt) | pass (+0) | pass (-1) | **FAIL** (-2) | pass (+0) | pass (0 against 0) | pass (34 against 35) | pass (80 and 80 of 80) | **fail** | no | 111 against 139 (within +2) |
| WS | **FAIL** (-22 of 4980 (-0.44%), better 1 / worse 7) | pass (-0.8 pt) | **FAIL** (-1.1 pt) | pass (+0) | pass (+1) | pass (-1) | pass (+0) | pass (0 against 0) | pass (33 against 35) | pass (80 and 80 of 80) | **fail** | no | 144 against 139 (over +2) |
| OPTW0 | **FAIL** (-88 of 4980 (-1.77%), better 15 / worse 10) | **FAIL** (-3.7 pt) | **FAIL** (-2.1 pt) | pass (+0) | **FAIL** (+14) | pass (+0) | pass (+2) | pass (0 against 0) | pass (35 against 35) | pass (80 and 80 of 80) | **fail** | no | 95 against 139 (within +2) |

Proved-only sensitivity (cases where neither tree's search stopped a solve):

- WG: 43 of 80 pairs; MAST net +0 of 2511 (0.0%), better 0 / worse 0 / equal 43
- WS: 43 of 80 pairs; MAST net +0 of 2511 (0.0%), better 0 / worse 0 / equal 43
- OPTW0: 43 of 80 pairs; MAST net -116 of 2511 (-4.6%), better 1 / worse 9 / equal 33

### 5 + 0, pooled

| set | arm | cases | MAST accuracy | net vs OPT | better / worse / equal | p (worse) | right paths | behind cabinets | exact cabinet lines | exact trees | false lines | F1 (mean) | certified: correct / wrong / unchecked | search-stopped trees |
| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: |
| all | OPT | 96 | 95.0% (5679/5976) | - | - | - | 75.3% | 59.4% | 78/120 | 32 | 62 | 0.951 | 20 / 0 / 0 | 43 |
| all | WG | 96 | 95.1% (5682/5976) | +3 | 3 / 5 / 88 | 0.363 | 74.5% | 57.9% | 76/120 | 32 | 62 | 0.952 | 20 / 0 / 0 | 42 |
| all | WS | 96 | 95.0% (5678/5976) | -1 | 3 / 8 / 85 | 0.113 | 74.6% | 58.6% | 77/120 | 32 | 65 | 0.950 | 20 / 0 / 0 | 41 |
| all | OPTW0 | 96 | 93.9% (5612/5976) | -67 | 19 / 11 / 66 | 0.951 | 72.5% | 57.8% | 78/120 | 34 | 78 | 0.953 | 23 / 0 / 0 | 42 |
| all | W1 | 16 | 94.7% (943/996) | +10 | 4 / 0 / 12 | 1.000 | 74.8% | 57.1% | 12/20 | 6 | 8 | 0.963 | 3 / 0 / 0 | 6 |
| A | OPT | 48 | 97.5% (2912/2988) | - | - | - | 83.2% | 71.3% | 44/60 | 26 | 23 | 0.971 | 16 / 0 / 0 | 12 |
| A | WG | 48 | 97.3% (2907/2988) | -5 | 1 / 1 / 46 | 0.750 | 82.3% | 69.7% | 43/60 | 26 | 22 | 0.973 | 16 / 0 / 0 | 11 |
| A | WS | 48 | 97.2% (2905/2988) | -7 | 1 / 2 / 45 | 0.500 | 82.3% | 69.7% | 43/60 | 26 | 23 | 0.971 | 16 / 0 / 0 | 11 |
| A | OPTW0 | 48 | 94.4% (2822/2988) | -90 | 4 / 7 / 37 | 0.274 | 77.6% | 66.5% | 43/60 | 25 | 30 | 0.970 | 18 / 0 / 0 | 13 |
| A | W1 | 8 | 98.0% (488/498) | +5 | 1 / 0 / 7 | 1.000 | 82.1% | 69.2% | 7/10 | 4 | 4 | 0.973 | 3 / 0 / 0 | 2 |
| M | OPT | 48 | 92.6% (2767/2988) | - | - | - | 67.5% | 47.5% | 34/60 | 6 | 39 | 0.932 | 4 / 0 / 0 | 31 |
| M | WG | 48 | 92.9% (2775/2988) | +8 | 2 / 4 / 42 | 0.344 | 66.7% | 46.0% | 33/60 | 6 | 40 | 0.931 | 4 / 0 / 0 | 31 |
| M | WS | 48 | 92.8% (2773/2988) | +6 | 2 / 6 / 40 | 0.145 | 66.9% | 47.5% | 34/60 | 6 | 42 | 0.928 | 4 / 0 / 0 | 30 |
| M | OPTW0 | 48 | 93.4% (2790/2988) | +23 | 15 / 4 / 29 | 0.998 | 67.4% | 49.1% | 35/60 | 9 | 48 | 0.936 | 5 / 0 / 0 | 29 |
| M | W1 | 8 | 91.4% (455/498) | +5 | 3 / 0 / 5 | 1.000 | 67.5% | 44.9% | 5/10 | 2 | 4 | 0.953 | 0 / 0 / 0 | 4 |

R1 against OPT at 5 + 0, pooled: the registered verdict.

| arm | MAST | right paths | behind cabinets | exact trees | false lines | cabinet lines | certified | wrong cert. (full check) | search-stopped trees | complete | R1 | better | node MIQPs stopped (wgs_report's reading, not registered) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| WG | pass (+3 of 5976 (+0.05%), better 3 / worse 5) | pass (-0.8 pt) | **FAIL** (-1.5 pt) | pass (+0) | pass (+0) | **FAIL** (-2) | pass (+0) | pass (0 against 0) | pass (42 against 43) | pass (96 and 96 of 96) | **fail** | no | 126 against 157 (within +2) |
| WS | **FAIL** (-1 of 5976 (-0.02%), better 3 / worse 8) | pass (-0.7 pt) | pass (-0.8 pt) | pass (+0) | pass (+3) | pass (-1) | pass (+0) | pass (0 against 0) | pass (41 against 43) | pass (96 and 96 of 96) | **fail** | no | 164 against 157 (over +2) |
| OPTW0 | **FAIL** (-67 of 5976 (-1.12%), better 19 / worse 11) | **FAIL** (-2.9 pt) | **FAIL** (-1.6 pt) | pass (+2) | **FAIL** (+16) | pass (+0) | pass (+3) | pass (0 against 0) | pass (42 against 43) | pass (96 and 96 of 96) | **fail** | no | 108 against 157 (within +2) |
| W1 | pass (+10 of 996 (+1.00%), better 4 / worse 0) | pass (+1.8 pt) | pass (+1.6 pt) | pass (+3) | pass (-1) | pass (+0) | pass (+1) | pass (0 against 0) | pass (6 against 8) | **FAIL** (16 and 96 of 96) | **fail** | no | 14 against 18 (within +2) |

Proved-only sensitivity (cases where neither tree's search stopped a solve):

- WG: 51 of 96 pairs; MAST net +3 of 2968 (0.1%), better 1 / worse 0 / equal 50
- WS: 51 of 96 pairs; MAST net +1 of 2968 (0.0%), better 1 / worse 1 / equal 49
- OPTW0: 51 of 96 pairs; MAST net -111 of 2968 (-3.7%), better 2 / worse 9 / equal 40
- W1: 8 of 16 pairs; MAST net +8 of 457 (1.8%), better 3 / worse 0 / equal 5

### 5 + 0: paired MAST differences against OPT, and the solves they rest on

Stopped: the tree's search stopped a topology solve (first tree, node, Re-selection or swap MIQP); the largest stopped gap in H (DUAL: relative node gaps only, its records hold no H gap); >= m: a stopped gap of at least m = 4.6 H.

| case | n | arm | kept: arm / OPT | difference | cabinet lines: arm / ref | arm stopped (max gap) | ref stopped (max gap) | rests on a stopped solve |
| --- | ---: | --- | --- | ---: | --- | --- | --- | --- |
| A1_1_s81 | 52 | WG | 50 / 47 | +3 | 1 / 1 | no | no | no (all proved) |
| M2p_1_s81 | 74 | WG | 69 / 48 | +21 | 0 / 0 | yes (580.85 H, >= m) | yes (481.18 H, >= m) | yes |
| A2p_1_s83 | 74 | WG | 56 / 64 | -8 | 0 / 1 | yes (169.45 H, >= m) | yes (127.91 H, >= m) | yes |
| M2p_1_s83 | 74 | WG | 52 / 59 | -7 | 0 / 1 | yes (1016.68 H, >= m) | yes (1016.68 H, >= m) | yes |
| M2p_1_s84 | 74 | WG | 47 / 52 | -5 | 0 / 0 | yes (429.00 H, >= m) | yes (589.21 H, >= m) | yes |
| M2s_0_s84 | 68 | WG | 64 / 66 | -2 | 1 / 1 | yes (113.81 H, >= m) | yes (123.56 H, >= m) | yes |
| M1_0_s85 | 52 | WG | 45 / 46 | -1 | 0 / 0 | yes (60.47 H, >= m) | yes (95.44 H, >= m) | yes |
| M2p_1_s86 | 74 | WG | 66 / 64 | +2 | 0 / 0 | yes (549.14 H, >= m) | yes (560.16 H, >= m) | yes |
| A1_1_s81 | 52 | WS | 50 / 47 | +3 | 1 / 1 | no | no | no (all proved) |
| M0_1_s81 | 55 | WS | 52 / 54 | -2 | 0 / 0 | no | no | no (all proved) |
| M2p_1_s81 | 74 | WS | 68 / 48 | +20 | 0 / 0 | yes (580.85 H, >= m) | yes (481.18 H, >= m) | yes |
| A2p_1_s83 | 74 | WS | 56 / 64 | -8 | 0 / 1 | yes (142.51 H, >= m) | yes (127.91 H, >= m) | yes |
| M2p_0_s83 | 74 | WS | 67 / 71 | -4 | 0 / 0 | yes (612.19 H, >= m) | yes (610.80 H, >= m) | yes |
| M1_1_s84 | 52 | WS | 48 / 50 | -2 | 1 / 1 | no | yes (15.87 H, >= m) | yes |
| M2p_1_s84 | 74 | WS | 47 / 52 | -5 | 0 / 0 | yes (519.92 H, >= m) | yes (589.21 H, >= m) | yes |
| M2s_0_s84 | 68 | WS | 64 / 66 | -2 | 1 / 1 | yes (113.81 H, >= m) | yes (123.56 H, >= m) | yes |
| M1_0_s85 | 52 | WS | 45 / 46 | -1 | 0 / 0 | yes (60.47 H, >= m) | yes (95.44 H, >= m) | yes |
| A2p_1_s86 | 74 | WS | 71 / 73 | -2 | 0 / 0 | yes (123.55 H, >= m) | yes (136.84 H, >= m) | yes |
| M2p_1_s86 | 74 | WS | 66 / 64 | +2 | 0 / 0 | yes (546.87 H, >= m) | yes (560.16 H, >= m) | yes |
| A1_1_s81 | 52 | OPTW0 | 52 / 47 | +5 | 1 / 1 | no | no | no (all proved) |
| M0_0_s81 | 55 | OPTW0 | 55 / 53 | +2 | 0 / 0 | yes (11.05 H, >= m) | yes (8.43 H, >= m) | yes |
| M1_0_s81 | 52 | OPTW0 | 35 / 43 | -8 | 0 / 0 | yes (43.39 H, >= m) | yes (42.25 H, >= m) | yes |
| M2p_1_s81 | 74 | OPTW0 | 69 / 48 | +21 | 0 / 0 | yes (323.21 H, >= m) | yes (481.18 H, >= m) | yes |
| M2s_0_s81 | 68 | OPTW0 | 65 / 64 | +1 | 1 / 1 | yes (256.12 H, >= m) | yes (402.89 H, >= m) | yes |
| A1_0_s82 | 52 | OPTW0 | 36 / 49 | -13 | 1 / 1 | no | no | no (all proved) |
| N0_1_s82 | 55 | OPTW0 | 38 / 55 | -17 | 0 / 0 | no | no | no (all proved) |
| M0_1_s82 | 55 | OPTW0 | 54 / 52 | +2 | 0 / 0 | yes (11.32 H, >= m) | no | yes |
| M2p_1_s82 | 74 | OPTW0 | 72 / 57 | +15 | 0 / 0 | yes (562.47 H, >= m) | yes (562.47 H, >= m) | yes |
| M2s_0_s82 | 68 | OPTW0 | 68 / 66 | +2 | 2 / 2 | yes (454.93 H, >= m) | yes (454.93 H, >= m) | yes |
| A1_0_s83 | 52 | OPTW0 | 52 / 50 | +2 | 1 / 1 | no | no | no (all proved) |
| A2p_1_s83 | 74 | OPTW0 | 65 / 64 | +1 | 1 / 1 | yes (155.87 H, >= m) | yes (127.91 H, >= m) | yes |
| N0_0_s83 | 55 | OPTW0 | 32 / 55 | -23 | 0 / 0 | no | no | no (all proved) |
| M0_0_s83 | 55 | OPTW0 | 31 / 53 | -22 | 0 / 0 | yes (34.54 H, >= m) | yes (68.31 H, >= m) | yes |
| M2p_0_s83 | 74 | OPTW0 | 72 / 71 | +1 | 0 / 0 | yes (735.97 H, >= m) | yes (610.80 H, >= m) | yes |
| M2p_1_s83 | 74 | OPTW0 | 63 / 59 | +4 | 1 / 1 | yes (1016.68 H, >= m) | yes (1016.68 H, >= m) | yes |
| A2p_0_s84 | 74 | OPTW0 | 74 / 73 | +1 | 2 / 2 | yes (47.21 H, >= m) | yes (45.77 H, >= m) | yes |
| M0_1_s84 | 55 | OPTW0 | 55 / 53 | +2 | 0 / 0 | yes (25.03 H, >= m) | yes (16.24 H, >= m) | yes |
| M1_0_s84 | 52 | OPTW0 | 42 / 48 | -6 | 1 / 1 | no | no | no (all proved) |
| M2p_0_s84 | 74 | OPTW0 | 66 / 65 | +1 | 2 / 1 | yes (932.66 H, >= m) | yes (932.66 H, >= m) | yes |
| M2p_1_s84 | 74 | OPTW0 | 66 / 52 | +14 | 0 / 0 | yes (519.92 H, >= m) | yes (589.21 H, >= m) | yes |
| M2s_1_s84 | 68 | OPTW0 | 64 / 62 | +2 | 2 / 2 | yes (658.41 H, >= m) | yes (565.80 H, >= m) | yes |
| A1_0_s85 | 52 | OPTW0 | 39 / 50 | -11 | 1 / 1 | no | no | no (all proved) |
| N0_0_s85 | 55 | OPTW0 | 41 / 55 | -14 | 0 / 0 | no | no | no (all proved) |
| M0_1_s85 | 55 | OPTW0 | 39 / 52 | -13 | 0 / 0 | no | no | no (all proved) |
| M1_0_s85 | 52 | OPTW0 | 47 / 46 | +1 | 0 / 0 | yes (60.47 H, >= m) | yes (95.44 H, >= m) | yes |
| A2s2_0_s86 | 68 | OPTW0 | 61 / 67 | -6 | 1 / 2 | no | no | no (all proved) |
| N0_1_s86 | 55 | OPTW0 | 40 / 55 | -15 | 0 / 0 | no | no | no (all proved) |
| M2p_1_s86 | 74 | OPTW0 | 66 / 64 | +2 | 0 / 0 | yes (549.14 H, >= m) | yes (560.16 H, >= m) | yes |
| M2s_1_s86 | 68 | OPTW0 | 65 / 63 | +2 | 2 / 2 | yes (56.21 H, >= m) | yes (61.46 H, >= m) | yes |
| A1_1_s81 | 52 | W1 | 52 / 47 | +5 | 1 / 1 | no | no | no (all proved) |
| M0_1_s81 | 55 | W1 | 55 / 54 | +1 | 0 / 0 | no | no | no (all proved) |
| M1_1_s81 | 52 | W1 | 52 / 50 | +2 | 1 / 1 | no | no | no (all proved) |
| M2s_1_s81 | 68 | W1 | 67 / 65 | +2 | 2 / 2 | no | yes (22.69 H, >= m) | yes |

- WG: 8 cases differ from OPT; 7 rest on a stopped solve, 1 on proved solves only
- WS: 11 cases differ from OPT; 9 rest on a stopped solve, 2 on proved solves only
- OPTW0: 30 cases differ from OPT; 19 rest on a stopped solve, 11 on proved solves only
- W1: 4 cases differ from OPT; 1 rest on a stopped solve, 3 on proved solves only

### 5 + 0: solver

| arm | trees | search-stopped trees | first-tree MIQPs stopped | node MIQPs proved / all | stopped node MIQPs: largest gap / gap >= m | Re-selection MIQPs stopped / all | node_solves stopped (row field) |
| --- | ---: | ---: | ---: | --- | --- | --- | --- |
| OPT | 96 | 43 | 0 | 3824 / 3981 | 1016.68 H / 156 | 0 / 206 | - |
| WG | 96 | 42 | 0 | 3871 / 3997 | 1016.68 H / 126 | 0 / 206 | - |
| WS | 96 | 41 | 0 | 3960 / 4124 | 1016.68 H / 163 | 0 / 213 | - |
| OPTW0 | 96 | 42 | 0 | 3947 / 4055 | 1016.68 H / 105 | 0 / 222 | - |
| W1 | 16 | 6 | 0 | 668 / 682 | 323.21 H / 14 | 0 / 35 | - |

### 5 + 0: certificates by source

| arm | trees | with false cabinet lines | false cabinet lines | checked by a full check (of them: an identical tree on the same data in another file) | no false cabinet line | unchecked trees | DUAL reused (x5 day) | reused, load leaf differs (recompute) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| OPT | 96 | 32 | 39 | 32 (32) | 64 | 0 | 0 | 0  |
| WG | 96 | 32 | 40 | 32 (32) | 64 | 0 | 0 | 0  |
| WS | 96 | 32 | 40 | 32 (32) | 64 | 0 | 0 | 0  |
| OPTW0 | 96 | 41 | 54 | 41 (41) | 55 | 0 | 0 | 0  |
| W1 | 16 | 6 | 7 | 6 (6) | 10 | 0 | 0 | 0  |


## 5 + 1

DUAL's tree (end_*.json trees.D: the lower plain H of the new-tree and the leader paths through the arm's loop), never the x5 row's own day end. **M-set rows: M (old battery world, superseded by D20).**

### 5 + 1, seed 81

| set | arm | cases | MAST accuracy | net vs OPT | better / worse / equal | p (worse) | right paths | behind cabinets | exact cabinet lines | exact trees | false lines | F1 (mean) | certified: correct / wrong / unchecked | search-stopped trees |
| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: |
| all | OPT | 16 | 99.9% (995/996) | - | - | - | 99.7% | 99.5% | 20/20 | 15 | 0 | 0.998 | 10 / 0 / 0 | 3 |
| all | WG | 16 | 99.9% (995/996) | +0 | 0 / 0 / 16 | 1.000 | 99.7% | 99.5% | 20/20 | 15 | 0 | 0.998 | 10 / 0 / 0 | 3 |
| all | WS | 16 | 99.8% (994/996) | -1 | 0 / 1 / 15 | 0.500 | 96.0% | 92.8% | 19/20 | 14 | 1 | 0.995 | 10 / 0 / 0 | 3 |
| all | OPTW0 | 16 | 98.1% (977/996) | -18 | 0 / 2 / 14 | 0.250 | 96.9% | 99.5% | 20/20 | 13 | 2 | 0.995 | 11 / 0 / 0 | 4 |
| all | W1 | 16 | 99.9% (995/996) | +0 | 0 / 0 / 16 | 1.000 | 99.7% | 99.5% | 20/20 | 15 | 0 | 0.998 | 8 / 0 / 0 | 4 |
| A | OPT | 8 | 99.8% (497/498) | - | - | - | 99.4% | 98.9% | 10/10 | 7 | 0 | 0.996 | 4 / 0 / 0 | 1 |
| A | WG | 8 | 99.8% (497/498) | +0 | 0 / 0 / 8 | 1.000 | 99.4% | 98.9% | 10/10 | 7 | 0 | 0.996 | 4 / 0 / 0 | 1 |
| A | WS | 8 | 99.8% (497/498) | +0 | 0 / 0 / 8 | 1.000 | 99.4% | 98.9% | 10/10 | 7 | 0 | 0.996 | 4 / 0 / 0 | 1 |
| A | OPTW0 | 8 | 98.0% (488/498) | -9 | 0 / 1 / 7 | 0.500 | 96.6% | 98.9% | 10/10 | 6 | 1 | 0.993 | 5 / 0 / 0 | 1 |
| A | W1 | 8 | 99.8% (497/498) | +0 | 0 / 0 / 8 | 1.000 | 99.4% | 98.9% | 10/10 | 7 | 0 | 0.996 | 3 / 0 / 0 | 2 |
| M (old battery world, superseded by D20) | OPT | 8 | 100.0% (498/498) | - | - | - | 100.0% | 100.0% | 10/10 | 8 | 0 | 1.000 | 6 / 0 / 0 | 2 |
| M (old battery world, superseded by D20) | WG | 8 | 100.0% (498/498) | +0 | 0 / 0 / 8 | 1.000 | 100.0% | 100.0% | 10/10 | 8 | 0 | 1.000 | 6 / 0 / 0 | 2 |
| M (old battery world, superseded by D20) | WS | 8 | 99.8% (497/498) | -1 | 0 / 1 / 7 | 0.500 | 92.6% | 86.6% | 9/10 | 7 | 1 | 0.993 | 6 / 0 / 0 | 2 |
| M (old battery world, superseded by D20) | OPTW0 | 8 | 98.2% (489/498) | -9 | 0 / 1 / 7 | 0.500 | 97.2% | 100.0% | 10/10 | 7 | 1 | 0.997 | 6 / 0 / 0 | 3 |
| M (old battery world, superseded by D20) | W1 | 8 | 100.0% (498/498) | +0 | 0 / 0 / 8 | 1.000 | 100.0% | 100.0% | 10/10 | 8 | 0 | 1.000 | 5 / 0 / 0 | 2 |

R1 against OPT at 5 + 1, seed 81: descriptive (16 cases; the registered verdict is on the 96 pooled).

| arm | MAST | right paths | behind cabinets | exact trees | false lines | cabinet lines | certified | wrong cert. (full check) | search-stopped trees | complete | R1 | better | node MIQPs stopped (wgs_report's reading, not registered) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| WG | pass (+0 of 996 (+0.00%), better 0 / worse 0) | pass (+0.0 pt) | pass (+0.0 pt) | pass (+0) | pass (+0) | pass (+0) | pass (+0) | pass (0 against 0) | pass (3 against 3) | pass (16 and 16 of 16) | **comparable** | no | 3 against 3 (within +2) |
| WS | pass (-1 of 996 (-0.10%), better 0 / worse 1) | **FAIL** (-3.7 pt) | **FAIL** (-6.7 pt) | pass (-1) | pass (+1) | pass (-1) | pass (+0) | pass (0 against 0) | pass (3 against 3) | pass (16 and 16 of 16) | **fail** | no | 3 against 3 (within +2) |
| OPTW0 | **FAIL** (-18 of 996 (-1.81%), better 0 / worse 2) | **FAIL** (-2.8 pt) | pass (+0.0 pt) | pass (-2) | pass (+2) | pass (+0) | pass (+1) | pass (0 against 0) | pass (4 against 3) | pass (16 and 16 of 16) | **fail** | no | 4 against 3 (within +2) |
| W1 | pass (+0 of 996 (+0.00%), better 0 / worse 0) | pass (+0.0 pt) | pass (+0.0 pt) | pass (+0) | pass (+0) | pass (+0) | **FAIL** (-2) | pass (0 against 0) | pass (4 against 3) | pass (16 and 16 of 16) | **fail** | no | 4 against 3 (within +2) |

Proved-only sensitivity (cases where neither tree's search stopped a solve):

- WG: 13 of 16 pairs; MAST net +0 of 774 (0.0%), better 0 / worse 0 / equal 13
- WS: 13 of 16 pairs; MAST net -1 of 774 (-0.1%), better 0 / worse 1 / equal 12
- OPTW0: 12 of 16 pairs; MAST net -18 of 719 (-2.5%), better 0 / worse 2 / equal 10
- W1: 11 of 16 pairs; MAST net +0 of 664 (0.0%), better 0 / worse 0 / equal 11

### 5 + 1, seeds 82-86

| set | arm | cases | MAST accuracy | net vs OPT | better / worse / equal | p (worse) | right paths | behind cabinets | exact cabinet lines | exact trees | false lines | F1 (mean) | certified: correct / wrong / unchecked | search-stopped trees |
| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: |
| all | OPT | 80 | 98.9% (4927/4980) | - | - | - | 93.3% | 88.5% | 89/100 | 63 | 12 | 0.992 | 51 / 2 / 0 | 15 |
| all | WG | 80 | 99.4% (4952/4980) | +25 | 3 / 0 / 77 | 1.000 | 93.8% | 89.3% | 90/100 | 64 | 12 | 0.992 | 52 / 2 / 0 | 13 |
| all | WS | 80 | 99.5% (4955/4980) | +28 | 3 / 1 / 76 | 0.938 | 93.2% | 88.2% | 89/100 | 64 | 13 | 0.992 | 52 / 1 / 0 | 15 |
| all | OPTW0 | 80 | 98.3% (4893/4980) | -34 | 4 / 7 / 69 | 0.274 | 92.0% | 88.5% | 90/100 | 58 | 18 | 0.990 | 57 / 2 / 0 | 17 |
| A | OPT | 40 | 98.4% (2449/2490) | - | - | - | 92.7% | 87.1% | 44/50 | 31 | 6 | 0.991 | 25 / 1 / 0 | 4 |
| A | WG | 40 | 99.3% (2472/2490) | +23 | 2 / 0 / 38 | 1.000 | 93.6% | 88.7% | 45/50 | 31 | 6 | 0.992 | 27 / 1 / 0 | 2 |
| A | WS | 40 | 99.4% (2475/2490) | +26 | 2 / 1 / 37 | 0.875 | 92.4% | 86.4% | 44/50 | 31 | 7 | 0.991 | 27 / 0 / 0 | 4 |
| A | OPTW0 | 40 | 98.1% (2442/2490) | -7 | 3 / 4 / 33 | 0.500 | 91.9% | 88.8% | 45/50 | 28 | 9 | 0.989 | 29 / 1 / 0 | 6 |
| M (old battery world, superseded by D20) | OPT | 40 | 99.5% (2478/2490) | - | - | - | 93.9% | 89.9% | 45/50 | 32 | 6 | 0.992 | 26 / 1 / 0 | 11 |
| M (old battery world, superseded by D20) | WG | 40 | 99.6% (2480/2490) | +2 | 1 / 0 / 39 | 1.000 | 94.1% | 89.9% | 45/50 | 33 | 6 | 0.993 | 25 / 1 / 0 | 11 |
| M (old battery world, superseded by D20) | WS | 40 | 99.6% (2480/2490) | +2 | 1 / 0 / 39 | 1.000 | 94.1% | 89.9% | 45/50 | 33 | 6 | 0.993 | 25 / 1 / 0 | 11 |
| M (old battery world, superseded by D20) | OPTW0 | 40 | 98.4% (2451/2490) | -27 | 1 / 3 / 36 | 0.312 | 92.1% | 88.2% | 45/50 | 30 | 9 | 0.991 | 28 / 1 / 0 | 11 |

R1 against OPT at 5 + 1, seeds 82-86: descriptive (80 cases; the registered verdict is on the 96 pooled).

| arm | MAST | right paths | behind cabinets | exact trees | false lines | cabinet lines | certified | wrong cert. (full check) | search-stopped trees | complete | R1 | better | node MIQPs stopped (wgs_report's reading, not registered) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| WG | pass (+25 of 4980 (+0.50%), better 3 / worse 0) | pass (+0.5 pt) | pass (+0.8 pt) | pass (+1) | pass (+0) | pass (+1) | pass (+1) | pass (2 against 2) | pass (13 against 15) | pass (80 and 80 of 80) | **comparable** | yes | 17 against 18 (within +2) |
| WS | pass (+28 of 4980 (+0.56%), better 3 / worse 1) | pass (-0.1 pt) | pass (-0.3 pt) | pass (+1) | pass (+1) | pass (+0) | pass (+1) | pass (1 against 2) | pass (15 against 15) | pass (80 and 80 of 80) | **comparable** | yes | 18 against 18 (within +2) |
| OPTW0 | **FAIL** (-34 of 4980 (-0.68%), better 4 / worse 7) | **FAIL** (-1.3 pt) | pass (+0.0 pt) | **FAIL** (-5) | **FAIL** (+6) | pass (+1) | pass (+6) | pass (2 against 2) | pass (17 against 15) | pass (80 and 80 of 80) | **fail** | no | 20 against 18 (within +2) |

Proved-only sensitivity (cases where neither tree's search stopped a solve):

- WG: 62 of 80 pairs; MAST net +2 of 3736 (0.1%), better 1 / worse 0 / equal 61
- WS: 62 of 80 pairs; MAST net +1 of 3736 (0.0%), better 1 / worse 1 / equal 60
- OPTW0: 61 of 80 pairs; MAST net -59 of 3649 (-1.6%), better 1 / worse 7 / equal 53

### 5 + 1, pooled

| set | arm | cases | MAST accuracy | net vs OPT | better / worse / equal | p (worse) | right paths | behind cabinets | exact cabinet lines | exact trees | false lines | F1 (mean) | certified: correct / wrong / unchecked | search-stopped trees |
| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: |
| all | OPT | 96 | 99.1% (5922/5976) | - | - | - | 94.4% | 90.3% | 109/120 | 78 | 12 | 0.993 | 61 / 2 / 0 | 18 |
| all | WG | 96 | 99.5% (5947/5976) | +25 | 3 / 0 / 93 | 1.000 | 94.8% | 91.0% | 110/120 | 79 | 12 | 0.993 | 62 / 2 / 0 | 16 |
| all | WS | 96 | 99.5% (5949/5976) | +27 | 3 / 2 / 91 | 0.812 | 93.7% | 88.9% | 108/120 | 78 | 14 | 0.992 | 62 / 1 / 0 | 18 |
| all | OPTW0 | 96 | 98.2% (5870/5976) | -52 | 4 / 9 / 83 | 0.133 | 92.8% | 90.3% | 110/120 | 71 | 20 | 0.991 | 68 / 2 / 0 | 21 |
| all | W1 | 16 | 99.9% (995/996) | +0 | 0 / 0 / 16 | 1.000 | 99.7% | 99.5% | 20/20 | 15 | 0 | 0.998 | 8 / 0 / 0 | 4 |
| A | OPT | 48 | 98.6% (2946/2988) | - | - | - | 93.8% | 89.1% | 54/60 | 38 | 6 | 0.992 | 29 / 1 / 0 | 5 |
| A | WG | 48 | 99.4% (2969/2988) | +23 | 2 / 0 / 46 | 1.000 | 94.6% | 90.4% | 55/60 | 38 | 6 | 0.993 | 31 / 1 / 0 | 3 |
| A | WS | 48 | 99.5% (2972/2988) | +26 | 2 / 1 / 45 | 0.875 | 93.5% | 88.5% | 54/60 | 38 | 7 | 0.992 | 31 / 0 / 0 | 5 |
| A | OPTW0 | 48 | 98.1% (2930/2988) | -16 | 3 / 5 / 40 | 0.363 | 92.7% | 90.5% | 55/60 | 34 | 10 | 0.990 | 34 / 1 / 0 | 7 |
| A | W1 | 8 | 99.8% (497/498) | +0 | 0 / 0 / 8 | 1.000 | 99.4% | 98.9% | 10/10 | 7 | 0 | 0.996 | 3 / 0 / 0 | 2 |
| M (old battery world, superseded by D20) | OPT | 48 | 99.6% (2976/2988) | - | - | - | 94.9% | 91.5% | 55/60 | 40 | 6 | 0.994 | 32 / 1 / 0 | 13 |
| M (old battery world, superseded by D20) | WG | 48 | 99.7% (2978/2988) | +2 | 1 / 0 / 47 | 1.000 | 95.0% | 91.5% | 55/60 | 41 | 6 | 0.994 | 31 / 1 / 0 | 13 |
| M (old battery world, superseded by D20) | WS | 48 | 99.6% (2977/2988) | +1 | 1 / 1 / 46 | 0.750 | 93.8% | 89.3% | 54/60 | 40 | 7 | 0.993 | 31 / 1 / 0 | 13 |
| M (old battery world, superseded by D20) | OPTW0 | 48 | 98.4% (2940/2988) | -36 | 1 / 4 / 43 | 0.188 | 93.0% | 90.2% | 55/60 | 37 | 10 | 0.992 | 34 / 1 / 0 | 14 |
| M (old battery world, superseded by D20) | W1 | 8 | 100.0% (498/498) | +0 | 0 / 0 / 8 | 1.000 | 100.0% | 100.0% | 10/10 | 8 | 0 | 1.000 | 5 / 0 / 0 | 2 |

R1 against OPT at 5 + 1, pooled: the registered verdict.

| arm | MAST | right paths | behind cabinets | exact trees | false lines | cabinet lines | certified | wrong cert. (full check) | search-stopped trees | complete | R1 | better | node MIQPs stopped (wgs_report's reading, not registered) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| WG | pass (+25 of 5976 (+0.42%), better 3 / worse 0) | pass (+0.4 pt) | pass (+0.7 pt) | pass (+1) | pass (+0) | pass (+1) | pass (+1) | pass (2 against 2) | pass (16 against 18) | pass (96 and 96 of 96) | **comparable** | yes | 20 against 21 (within +2) |
| WS | pass (+27 of 5976 (+0.45%), better 3 / worse 2) | pass (-0.7 pt) | **FAIL** (-1.4 pt) | pass (+0) | pass (+2) | pass (-1) | pass (+1) | pass (1 against 2) | pass (18 against 18) | pass (96 and 96 of 96) | **fail** | no | 21 against 21 (within +2) |
| OPTW0 | **FAIL** (-52 of 5976 (-0.87%), better 4 / worse 9) | **FAIL** (-1.6 pt) | pass (+0.0 pt) | **FAIL** (-7) | **FAIL** (+8) | pass (+1) | pass (+7) | pass (2 against 2) | **FAIL** (21 against 18) | pass (96 and 96 of 96) | **fail** | no | 24 against 21 (over +2) |
| W1 | pass (+0 of 996 (+0.00%), better 0 / worse 0) | pass (+0.0 pt) | pass (+0.0 pt) | pass (+0) | pass (+0) | pass (+0) | **FAIL** (-2) | pass (0 against 0) | pass (4 against 3) | **FAIL** (16 and 96 of 96) | **fail** | no | 4 against 3 (within +2) |

Proved-only sensitivity (cases where neither tree's search stopped a solve):

- WG: 75 of 96 pairs; MAST net +2 of 4510 (0.0%), better 1 / worse 0 / equal 74
- WS: 75 of 96 pairs; MAST net +0 of 4510 (0.0%), better 1 / worse 2 / equal 72
- OPTW0: 73 of 96 pairs; MAST net -77 of 4368 (-1.8%), better 1 / worse 9 / equal 63
- W1: 11 of 16 pairs; MAST net +0 of 664 (0.0%), better 0 / worse 0 / equal 11

### 5 + 1: paired MAST differences against OPT, and the solves they rest on

Stopped: the tree's search stopped a topology solve (first tree, node, Re-selection or swap MIQP); the largest stopped gap in H (DUAL: relative node gaps only, its records hold no H gap); >= m: a stopped gap of at least m = 4.6 H.

| case | n | arm | kept: arm / OPT | difference | cabinet lines: arm / ref | arm stopped (max gap) | ref stopped (max gap) | rests on a stopped solve |
| --- | ---: | --- | --- | ---: | --- | --- | --- | --- |
| A2p_1_s83 | 74 | WG | 70 / 68 | +2 | 1 / 1 | no | yes (rel 0.0138) | yes |
| A2p_1_s84 | 74 | WG | 73 / 52 | +21 | 1 / 0 | yes (rel 0.0048) | yes (rel 0.0020) | yes |
| M1_0_s85 | 52 | WG | 52 / 50 | +2 | 1 / 1 | no | no | no (all proved) |
| M1_1_s81 | 52 | WS | 51 / 52 | -1 | 0 / 1 | no | no | no (all proved) |
| A2p_1_s83 | 74 | WS | 74 / 68 | +6 | 2 / 1 | yes (rel 0.0044) | yes (rel 0.0138) | yes |
| A2p_1_s84 | 74 | WS | 73 / 52 | +21 | 1 / 0 | no | yes (rel 0.0020) | yes |
| M1_0_s85 | 52 | WS | 52 / 50 | +2 | 1 / 1 | no | no | no (all proved) |
| A2p_1_s86 | 74 | WS | 73 / 74 | -1 | 0 / 2 | no | no | no (all proved) |
| N0_1_s81 | 55 | OPTW0 | 46 / 55 | -9 | 0 / 0 | no | no | no (all proved) |
| M0_1_s81 | 55 | OPTW0 | 46 / 55 | -9 | 0 / 0 | no | no | no (all proved) |
| A1_0_s82 | 52 | OPTW0 | 49 / 52 | -3 | 1 / 1 | no | no | no (all proved) |
| M1_0_s82 | 52 | OPTW0 | 38 / 52 | -14 | 1 / 1 | no | no | no (all proved) |
| A2p_1_s83 | 74 | OPTW0 | 70 / 68 | +2 | 1 / 1 | yes (rel 0.0221) | yes (rel 0.0138) | yes |
| N0_0_s83 | 55 | OPTW0 | 41 / 55 | -14 | 0 / 0 | no | no | no (all proved) |
| M0_0_s83 | 55 | OPTW0 | 46 / 55 | -9 | 0 / 0 | no | no | no (all proved) |
| A2p_1_s84 | 74 | OPTW0 | 73 / 52 | +21 | 1 / 0 | yes (rel 0.0074) | yes (rel 0.0020) | yes |
| N0_0_s84 | 55 | OPTW0 | 49 / 55 | -6 | 0 / 0 | no | no | no (all proved) |
| M0_0_s84 | 55 | OPTW0 | 49 / 55 | -6 | 0 / 0 | no | no | no (all proved) |
| A2p_1_s85 | 74 | OPTW0 | 74 / 72 | +2 | 2 / 2 | yes (rel 0.0033) | no | yes |
| N0_0_s85 | 55 | OPTW0 | 46 / 55 | -9 | 0 / 0 | no | no | no (all proved) |
| M1_0_s85 | 52 | OPTW0 | 52 / 50 | +2 | 1 / 1 | no | no | no (all proved) |

- WG: 3 cases differ from OPT; 2 rest on a stopped solve, 1 on proved solves only
- WS: 5 cases differ from OPT; 2 rest on a stopped solve, 3 on proved solves only
- OPTW0: 13 cases differ from OPT; 3 rest on a stopped solve, 10 on proved solves only
- W1: 0 cases differ from OPT; 0 rest on a stopped solve, 0 on proved solves only

### 5 + 1: solver

| arm | trees | search-stopped trees | first-tree MIQPs stopped | node MIQPs proved / all | stopped node MIQPs: largest gap / gap >= m | Re-selection MIQPs stopped / all | node_solves stopped (row field) |
| --- | ---: | ---: | ---: | --- | --- | --- | --- |
| OPT | 96 | 18 | 0 | 4063 / 4084 | rel 0.0497 / n.a. (no H gap logged) | 0 / 280 | - |
| WG | 96 | 16 | 0 | 3913 / 3933 | rel 0.0292 / n.a. (no H gap logged) | 0 / 276 | - |
| WS | 96 | 18 | 0 | 4005 / 4026 | rel 0.0210 / n.a. (no H gap logged) | 0 / 282 | - |
| OPTW0 | 96 | 21 | 0 | 4139 / 4163 | rel 0.0295 / n.a. (no H gap logged) | 0 / 305 | - |
| W1 | 16 | 4 | 0 | 764 / 768 | rel 0.0187 / n.a. (no H gap logged) | 0 / 51 | - |

### 5 + 1: certificates by source

| arm | trees | with false cabinet lines | false cabinet lines | checked by a full check (of them: an identical tree on the same data in another file) | no false cabinet line | unchecked trees | DUAL reused (x5 day) | reused, load leaf differs (recompute) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| OPT | 96 | 9 | 10 | 9 (0) | 87 | 0 | 92 | 0  |
| WG | 96 | 9 | 10 | 9 (0) | 87 | 0 | 90 | 0  |
| WS | 96 | 10 | 12 | 10 (0) | 86 | 0 | 91 | 0  |
| OPTW0 | 96 | 17 | 18 | 17 (0) | 79 | 0 | 88 | 0  |
| W1 | 16 | 0 | 0 | 0 (0) | 16 | 0 | 16 | 0  |

### 5 + 1: DUAL checks

| arm | records | ok_a | loop_arm | select_price | path N / L | my MAST = end file's | runs not stable | passes with the cap reached | reused certificates: end's logged_certs = x5 day's |
| --- | ---: | ---: | --- | --- | --- | ---: | ---: | ---: | ---: |
| OPT | 96 | 96 | W2 | '' | 94 / 2 | 96 | 0 | 0 | 92 of 92 |
| WG | 96 | 96 | WG | 'gen' | 94 / 2 | 96 | 0 | 0 | 90 of 90 |
| WS | 96 | 96 | WS | 'start' | 94 / 2 | 96 | 0 | 0 | 91 of 91 |
| OPTW0 | 96 | 96 | W0 | '' | 93 / 3 | 96 | 0 | 0 | 88 of 88 |
| W1 | 16 | 16 | W1 | '' | 16 / 0 | 16 | 0 | 0 | 16 of 16 |

