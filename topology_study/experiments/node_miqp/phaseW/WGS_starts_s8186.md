# WG against OPT at 8 + 0, 6 + 0, 5 + 0 and 5 + 1 (seeds 81,82-86; reference OPT)

Inputs (label: point files); arm names found in the x + 0 rows:

- OPT: starts starts_OPT_s81.jsonl, starts_OPT_s8286.jsonl (5 + 0 96)
- WG: starts starts_WG_s8186.jsonl (5 + 0 96)
- OPTW0: starts starts_OPTW0_s81.jsonl, starts_OPTW0_s8286.jsonl (5 + 0 96)
- full-check logs: chain_OPT_s81.log, chain_OPTW0_s81.log, chain_OPTW0_s8286.log, chain_WG_s81.log, chain_OPT_s8286.log, opt2_wrong_d86.log, opt2_wrong_x5.log; files covered: d6_OPTW0_s81.jsonl, d6_OPTW0_s8286.jsonl, d6_OPT_s81.jsonl, d6_WG_s81.jsonl, d8_OPTW0_s81.jsonl, d8_OPTW0_s8286.jsonl, d8_OPT_s81.jsonl, d8_WG_s81.jsonl, x5_OPTW0_s81.jsonl, x5_OPTW0_s8286.jsonl, x5_OPT_s81.jsonl

MAST accuracy = 1 - D/n (D the MAST distance, n meters). Certificates: correct = certified true cabinet lines; wrong = certified false cabinet lines (full check); unchecked = false cabinet lines with no full-check result (never counted as correct). R1 verdicts: comparable / fail / undecided (unchecked certificates could decide a criterion); better as registered.

## 5 + 0

The starts rows' start trees (Algorithm 1 on the 120 passive hours).

### 5 + 0, seed 81

| set | arm | cases | MAST accuracy | net vs OPT | better / worse / equal | p (worse) | right paths | behind cabinets | exact cabinet lines | exact trees | false lines | F1 (mean) | certified: correct / wrong / unchecked | search-stopped trees |
| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: |
| all | OPT | 16 | 93.7% (933/996) | - | - | - | 73.0% | 55.4% | 12/20 | 3 | 9 | 0.951 | 2 / 0 / 7 | 8 |
| all | WG | 16 | 96.1% (957/996) | +24 | 2 / 0 / 14 | 1.000 | 73.6% | 56.5% | 12/20 | 3 | 10 | 0.953 | 2 / 0 / 8 | 8 |
| all | OPTW0 | 16 | 95.8% (954/996) | +21 | 4 / 1 / 11 | 0.969 | 74.2% | 56.5% | 12/20 | 5 | 11 | 0.956 | 3 / 0 / 9 | 7 |
| A | OPT | 8 | 97.0% (483/498) | - | - | - | 80.3% | 67.0% | 7/10 | 3 | 5 | 0.958 | 2 / 0 / 3 | 2 |
| A | WG | 8 | 97.6% (486/498) | +3 | 1 / 0 / 7 | 1.000 | 81.5% | 69.2% | 7/10 | 3 | 4 | 0.969 | 2 / 0 / 3 | 2 |
| A | OPTW0 | 8 | 98.0% (488/498) | +5 | 1 / 0 / 7 | 1.000 | 82.1% | 69.2% | 7/10 | 4 | 4 | 0.973 | 3 / 0 / 3 | 2 |
| M | OPT | 8 | 90.4% (450/498) | - | - | - | 65.7% | 43.8% | 5/10 | 0 | 4 | 0.943 | 0 / 0 / 4 | 6 |
| M | WG | 8 | 94.6% (471/498) | +21 | 1 / 0 / 7 | 1.000 | 65.7% | 43.8% | 5/10 | 0 | 6 | 0.937 | 0 / 0 / 5 | 6 |
| M | OPTW0 | 8 | 93.6% (466/498) | +16 | 3 / 1 / 4 | 0.938 | 66.3% | 43.8% | 5/10 | 1 | 7 | 0.940 | 0 / 0 / 6 | 5 |

R1 against OPT at 5 + 0, seed 81: descriptive (16 cases; the registered verdict is on the 96 pooled).

| arm | MAST | right paths | behind cabinets | exact trees | false lines | cabinet lines | certified | wrong cert. (full check) | search-stopped trees | complete | R1 | better | node MIQPs stopped (wgs_report's reading, not registered) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| WG | pass (+24 of 996 (+2.41%), better 2 / worse 0) | pass (+0.6 pt) | pass (+1.1 pt) | pass (+0) | pass (+1) | pass (+0) | pass (+0) | **UNDECIDED** (0 against 0 (unchecked false cabinet lines: arm 8, reference 7; trees needing recomputation: 0, 0)) | pass (8 against 8) | pass (16 and 16 of 16) | **undecided** | no | 15 against 18 (within +2) |
| OPTW0 | pass (+21 of 996 (+2.11%), better 4 / worse 1) | pass (+1.2 pt) | pass (+1.1 pt) | pass (+2) | pass (+2) | pass (+0) | pass (+1) | **UNDECIDED** (0 against 0 (unchecked false cabinet lines: arm 9, reference 7; trees needing recomputation: 0, 0)) | pass (7 against 8) | pass (16 and 16 of 16) | **undecided** | no | 13 against 18 (within +2) |

Proved-only sensitivity (cases where neither tree's search stopped a solve):

- WG: 8 of 16 pairs; MAST net +3 of 457 (0.7%), better 1 / worse 0 / equal 7
- OPTW0: 8 of 16 pairs; MAST net +5 of 457 (1.1%), better 1 / worse 0 / equal 7

### 5 + 0, seeds 82-86

| set | arm | cases | MAST accuracy | net vs OPT | better / worse / equal | p (worse) | right paths | behind cabinets | exact cabinet lines | exact trees | false lines | F1 (mean) | certified: correct / wrong / unchecked | search-stopped trees |
| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: |
| all | OPT | 80 | 95.3% (4746/4980) | - | - | - | 75.8% | 60.2% | 66/100 | 29 | 53 | 0.952 | 18 / 0 / 32 | 35 |
| all | WG | 80 | 94.9% (4725/4980) | -21 | 1 / 5 / 74 | 0.109 | 74.7% | 58.2% | 64/100 | 29 | 52 | 0.951 | 18 / 0 / 32 | 34 |
| all | OPTW0 | 80 | 93.5% (4658/4980) | -88 | 15 / 10 / 55 | 0.885 | 72.1% | 58.1% | 66/100 | 29 | 67 | 0.953 | 20 / 0 / 45 | 35 |
| A | OPT | 40 | 97.6% (2429/2490) | - | - | - | 83.7% | 72.1% | 37/50 | 23 | 18 | 0.974 | 14 / 0 / 12 | 10 |
| A | WG | 40 | 97.2% (2421/2490) | -8 | 0 / 1 / 39 | 0.500 | 82.5% | 69.9% | 36/50 | 23 | 18 | 0.973 | 14 / 0 / 12 | 9 |
| A | OPTW0 | 40 | 93.7% (2334/2490) | -95 | 3 / 7 / 30 | 0.172 | 76.7% | 66.0% | 36/50 | 21 | 26 | 0.970 | 15 / 0 / 20 | 11 |
| M | OPT | 40 | 93.1% (2317/2490) | - | - | - | 67.9% | 48.3% | 29/50 | 6 | 35 | 0.929 | 4 / 0 / 20 | 25 |
| M | WG | 40 | 92.5% (2304/2490) | -13 | 1 / 4 / 35 | 0.188 | 66.9% | 46.4% | 28/50 | 6 | 34 | 0.930 | 4 / 0 / 20 | 25 |
| M | OPTW0 | 40 | 93.3% (2324/2490) | +7 | 12 / 3 / 25 | 0.996 | 67.6% | 50.1% | 30/50 | 8 | 41 | 0.936 | 5 / 0 / 25 | 24 |

R1 against OPT at 5 + 0, seeds 82-86: descriptive (80 cases; the registered verdict is on the 96 pooled).

| arm | MAST | right paths | behind cabinets | exact trees | false lines | cabinet lines | certified | wrong cert. (full check) | search-stopped trees | complete | R1 | better | node MIQPs stopped (wgs_report's reading, not registered) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| WG | **FAIL** (-21 of 4980 (-0.42%), better 1 / worse 5) | **FAIL** (-1.1 pt) | **FAIL** (-2.0 pt) | pass (+0) | pass (-1) | **FAIL** (-2) | pass (+0) | **UNDECIDED** (0 against 0 (unchecked false cabinet lines: arm 32, reference 32; trees needing recomputation: 0, 0)) | pass (34 against 35) | pass (80 and 80 of 80) | **fail** | no | 111 against 139 (within +2) |
| OPTW0 | **FAIL** (-88 of 4980 (-1.77%), better 15 / worse 10) | **FAIL** (-3.7 pt) | **FAIL** (-2.1 pt) | pass (+0) | **FAIL** (+14) | pass (+0) | pass (+2) | **UNDECIDED** (0 against 0 (unchecked false cabinet lines: arm 45, reference 32; trees needing recomputation: 0, 0)) | pass (35 against 35) | pass (80 and 80 of 80) | **fail** | no | 95 against 139 (within +2) |

Proved-only sensitivity (cases where neither tree's search stopped a solve):

- WG: 43 of 80 pairs; MAST net +0 of 2511 (0.0%), better 0 / worse 0 / equal 43
- OPTW0: 43 of 80 pairs; MAST net -116 of 2511 (-4.6%), better 1 / worse 9 / equal 33

### 5 + 0, pooled

| set | arm | cases | MAST accuracy | net vs OPT | better / worse / equal | p (worse) | right paths | behind cabinets | exact cabinet lines | exact trees | false lines | F1 (mean) | certified: correct / wrong / unchecked | search-stopped trees |
| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: |
| all | OPT | 96 | 95.0% (5679/5976) | - | - | - | 75.3% | 59.4% | 78/120 | 32 | 62 | 0.951 | 20 / 0 / 39 | 43 |
| all | WG | 96 | 95.1% (5682/5976) | +3 | 3 / 5 / 88 | 0.363 | 74.5% | 57.9% | 76/120 | 32 | 62 | 0.952 | 20 / 0 / 40 | 42 |
| all | OPTW0 | 96 | 93.9% (5612/5976) | -67 | 19 / 11 / 66 | 0.951 | 72.5% | 57.8% | 78/120 | 34 | 78 | 0.953 | 23 / 0 / 54 | 42 |
| A | OPT | 48 | 97.5% (2912/2988) | - | - | - | 83.2% | 71.3% | 44/60 | 26 | 23 | 0.971 | 16 / 0 / 15 | 12 |
| A | WG | 48 | 97.3% (2907/2988) | -5 | 1 / 1 / 46 | 0.750 | 82.3% | 69.7% | 43/60 | 26 | 22 | 0.973 | 16 / 0 / 15 | 11 |
| A | OPTW0 | 48 | 94.4% (2822/2988) | -90 | 4 / 7 / 37 | 0.274 | 77.6% | 66.5% | 43/60 | 25 | 30 | 0.970 | 18 / 0 / 23 | 13 |
| M | OPT | 48 | 92.6% (2767/2988) | - | - | - | 67.5% | 47.5% | 34/60 | 6 | 39 | 0.932 | 4 / 0 / 24 | 31 |
| M | WG | 48 | 92.9% (2775/2988) | +8 | 2 / 4 / 42 | 0.344 | 66.7% | 46.0% | 33/60 | 6 | 40 | 0.931 | 4 / 0 / 25 | 31 |
| M | OPTW0 | 48 | 93.4% (2790/2988) | +23 | 15 / 4 / 29 | 0.998 | 67.4% | 49.1% | 35/60 | 9 | 48 | 0.936 | 5 / 0 / 31 | 29 |

R1 against OPT at 5 + 0, pooled: the registered verdict.

| arm | MAST | right paths | behind cabinets | exact trees | false lines | cabinet lines | certified | wrong cert. (full check) | search-stopped trees | complete | R1 | better | node MIQPs stopped (wgs_report's reading, not registered) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| WG | pass (+3 of 5976 (+0.05%), better 3 / worse 5) | pass (-0.8 pt) | **FAIL** (-1.5 pt) | pass (+0) | pass (+0) | **FAIL** (-2) | pass (+0) | **UNDECIDED** (0 against 0 (unchecked false cabinet lines: arm 40, reference 39; trees needing recomputation: 0, 0)) | pass (42 against 43) | pass (96 and 96 of 96) | **fail** | no | 126 against 157 (within +2) |
| OPTW0 | **FAIL** (-67 of 5976 (-1.12%), better 19 / worse 11) | **FAIL** (-2.9 pt) | **FAIL** (-1.6 pt) | pass (+2) | **FAIL** (+16) | pass (+0) | pass (+3) | **UNDECIDED** (0 against 0 (unchecked false cabinet lines: arm 54, reference 39; trees needing recomputation: 0, 0)) | pass (42 against 43) | pass (96 and 96 of 96) | **fail** | no | 108 against 157 (within +2) |

Proved-only sensitivity (cases where neither tree's search stopped a solve):

- WG: 51 of 96 pairs; MAST net +3 of 2968 (0.1%), better 1 / worse 0 / equal 50
- OPTW0: 51 of 96 pairs; MAST net -111 of 2968 (-3.7%), better 2 / worse 9 / equal 40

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

- WG: 8 cases differ from OPT; 7 rest on a stopped solve, 1 on proved solves only
- OPTW0: 30 cases differ from OPT; 19 rest on a stopped solve, 11 on proved solves only

### 5 + 0: solver

| arm | trees | search-stopped trees | first-tree MIQPs stopped | node MIQPs proved / all | stopped node MIQPs: largest gap / gap >= m | Re-selection MIQPs stopped / all | node_solves stopped (row field) |
| --- | ---: | ---: | ---: | --- | --- | --- | --- |
| OPT | 96 | 43 | 0 | 3824 / 3981 | 1016.68 H / 156 | 0 / 206 | - |
| WG | 96 | 42 | 0 | 3871 / 3997 | 1016.68 H / 126 | 0 / 206 | - |
| OPTW0 | 96 | 42 | 0 | 3947 / 4055 | 1016.68 H / 105 | 0 / 222 | - |

### 5 + 0: certificates by source

| arm | trees | with false cabinet lines | false cabinet lines | checked by a full check (of them: an identical tree on the same data in another file) | no false cabinet line | unchecked trees | DUAL reused (x5 day) | reused, load leaf differs (recompute) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| OPT | 96 | 32 | 39 | 0 (0) | 64 | 32 | 0 | 0  |
| WG | 96 | 32 | 40 | 0 (0) | 64 | 32 | 0 | 0  |
| OPTW0 | 96 | 41 | 54 | 0 (0) | 55 | 41 | 0 | 0  |

Unchecked trees (their false cabinet lines' certificates unknown; the row's restricted check, false lines over half the meters only, in brackets where logged):

- OPT M1_0_s81: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT A2p_1_s81: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT A2p_0_s81: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT M2p_0_s81: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT M2s_0_s81: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT M2p_1_s81: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT A2p_0_s83: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT A2p_1_s84: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT M2p_1_s82: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT M2p_0_s83: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT A2p_1_s83: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT A2p_0_s85: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT A2p_0_s86: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT M2p_0_s85: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT A2p_1_s85: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT M2p_1_s83: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT A2p_1_s86: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT M2p_0_s86: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT M2p_0_s84: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT A2s2_0_s84: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT M2s_0_s84: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT M2s_0_s85: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT M2p_1_s84: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT M2s_0_s86: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT M2p_1_s86: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT M1_0_s82: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT M1_1_s82: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT A1_1_s85: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT M1_1_s85: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT M1_0_s86: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT M1_1_s86: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPT M1_0_s85: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG A2p_1_s81: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG A2p_0_s81: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG A2p_0_s83: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG M2p_0_s81: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG A2p_1_s84: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG M2p_1_s82: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG M2p_0_s83: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG A2p_0_s86: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG A2p_0_s85: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG M2p_1_s81: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG A2p_1_s83: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG M2p_0_s85: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG M2p_0_s84: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG A2p_1_s86: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG A2p_1_s85: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG M2p_0_s86: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG M2p_1_s83: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG A2s2_0_s84: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG M2p_1_s86: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG M2s_0_s84: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG M2s_0_s81: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG M2s_0_s85: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG M2s_0_s86: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG M2p_1_s84: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG M1_0_s82: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG M1_0_s81: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG M1_1_s82: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG A1_1_s85: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG M1_1_s85: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG M1_0_s86: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG M1_1_s86: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- WG M1_0_s85: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M1_0_s81: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 A2p_1_s81: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M2p_0_s81: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 A2p_0_s81: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M2s_0_s81: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M2p_1_s81: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 A2p_0_s86: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 A2p_0_s85: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 A2p_0_s83: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M2p_0_s85: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 A2p_1_s86: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 A2p_1_s84: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M2p_0_s86: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 A2p_1_s85: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M2p_1_s82: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 A2p_1_s83: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M2p_0_s83: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 A2s2_0_s84: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M2p_1_s84: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M2s_0_s84: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 N0_1_s82: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 A2s2_0_s86: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M2s_0_s85: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M2p_1_s86: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 N0_0_s85: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 N0_0_s83: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M2p_1_s83: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M0_0_s83: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 A1_0_s82: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 N0_1_s86: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M0_1_s85: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M1_0_s82: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M2s_0_s86: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M1_1_s82: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M1_0_s84: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 A1_1_s85: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 A1_0_s85: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M1_1_s85: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M1_1_s86: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M1_0_s85: 1 false cabinet line(s); unchecked [row's restricted wrong: 0]
- OPTW0 M1_0_s86: 2 false cabinet line(s); unchecked [row's restricted wrong: 0]

