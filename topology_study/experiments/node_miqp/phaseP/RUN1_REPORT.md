# Phase P, run 1: results (2026-12-16)

The plan, the readings of P1 and P2 and the predictions were recorded before any row (EXPERIMENTS.md, "Phase P").
The day-end rules are reported apart: `DAY_END_RULES_s8486.md` (seeds 84-86) and `DAY_END_RULES_s8186.md` (the
recorded criteria on seeds 81-86).

## How it was made

- `phaseP.sh PART=dev` (notes 1302e23, md5 873889e9) from `~/Topo_P` at code 5adcc02 on the server.
  - Launched by the coordinator 2026-12-15 19:33:49 UTC on the user's "run".
  - Preflight passed at 19:36: pytest 496 passed, XD's settings equal to the tag's, the arms as stated, no seed-93/94
    row.
  - "phaseP: all done" at 2026-12-16 01:43:50 UTC: 29 groups, all exit 0, none retried.
  - All 55 files copied here, md5 identical to the box; the box was stopped.
- The scratchpad's `phaseP_report.py` (read only) wrote everything from "# Phase P, run 1" down, on phase O's and
  phase N's report code.
- `diagnostics/arm_compare.py --builders` gave SB and the builders beside VAS (below).

## Reading

**P1 (seeds 84-86): VAS is comparable to XD at all four points, by phase O's recorded reading.**

| point | MAST XD / VAS | VAS against XD: net meters (better / worse) | cabinet lines XD / VAS of 60 | false lines XD / VAS | wrong cert. (full) XD / VAS |
| --- | --- | --- | --- | --- | --- |
| 8 + 0 | 98.1 / 98.0% | -5 (2 / 1) | 47 / 47 | 12 / 13 | 1 / 1 |
| 6 + 0 | 96.6 / 96.6% | -1 (3 / 1) | 43 / 43 | 20 / 21 | 0 / 0 |
| 5 + 0 | 93.7 / 93.7% | +2 (3 / 1) | 35 / 35 | 38 / 39 | 0 / 0 |
| 5 + 1 | 98.0 / 97.8% | -6 (1 / 2) | 47 / 48 | 13 / 13 | 0 / 0 |

- Every other criterion passes at every point:
  - right paths and behind cabinets within 0.4 pt;
  - exact trees within 1; certified within 1;
  - search-stopped trees equal at x + 0, 8 against 7 at 5 + 1;
  - 5 + 1 worse than its own 6 + 0 in 3 cases against XD's 1.
- **At 8 + 0 and 6 + 0, VAS's tree is XD's tree plus the lines XD's prune cut, in 48 of 48.** The search is shared,
  so the only difference is the end steps.
  - Across the three x + 0 points, 11 trees differ.
  - In 8, the cut line is 3 or 5 meters and true (VAS +1 or +2 meters each).
  - In 3, it is 6, 11 or 13 meters and false (VAS -3, -6, -9).
- **The one wrong certificate** is the known one: M2p_1 s86 at 8 + 0, the 21-meter line (gaps 9.05, 4.88), in XD and
  VAS alike. There is no other.
- **Baselines beside the proposed method** (same cases and days; MAST, cabinet lines of 60):

  | method | 8 + 0 | 6 + 0 |
  | --- | --- | --- |
  | VAS | 98.0%, 47 | 96.6%, 43 |
  | SB | 56.5%, 0 | 53.2%, 0 |
  | the best builder per case, chosen with the truth | 16.9%, 1 | 16.2%, 0 |
- **The noise floor:** XD here against phase M's XD on the same cases has the same trees in 48 of 48 at 8 + 0, 45 at
  6 + 0, 46 at 5 + 0 and 44 at 5 + 1. At 5 + 1 that is -26 meters (0 better / 3 worse): the probing day's own noise,
  larger than VAS against XD there (-6).
- **Predictions 3, 4 and 5 held:**
  - 8 + 0: -5 meters (2 / 1), 6 + 0: -1 (3 / 1), cabinet lines equal, VAS comparable at both;
  - comparable at 5 + 0 and 5 + 1;
  - only the known wrong certificate.

**P2 (seeds 81-83, 8 + 0): each part removed from VAS, judged by its purpose.** Dropping a part is the user's call.

| part off | arm | MAST against VAS (98.7%): net (better / worse), p (worse) | cabinet lines of 60 (VAS 56) | false lines (VAS 6) | minutes mean (VAS 12.9) | verdict |
| --- | --- | --- | --- | --- | --- | --- |
| the node MIQP | VASB | -1196 (0 / 36), 1e-11 | 0 | 21 | 4.7 | necessary |
| re-selection | VASN | -176 (1 / 20), 1e-5 | 56 | 31 | 13.8 | necessary: without prune it is what removes false lines (56 in VAS's passes) |
| the wide-node price | VASP | -100 (1 / 8), 0.02 | 58 | 13 | 12.1 | necessary for MAST; also at 6 + 0 (-99, 1 / 7, p 0.035), not shown at 5 + 0 (-83, 6 / 8, p 0.40) |
| the polish | XDE (phase N's rows) | -5 (0 / 5), 0.03 | 48 | 19 | 12.9 | necessary for cabinet lines (+8) |
| the vote pool | VAS1 | -11 (1 / 5), 0.11 | 57 | 11 | 27.4 | tractability: the first tree MIQP stops in 43 of 48 without it |
| the pass swaps | VC (phase O's rows) | -3 (0 / 1), 0.5 | 54 | 8 | 8.0 | a trade-off: 2 cabinet lines (one case) for 60% more time |
| the exact node MIQP at wide nodes | VASG (a labelled baseline) | +0 (1 / 1), 0.75 | 54 | 8 | 6.8 | a trade-off: 2 cabinet lines for twice the time |

- No wrong certificate in any P2 arm (full check), as in phase N.
- **The noise floor (prediction 2 held):**
  - VAS here = VA's phase O trees in 48 of 48. XD here = phase N's XDrep and phase M's XD in 48 of 48.
  - XDG, XDN, XDP and SBD equal their phase N trees in 48 of 48; XD1 in 47 (one case -9 meters; its first tree MIQP
    stops in 43 of 48).
- **Prediction 1:**
  - Exact for VASG, VASP, VASB and XDE.
  - VAS1 -11 against -2 predicted: XD1's one changed search above.
  - VASN -176 (1 / 20) on 48 cases, against -120 (1 / 14) predicted on the 42 cases the prediction could cover.
- VASP at 6 + 0 and 5 + 0 is read against VA's phase O rows (VAS at x + 0). XDP here against phase N's XDP there: 0
  better / 1 worse at 6 + 0, 1 / 0 at 5 + 0.

# Phase P, run 1: VAS against XD (P1, seeds 84-86) and VAS's ablation (P2, seeds 81-83)

MAST accuracy = meters kept in the root-preserving MAST with the truth / meters (pooled; A = homes, M = microgrid PCCs). 'better / worse / equal' counts cases where the arm keeps more / fewer / the same meters than the reference; p (worse) is the one-sided sign test that the arm is worse. Exact tree = the whole tree equals the truth. False lines = lines not in the truth. A search-stopped tree had a tree or node MIQP of the topology search (or a root swap) stopped at its limit. Wrong cert. (full) = wrong certificates among every false cabinet line of every tree that carries certificates (wrong_cert_check.py, run on the server after each group). Minutes include the shared search.

# P1: VAS against XD on seeds 84-86 (the same search per case at x + 0)

## 1. The four points


### 8 + 0

| arm | cases | MAST acc. A / M / all % | vs XD: net kept meters | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) | wrong cert. (full) | minutes mean / max | search-stopped trees |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | ---: |
| XD | 48 | 98.3 / 98.0 / 98.1 | - | - | - | 31 | 86.6 | 76.1 | 47 / 60 | 12 | 34 | 0 | 1 of 12 false | 12.4 / 35.4 | 10 |
| VAS | 48 | 97.7 / 98.3 / 98.0 | -5 | 2 / 1 / 45 | 0.875 | 32 | 86.4 | 75.7 | 47 / 60 | 13 | 34 | 0 | 1 of 13 false | 12.1 / 32.2 | 10 |
| SB | 48 | 56.0 / 56.9 / 56.5 | -1245 | 0 / 38 / 10 | 3.64e-12 | 10 | 42.6 | 0.0 | 0 / 60 | 19 | N/A | 0 | - | 5.1 / 23.0 | 0 |

### 6 + 0

| arm | cases | MAST acc. A / M / all % | vs XD: net kept meters | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) | wrong cert. (full) | minutes mean / max | search-stopped trees |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | ---: |
| XD | 48 | 97.5 / 95.7 / 96.6 | - | - | - | 22 | 79.6 | 65.9 | 43 / 60 | 20 | 21 | 0 | 0 of 16 false | 17.4 / 49.7 | 12 |
| VAS | 48 | 97.5 / 95.6 / 96.6 | -1 | 3 / 1 / 44 | 0.938 | 23 | 79.5 | 66.1 | 43 / 60 | 21 | 20 | 0 | 0 of 17 false | 17.0 / 48.6 | 12 |
| SB | 48 | 54.3 / 52.1 / 53.2 | -1297 | 1 / 38 / 9 | 7.28e-11 | 8 | 41.1 | 0.0 | 0 / 60 | 15 | N/A | 0 | - | 5.1 / 10.6 | 0 |

### 5 + 0

| arm | cases | MAST acc. A / M / all % | vs XD: net kept meters | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) | wrong cert. (full) | minutes mean / max | search-stopped trees |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | ---: |
| XD | 48 | 96.7 / 90.7 / 93.7 | - | - | - | 13 | 69.4 | 49.5 | 35 / 60 | 38 | 10 | 0 | 0 of 25 false | 32.4 / 178.0 | 20 |
| VAS | 48 | 96.8 / 90.7 / 93.7 | +2 | 3 / 1 / 44 | 0.938 | 14 | 69.3 | 49.2 | 35 / 60 | 39 | 10 | 0 | 0 of 27 false | 31.7 / 173.2 | 20 |

### 5 + 1

| arm | cases | MAST acc. A / M / all % | vs XD: net kept meters | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) | wrong cert. (full) | minutes mean / max | search-stopped trees |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | ---: |
| XD | 48 | 97.8 / 98.3 / 98.0 | - | - | - | 31 | 87.3 | 77.7 | 47 / 60 | 13 | 28 | 0 | 0 of 12 false | 44.3 / 126.6 | 7 |
| VAS | 48 | 97.6 / 98.1 / 97.8 | -6 | 1 / 2 / 45 | 0.5 | 30 | 87.5 | 78.7 | 48 / 60 | 13 | 27 | 0 | 0 of 13 false | 43.7 / 122.3 | 8 |

## 2. The recorded reading: VAS against XD, each criterion, each point

| criterion | 8 + 0 | 6 + 0 | 5 + 0 | 5 + 1 |
| --- | --- | --- | --- | --- |
| MAST | pass (-5 of 2988, better 2 / worse 1) | pass (-1 of 2988, better 3 / worse 1) | pass (+2 of 2988, better 3 / worse 1) | pass (-6 of 2988, better 1 / worse 2) |
| right paths | pass (-0.2 pt) | pass (-0.1 pt) | pass (-0.1 pt) | pass (+0.2 pt) |
| behind cabinets | pass (-0.4 pt) | pass (+0.2 pt) | pass (-0.4 pt) | pass (+1.0 pt) |
| exact trees | pass (+1) | pass (+1) | pass (+1) | pass (-1) |
| false lines | pass (+1) | pass (+1) | pass (+1) | pass (+0) |
| cabinet lines | pass (+0) | pass (+0) | pass (+0) | pass (+1) |
| certified | pass (+0) | pass (-1) | pass (+0) | pass (-1) |
| wrong cert. (full) | pass (1 against 1) | pass (0 against 0) | pass (0 against 0) | pass (0 against 0) |
| search-stopped | pass (10 against 10) | pass (12 against 12) | pass (20 against 20) | pass (8 against 7) |
| complete | pass (48 and 48 of 48) | pass (48 and 48 of 48) | pass (48 and 48 of 48) | pass (48 and 48 of 48) |
| 5 + 1 vs own 6 + 0 | - | - | - | pass (worse 3 against XD's 1) |

Verdict (P1): VAS is COMPARABLE to XD at all four points.

## 3. 5 + 1 against its own 6 + 0 (x + 1 against (x + 1) + 0, the same arm)

| arm | cases | better / worse / equal | net kept | questions asked (sum) | CNY a day (mean) | previous leader kept (days) |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| XD | 48 | 16 / 1 / 31 | +42 | 480 | 615.9 | 45 |
| VAS | 48 | 15 / 3 / 30 | +37 | 492 | 627.6 | 44 |

Cases where 5 + 1 is worse than the arm's own 6 + 0:
- XD: A2p_1 s86 (73 vs 74)
- VAS: A2p_1 s86 (73 vs 74), A2s2_0 s86 (63 vs 68), M2s_1 s86 (65 vs 67)

## 4. The solver check per step and kind (solve_log)

A search shared by two arms is listed once, under the arm that ran it (rows without `search_shared`); the other arm lists its own end steps and certificate. 5 + 1: the day end's solves.

### 8 + 0

| arm | step | kind | solves | proved (2) | stopped (9) | other | stopped gap in H: median / max | stopped with gap >= m | seconds |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| XD | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 367 |
| XD | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4718 |
| XD | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 1484 |
| XD | generation | node | 146 | 137 | 9 | 0 | 10.56 / 193.21 | 8 | 6125 |
| XD | reselect | bounds | 39 | 39 | 0 | 0 | - | 0 | 150 |
| XD | reselect | local | 39 | 13 | 26 | 0 | - | 0 | 364 |
| XD | reselect | tree | 39 | 39 | 0 | 0 | - | 0 | 45 |
| XD | root_swap | node | 48 | 47 | 1 | 0 | 19.77 / 19.77 | 1 | 960 |
| XD | swap | node | 1109 | 1107 | 2 | 0 | 26.40 / 26.40 | 2 | 8153 |
| XD | certificate | node | 50 | 49 | 1 | 0 | 63.27 / 63.27 | 1 | 752 |
| VAS | certificate | node | 50 | 49 | 1 | 0 | 63.27 / 63.27 | 1 | 703 |

### 6 + 0

| arm | step | kind | solves | proved (2) | stopped (9) | other | stopped gap in H: median / max | stopped with gap >= m | seconds |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| XD | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 362 |
| XD | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4727 |
| XD | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 823 |
| XD | generation | node | 211 | 190 | 21 | 0 | 102.44 / 529.86 | 20 | 11688 |
| XD | reselect | bounds | 47 | 47 | 0 | 0 | - | 0 | 176 |
| XD | reselect | local | 47 | 20 | 27 | 0 | - | 0 | 415 |
| XD | reselect | tree | 47 | 47 | 0 | 0 | - | 0 | 56 |
| XD | root_swap | node | 48 | 47 | 1 | 0 | 29.79 / 29.79 | 1 | 1267 |
| XD | swap | node | 1511 | 1507 | 4 | 0 | 24.51 / 82.42 | 4 | 15972 |
| XD | certificate | node | 49 | 45 | 4 | 0 | 23.05 / 67.31 | 4 | 936 |
| VAS | certificate | node | 49 | 46 | 3 | 0 | 36.40 / 77.16 | 3 | 934 |

### 5 + 0

| arm | step | kind | solves | proved (2) | stopped (9) | other | stopped gap in H: median / max | stopped with gap >= m | seconds |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| XD | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 300 |
| XD | first_tree | local | 48 | 1 | 47 | 0 | - | 0 | 4621 |
| XD | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 1163 |
| XD | generation | node | 266 | 215 | 51 | 0 | 208.89 / 932.66 | 49 | 20444 |
| XD | reselect | bounds | 55 | 55 | 0 | 0 | - | 0 | 184 |
| XD | reselect | local | 55 | 27 | 28 | 0 | - | 0 | 461 |
| XD | reselect | tree | 55 | 55 | 0 | 0 | - | 0 | 82 |
| XD | root_swap | node | 48 | 46 | 2 | 0 | 539.38 / 539.38 | 2 | 1868 |
| XD | swap | node | 1657 | 1608 | 49 | 0 | 432.22 / 589.12 | 49 | 31811 |
| XD | certificate | node | 47 | 41 | 6 | 0 | 23.84 / 48.75 | 6 | 955 |
| XD | questions | node | 188 | 167 | 21 | 0 | 21.78 / 439.26 | 21 | 2493 |
| VAS | certificate | node | 47 | 40 | 7 | 0 | 17.33 / 48.91 | 6 | 968 |
| VAS | questions | node | 189 | 170 | 19 | 0 | 21.22 / 439.26 | 19 | 2536 |

### 5 + 1

| arm | step | kind | solves | proved (2) | stopped (9) | other | stopped gap in H: median / max | stopped with gap >= m | seconds |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| XD | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 292 |
| XD | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4628 |
| XD | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 629 |
| XD | generation | node | 154 | 147 | 7 | 0 | 41.26 / 59.53 | 7 | 5886 |
| XD | reselect | bounds | 37 | 37 | 0 | 0 | - | 0 | 117 |
| XD | reselect | local | 37 | 18 | 19 | 0 | - | 0 | 308 |
| XD | reselect | tree | 37 | 37 | 0 | 0 | - | 0 | 38 |
| XD | root_swap | node | 48 | 46 | 2 | 0 | 21.46 / 21.46 | 1 | 1037 |
| XD | swap | node | 1213 | 1211 | 2 | 0 | 41.16 / 41.16 | 2 | 8182 |
| XD | other | node | 184 | 173 | 11 | 0 | 12.68 / 66.22 | 11 | 1874 |
| XD | prev_root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 840 |
| VAS | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 277 |
| VAS | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4657 |
| VAS | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 741 |
| VAS | generation | node | 148 | 139 | 9 | 0 | 56.68 / 175.23 | 9 | 6168 |
| VAS | reselect | bounds | 39 | 39 | 0 | 0 | - | 0 | 126 |
| VAS | reselect | local | 39 | 19 | 20 | 0 | - | 0 | 328 |
| VAS | reselect | tree | 39 | 39 | 0 | 0 | - | 0 | 40 |
| VAS | swap | node | 1235 | 1232 | 3 | 0 | 41.73 / 50.12 | 3 | 8877 |
| VAS | other | node | 186 | 174 | 12 | 0 | 13.37 / 72.44 | 11 | 1892 |
| VAS | prev_root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 782 |

Search-stopped trees per case (P1), and whether XD and VAS differ there:
- 8 + 0: M0_0 s84 (XD True, VAS True; trees equal), N0_0 s85 (XD True, VAS True; trees equal), M2p_1 s84 (XD True, VAS True; trees equal), M0_0 s85 (XD True, VAS True; trees equal), A2p_1 s84 (XD True, VAS True; trees equal), M2p_0 s85 (XD True, VAS True; trees equal), M2p_1 s85 (XD True, VAS True; trees equal), M0_1 s86 (XD True, VAS True; trees equal), M0_0 s86 (XD True, VAS True; trees equal), M2s_0 s86 (XD True, VAS True; trees differ)
- 6 + 0: M1_1 s85 (XD True, VAS True; trees equal), M0_0 s85 (XD True, VAS True; trees equal), M2s_0 s85 (XD True, VAS True; trees equal), M2p_1 s84 (XD True, VAS True; trees equal), A2p_1 s84 (XD True, VAS True; trees equal), M2p_0 s85 (XD True, VAS True; trees equal), M2p_0 s84 (XD True, VAS True; trees equal), M2p_1 s85 (XD True, VAS True; trees equal), M0_1 s86 (XD True, VAS True; trees differ), M2p_0 s86 (XD True, VAS True; trees equal), M2s_1 s86 (XD True, VAS True; trees equal), M2p_1 s86 (XD True, VAS True; trees equal)
- 5 + 0: M2s_0 s84 (XD True, VAS True; trees equal), M2p_0 s86 (XD True, VAS True; trees equal), A2p_0 s84 (XD True, VAS True; trees equal), M2p_0 s85 (XD True, VAS True; trees equal), A2p_1 s86 (XD True, VAS True; trees equal), A2p_1 s84 (XD True, VAS True; trees equal), A2p_1 s85 (XD True, VAS True; trees equal), M2p_1 s85 (XD True, VAS True; trees equal), M2s_1 s86 (XD True, VAS True; trees differ), M2p_0 s84 (XD True, VAS True; trees differ), N0_0 s86 (XD True, VAS True; trees equal), M2s_0 s86 (XD True, VAS True; trees equal), M0_0 s84 (XD True, VAS True; trees equal), M0_1 s84 (XD True, VAS True; trees equal), M1_1 s84 (XD True, VAS True; trees equal), M0_0 s86 (XD True, VAS True; trees equal), M1_0 s86 (XD True, VAS True; trees equal), M1_0 s85 (XD True, VAS True; trees equal), M2p_1 s86 (XD True, VAS True; trees equal), M2p_1 s84 (XD True, VAS True; trees equal)
- 5 + 1: A2p_1 s85 (XD False, VAS True; trees differ), M2p_0 s85 (XD True, VAS True; trees equal), M2p_0 s86 (XD True, VAS True; trees equal), M2p_1 s85 (XD True, VAS True; trees equal), A2p_1 s84 (XD True, VAS False; trees equal), M2p_1 s86 (XD True, VAS True; trees equal), M2p_0 s84 (XD False, VAS True; trees equal), M2p_1 s84 (XD True, VAS True; trees equal), M0_0 s86 (XD True, VAS True; trees equal)

## 5. The end steps and the probing day

x + 0: VAS gives the new tree the polish alone; XD also the root swap, prune and its decided step. The table lists, per point, the cases where VAS's tree differs from XD's, with the lines only in one of them (meters + T true / F false, * a cabinet line) and XD's prune cuts.

### 8 + 0

- A1_0 s85: kept VAS 43 vs XD 52 of 52 (-9), cabinet lines 1 vs 1; only in VAS: 13F; only in XD: -; XD's prune cut 13F; search-stopped XD False, VAS False
- M2s_0 s86: kept VAS 68 vs XD 66 of 68 (+2), cabinet lines 2 vs 2; only in VAS: 3T; only in XD: -; XD's prune cut 3T; search-stopped XD True, VAS True
- M2s_1 s84: kept VAS 68 vs XD 66 of 68 (+2), cabinet lines 2 vs 2; only in VAS: 3T; only in XD: -; XD's prune cut 3T; search-stopped XD False, VAS False

### 6 + 0

- M0_0 s84: kept VAS 46 vs XD 52 of 55 (-6), cabinet lines 0 vs 0; only in VAS: 11F; only in XD: -; XD's prune cut 11F; search-stopped XD False, VAS False
- M0_1 s85: kept VAS 52 vs XD 50 of 55 (+2), cabinet lines 0 vs 0; only in VAS: 3T; only in XD: -; XD's prune cut 3T; search-stopped XD False, VAS False
- M0_1 s86: kept VAS 54 vs XD 53 of 55 (+1), cabinet lines 0 vs 0; only in VAS: 5T; only in XD: -; XD's prune cut 5T; search-stopped XD True, VAS True
- M1_0 s86: kept VAS 52 vs XD 50 of 52 (+2), cabinet lines 1 vs 1; only in VAS: 3T; only in XD: -; XD's prune cut 3T; search-stopped XD False, VAS False

### 5 + 0

- M0_1 s86: kept VAS 54 vs XD 53 of 55 (+1), cabinet lines 0 vs 0; only in VAS: 5T; only in XD: -; XD's prune cut 5T; search-stopped XD False, VAS False
- M2p_0 s84: kept VAS 66 vs XD 64 of 74 (+2), cabinet lines 1 vs 1; only in VAS: 3T; only in XD: -; XD's prune cut 3T; search-stopped XD True, VAS True
- M2s_1 s86: kept VAS 64 vs XD 67 of 68 (-3), cabinet lines 2 vs 2; only in VAS: 6F; only in XD: -; XD's prune cut 6F; search-stopped XD True, VAS True
- N0_1 s84: kept VAS 55 vs XD 53 of 55 (+2), cabinet lines 0 vs 0; only in VAS: 3T; only in XD: -; XD's prune cut 3T; search-stopped XD False, VAS False

### 5 + 1: the day's end

| arm | days | leader kept | new tree's polish moves | leader's root swap changed | leader's prune cuts | final against the 5 + 0 start: better / worse / equal |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| XD | 48 | 45 | 7 | 6 | 0 | 26 / 0 / 22 |
| VAS | 48 | 44 | 10 | 5 | 0 | 26 / 0 / 22 |

XD and VAS: the same 5 + 0 start in 44, the same final 5 + 1 tree in 44 of 48. Their days are run apart (each from its own start), so the hours can differ by solver noise.

## 6. The noise floor: XD here against phase M's XD on the same cases, and prediction 3

| point | cases | identical trees | XD here: better / worse / equal | net kept | VAS here against phase M's XD: better / worse / equal, net |
| --- | ---: | ---: | --- | ---: | --- |
| 8 + 0 | 48 | 48 | 0 / 0 / 48 | +0 | 2 / 1 / 45, -5 |
| 6 + 0 | 48 | 45 | 2 / 1 / 45 | +3 | 5 / 2 / 41, +2 |
| 5 + 0 | 48 | 46 | 1 / 1 / 46 | +1 | 4 / 2 / 42, +3 |
| 5 + 1 | 48 | 44 | 0 / 3 / 45 | -26 | 1 / 5 / 42, -32 |

Prediction 3 (8 + 0: -5 meters, 2 better / 1 worse, prune cut in A1_0 s85, M2s_1 s84, M2s_0 s86; 6 + 0: -1, 3 / 1; cabinet lines equal; VAS comparable at both) against this run:
- 8 + 0: VAS against XD -5 meters (2 better / 1 worse), cabinet lines +0; VAS = XD's tree plus XD's prune cuts in 48 of 48
- 6 + 0: VAS against XD -1 meters (3 better / 1 worse), cabinet lines +0; VAS = XD's tree plus XD's prune cuts in 48 of 48

## 7. Every case where VAS and XD differ in kept meters or cabinet lines (P1)


### 8 + 0: 3 cases

| case | XD: kept / meters, cabinet lines | VAS | SB kept |
| --- | --- | --- | --- |
| A1_0 s85 | 52 / 52, cab 1 of 1 | 43, cab 1 | 28 |
| M2s_0 s86 | 66 / 68, cab 2 of 2 | 68, cab 2 | 24 |
| M2s_1 s84 | 66 / 68, cab 2 of 2 | 68, cab 2 | 21 |

### 6 + 0: 4 cases

| case | XD: kept / meters, cabinet lines | VAS | SB kept |
| --- | --- | --- | --- |
| M0_0 s84 | 52 / 55, cab 0 of 0 | 46, cab 0 | 55 |
| M0_1 s85 | 50 / 55, cab 0 of 0 | 52, cab 0 | 50 |
| M0_1 s86 | 53 / 55, cab 0 of 0 | 54, cab 0 | 53 |
| M1_0 s86 | 50 / 52, cab 1 of 1 | 52, cab 1 | 19 |

### 5 + 0: 4 cases

| case | XD: kept / meters, cabinet lines | VAS | SB kept |
| --- | --- | --- | --- |
| M0_1 s86 | 53 / 55, cab 0 of 0 | 54, cab 0 | - |
| M2p_0 s84 | 64 / 74, cab 1 of 2 | 66, cab 1 | - |
| M2s_1 s86 | 67 / 68, cab 2 of 2 | 64, cab 2 | - |
| N0_1 s84 | 53 / 55, cab 0 of 0 | 55, cab 0 | - |

### 5 + 1: 4 cases

| case | XD: kept / meters, cabinet lines | VAS | SB kept |
| --- | --- | --- | --- |
| A2p_1 s85 | 72 / 74, cab 0 of 2 | 74, cab 2 | - |
| A2p_1 s86 | 73 / 74, cab 1 of 2 | 73, cab 0 | - |
| A2s2_0 s86 | 68 / 68, cab 2 of 2 | 63, cab 2 | - |
| M2s_1 s86 | 68 / 68, cab 2 of 2 | 65, cab 2 | - |

# P2: each part removed from VAS (seeds 81-83, 8 + 0, 48 cases), against VAS of this run

Each VAS arm shares the search of phase N's arm in the same row and differs from VAS in one part. XDE (no polish) and VC (no pass swaps) are not rerun: their rows from phases N and O stand in (at x + 0 XDE = VAS less the polish, VC = VAS less the pass swaps). VASB has no certificate (N/A).

### 8. Full sample

| arm | part off | cases | MAST acc. A / M / all % | vs VAS better / worse / equal | net kept | p (worse) | p (better) | exact trees | right paths % | behind cabinets % | cabinet lines | F1 | false lines | certified | wrong cert. (rows) | wrong cert. (full) | minutes mean / max | search-stopped trees |
| --- | --- | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | --- | ---: | --- | --- | ---: |
| VAS | (the reference) | 48 | 99.9 / 97.5 / 98.7 | - | - | - | - | 38 | 95.5 | 92.5 | 56 / 60 | 0.992 | 6 | 27 | 0 | 0 of 3 false | 12.9 / 51.1 | 5 |
| VASG | greedy at wide nodes (a labelled baseline) | 48 | 99.9 / 97.5 / 98.7 | 1 / 1 / 46 | +0 | 0.75 | 0.75 | 38 | 93.9 | 89.4 | 54 / 60 | 0.990 | 8 | 27 | 0 | 0 of 5 false | 6.8 / 16.4 | 0 |
| VAS1 | vote pool off | 48 | 98.9 / 97.8 / 98.4 | 1 / 5 / 42 | -11 | 0.109 | 0.984 | 34 | 93.1 | 88.1 | 57 / 60 | 0.989 | 11 | 27 | 0 | 0 of 7 false | 27.4 / 38.8 | 43 |
| VASN | no re-selection | 48 | 92.8 / 92.8 / 92.8 | 1 / 20 / 27 | -176 | 1.05e-05 | 1 | 22 | 74.6 | 59.3 | 56 / 60 | 0.981 | 31 | 26 | 0 | 0 of 28 false | 13.8 / 54.4 | 6 |
| VASP | no wide-node price | 48 | 97.3 / 93.5 / 95.4 | 1 / 8 / 39 | -100 | 0.0195 | 0.998 | 32 | 91.8 | 92.0 | 58 / 60 | 0.989 | 13 | 27 | 0 | 0 of 10 false | 12.1 / 31.3 | 5 |
| VASB | no node MIQP at all | 48 | 60.6 / 56.8 / 58.7 | 0 / 36 / 12 | -1196 | 1.46e-11 | 1 | 10 | 41.9 | 0.0 | 0 / 60 | 0.957 | 21 | N/A | 0 | - | 4.7 / 9.9 | 0 |
| XDE (N) | no polish (phase N's rows) | 48 | 99.7 / 97.4 / 98.6 | 0 / 5 / 43 | -5 | 0.0312 | 1 | 35 | 87.4 | 78.0 | 48 / 60 | 0.982 | 19 | 26 | 0 | - | 12.9 / 51.9 | 5 |
| VC (O) | no pass swaps (phase O's rows) | 48 | 99.9 / 97.3 / 98.6 | 0 / 1 / 47 | -3 | 0.5 | 1 | 37 | 93.8 | 89.3 | 54 / 60 | 0.990 | 8 | 27 | 0 | - | 8.0 / 23.0 | 5 |

### 8b. Solver-controlled: neither tree search-stopped

| arm | part off | cases | MAST acc. A / M / all % | vs VAS better / worse / equal | net kept | p (worse) | p (better) | exact trees | right paths % | behind cabinets % | cabinet lines | F1 | false lines | certified | wrong cert. (rows) | wrong cert. (full) | minutes mean / max | search-stopped trees |
| --- | --- | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | --- | ---: | --- | --- | ---: |
| VAS | (the reference) | 43 | 99.9 / 99.4 / 99.7 | - | - | - | - | 37 | 99.3 | 98.9 | 52 / 52 | 0.996 | 2 | 27 | 0 | 0 of 3 false | 11.3 / 22.6 | 0 |
| VASG | greedy at wide nodes (a labelled baseline) | 43 | 99.9 / 99.4 / 99.7 | 0 / 0 / 43 | +0 | 1 | 1 | 37 | 99.3 | 98.9 | 52 / 52 | 0.996 | 2 | 27 | 0 | 0 of 5 false | 6.3 / 14.9 | 0 |
| VAS1 | vote pool off | 5 | 100.0 / 100.0 / 100.0 | 0 / 0 / 5 | +0 | 1 | 1 | 5 | 100.0 | 100.0 | 4 / 4 | 1.000 | 0 | 2 | 0 | 0 of 7 false | 18.5 / 27.5 | 0 |
| VASN | no re-selection | 42 | 92.7 / 93.4 / 93.0 | 1 / 19 / 22 | -172 | 2e-05 | 1 | 21 | 76.1 | 62.7 | 52 / 52 | 0.983 | 26 | 26 | 0 | 0 of 28 false | 11.5 / 22.5 | 0 |
| VASP | no wide-node price | 43 | 97.1 / 93.3 / 95.4 | 0 / 7 / 36 | -114 | 0.00781 | 1 | 31 | 93.7 | 96.0 | 52 / 52 | 0.991 | 9 | 27 | 0 | 0 of 10 false | 10.8 / 21.6 | 0 |
| VASB | no node MIQP at all | 43 | 61.5 / 57.7 / 59.8 | 0 / 32 / 11 | -1053 | 2.33e-10 | 1 | 10 | 42.4 | 0.0 | 0 / 52 | 0.958 | 20 | N/A | 0 | - | 4.3 / 8.6 | 0 |
| XDE (N) | no polish (phase N's rows) | 43 | 99.7 / 99.3 / 99.5 | 0 / 4 / 39 | -4 | 0.0625 | 1 | 34 | 91.9 | 85.8 | 46 / 52 | 0.987 | 12 | 26 | 0 | - | 11.3 / 23.7 | 0 |
| VC (O) | no pass swaps (phase O's rows) | 43 | 99.9 / 99.2 / 99.6 | 0 / 1 / 42 | -3 | 0.5 | 1 | 36 | 97.3 | 95.2 | 50 / 52 | 0.994 | 4 | 27 | 0 | - | 6.9 / 13.5 | 0 |

Phase N's arms in the same rows, against XD of this run (each pair shares one search):

### 8c. XD's arms (phase N's ablation, rerun as the searches of P2)

| arm | part off | cases | MAST acc. A / M / all % | vs XD better / worse / equal | net kept | p (worse) | p (better) | exact trees | right paths % | behind cabinets % | cabinet lines | F1 | false lines | certified | wrong cert. (rows) | wrong cert. (full) | minutes mean / max | search-stopped trees |
| --- | --- | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | --- | ---: | --- | --- | ---: |
| XD | (the reference) | 48 | 99.8 / 97.4 / 98.6 | - | - | - | - | 37 | 95.4 | 92.5 | 56 / 60 | 0.991 | 6 | 27 | 0 | 0 of 3 false | 13.3 / 55.2 | 5 |
| XDG | greedy at wide nodes (XD) | 48 | 99.8 / 97.4 / 98.6 | 1 / 1 / 46 | +0 | 0.75 | 0.75 | 37 | 93.8 | 89.4 | 54 / 60 | 0.989 | 8 | 27 | 0 | 0 of 5 false | 7.1 / 16.7 | 1 |
| XD1 | vote pool off (XD) | 48 | 99.1 / 98.3 / 98.7 | 1 / 3 / 44 | +3 | 0.312 | 0.938 | 35 | 95.1 | 91.9 | 57 / 60 | 0.990 | 9 | 27 | 0 | 0 of 5 false | 27.6 / 39.0 | 43 |
| XDN | no selection (XD) | 48 | 99.6 / 97.4 / 98.5 | 0 / 1 / 47 | -3 | 0.5 | 1 | 36 | 94.4 | 90.6 | 55 / 60 | 0.990 | 7 | 27 | 0 | 0 of 4 false | 14.2 / 58.2 | 7 |
| XDP | no wide-node price (XD) | 48 | 97.3 / 93.5 / 95.4 | 1 / 8 / 39 | -96 | 0.0195 | 0.998 | 32 | 91.8 | 92.0 | 58 / 60 | 0.989 | 13 | 27 | 0 | 0 of 10 false | 12.5 / 32.1 | 5 |
| SBD | no node MIQP (XD) | 48 | 59.8 / 55.1 / 57.4 | 0 / 36 / 12 | -1230 | 1.46e-11 | 1 | 9 | 42.0 | 0.0 | 0 / 60 | 0.958 | 13 | N/A | 0 | - | 4.7 / 10.0 | 0 |

## 9. The noise floor and prediction 2 (VAS = VA's phase O trees in at least 47 of 48; each phase N arm = its phase N trees in at least 46 of 48)

| here | earlier rows | cases | identical trees | here: better / worse / equal | net kept | cabinet lines here - earlier |
| --- | --- | ---: | ---: | --- | ---: | ---: |
| VAS | VA (O) | 48 | 48 | 0 / 0 / 48 | +0 | +0 |
| XD | XDrep (N) | 48 | 48 | 0 / 0 / 48 | +0 | +0 |
| XD | XD (M) | 48 | 48 | 0 / 0 / 48 | +0 | +0 |
| XDG | XDG (N) | 48 | 48 | 0 / 0 / 48 | +0 | +0 |
| XD1 | XD1 (N) | 48 | 47 | 0 / 1 / 47 | -9 | +0 |
| XDN | XDN (N) | 48 | 48 | 0 / 0 / 48 | +0 | +0 |
| XDP | XDP (N) | 48 | 48 | 0 / 0 / 48 | +0 | +0 |
| SBD | SBD (N) | 48 | 48 | 0 / 0 / 48 | +0 | +0 |

Cases where VAS here and VA (O) differ: none

## 10. The solver check per step and kind (solve_log), P2

| arm | step | kind | solves | proved (2) | stopped (9) | other | stopped gap in H: median / max | stopped with gap >= m | seconds |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| XD | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 333 |
| XD | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4729 |
| XD | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 608 |
| XD | generation | node | 163 | 156 | 7 | 0 | 97.91 / 158.61 | 7 | 6885 |
| XD | reselect | bounds | 41 | 41 | 0 | 0 | - | 0 | 140 |
| XD | reselect | local | 41 | 16 | 25 | 0 | - | 0 | 362 |
| XD | reselect | tree | 41 | 41 | 0 | 0 | - | 0 | 35 |
| XD | root_swap | node | 48 | 47 | 1 | 0 | 72.76 / 72.76 | 1 | 1055 |
| XD | swap | node | 1182 | 1178 | 4 | 0 | 76.86 / 116.24 | 4 | 10766 |
| XD | certificate | node | 57 | 56 | 1 | 0 | 396.16 / 396.16 | 1 | 773 |
| VAS | certificate | node | 57 | 56 | 1 | 0 | 263.95 / 263.95 | 1 | 756 |
| XDG | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 335 |
| XDG | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4741 |
| XDG | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 611 |
| XDG | reselect | bounds | 40 | 40 | 0 | 0 | - | 0 | 139 |
| XDG | reselect | local | 40 | 15 | 25 | 0 | - | 0 | 357 |
| XDG | reselect | tree | 40 | 40 | 0 | 0 | - | 0 | 34 |
| XDG | root_swap | node | 48 | 47 | 1 | 0 | 84.13 / 84.13 | 1 | 995 |
| XDG | certificate | node | 54 | 54 | 0 | 0 | - | 0 | 666 |
| VASG | certificate | node | 54 | 54 | 0 | 0 | - | 0 | 666 |
| XD1 | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 2361 |
| XD1 | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4788 |
| XD1 | first_tree | tree | 48 | 5 | 43 | 0 | 71.44 / 215.69 | 43 | 39113 |
| XD1 | generation | node | 86 | 85 | 1 | 0 | 7.10 / 7.10 | 1 | 1969 |
| XD1 | reselect | bounds | 37 | 37 | 0 | 0 | - | 0 | 142 |
| XD1 | reselect | local | 37 | 11 | 26 | 0 | - | 0 | 355 |
| XD1 | reselect | tree | 37 | 37 | 0 | 0 | - | 0 | 33 |
| XD1 | root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 698 |
| XD1 | swap | node | 1267 | 1267 | 0 | 0 | - | 0 | 7800 |
| XD1 | certificate | node | 57 | 57 | 0 | 0 | - | 0 | 700 |
| VAS1 | certificate | node | 58 | 58 | 0 | 0 | - | 0 | 667 |
| XDN | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 325 |
| XDN | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4714 |
| XDN | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 592 |
| XDN | generation | node | 158 | 150 | 8 | 0 | 95.33 / 162.02 | 7 | 6786 |
| XDN | root_swap | node | 48 | 46 | 2 | 0 | 83.45 / 83.45 | 2 | 1075 |
| XDN | swap | node | 1228 | 1225 | 3 | 0 | 83.08 / 94.81 | 3 | 11155 |
| XDN | certificate | node | 56 | 55 | 1 | 0 | 396.16 / 396.16 | 1 | 780 |
| VASN | certificate | node | 69 | 68 | 1 | 0 | 320.74 / 320.74 | 1 | 578 |
| XDP | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 328 |
| XDP | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4714 |
| XDP | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 596 |
| XDP | generation | node | 165 | 158 | 7 | 0 | 95.33 / 179.71 | 7 | 6665 |
| XDP | reselect | bounds | 44 | 44 | 0 | 0 | - | 0 | 148 |
| XDP | reselect | local | 44 | 19 | 25 | 0 | - | 0 | 384 |
| XDP | reselect | tree | 44 | 44 | 0 | 0 | - | 0 | 38 |
| XDP | root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 1074 |
| XDP | swap | node | 1119 | 1119 | 0 | 0 | - | 0 | 7718 |
| XDP | certificate | node | 60 | 58 | 2 | 0 | 20.57 / 20.57 | 2 | 816 |
| VASP | certificate | node | 60 | 58 | 2 | 0 | 21.38 / 21.38 | 2 | 811 |
| SBD | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 328 |
| SBD | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4725 |
| SBD | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 614 |
| SBD | reselect | bounds | 14 | 14 | 0 | 0 | - | 0 | 46 |
| SBD | reselect | local | 14 | 9 | 5 | 0 | - | 0 | 129 |
| SBD | reselect | tree | 14 | 14 | 0 | 0 | - | 0 | 10 |

## 11. What each part does (traces; true / false lines)

| arm | pool size (mean) | true lines in pool | cabinet lines in pool | first tree MIQP proved | lines added in generation true / false | cabinet lines added | selection removed true / false | swaps: true in / false out / other | end: removed true / false, added true / false | polish moves |
| --- | ---: | --- | --- | --- | --- | ---: | --- | --- | --- | ---: |
| XD | 57 | 975 / 1080 | 0 / 60 | 48 / 48 | 72 / 27 | 40 | 1 / 56 | 15 / 16 / 0 | 0 / 15, 12 / 2 | 9 |
| VAS | 57 | 975 / 1080 | 0 / 60 | 48 / 48 | 72 / 27 | 40 | 1 / 56 | 15 / 16 / 0 | 0 / 15, 12 / 2 | 9 |
| VASG | 57 | 975 / 1080 | 0 / 60 | 48 / 48 | 70 / 25 | 37 | 1 / 52 | 18 / 21 / 0 | 0 / 12, 9 / 2 | 6 |
| VAS1 | 240 | 1016 / 1080 | 3 / 60 | 5 / 48 | 25 / 29 | 22 | 0 / 65 | 27 / 36 / 0 | 0 / 17, 16 / 1 | 12 |
| VASN | 57 | 975 / 1080 | 0 / 60 | 48 / 48 | 71 / 27 | 40 | 0 / 0 | 17 / 58 / 1 | 0 / 45, 12 / 2 | 38 |
| VASP | 57 | 975 / 1080 | 0 / 60 | 48 / 48 | 73 / 37 | 40 | 1 / 58 | 13 / 15 / 0 | 0 / 18, 15 / 2 | 10 |
| VASB | 57 | 975 / 1080 | 0 / 60 | 48 / 48 | 15 / 1 | 0 | 0 / 18 | 1 / 1 / 0 | 1 / 29, 24 / 5 | 32 |

The wide-node price in VAS's search (H units): unions with a gain above 0 but not above the price, kept out: 17 (by the node's children: {10: 2, 11: 2, 12: 5, 16: 6, 17: 2}).

## 12. The wide-node price at fewer days: VASP against VAS (VA's phase O rows = VAS at x + 0)

| point | pair | cases | MAST acc. ref / arm % | arm better / worse / equal | net kept | p (worse) | cabinet lines ref / arm | false lines ref / arm | exact ref / arm | certified ref / arm | wrong (full) arm |
| --- | --- | ---: | --- | --- | ---: | ---: | --- | --- | --- | --- | --- |
| 6 + 0 | VASP vs VA (O) | 48 | 98.4 / 95.1 | 1 / 7 / 40 | -99 | 0.0352 | 49 / 48 | 15 / 23 | 30 / 28 | 14 / 14 | 0 of 19 false |
| 6 + 0 | XDP vs XD (M) | 48 | 98.3 / 96.2 | 2 / 6 / 40 | -63 | 0.145 | 49 / 48 | 15 / 21 | 29 / 28 | 14 / 14 | 0 of 17 false |
| 6 + 0 | XDP here vs XDP (N) | 48 | 96.4 / 96.2 | 0 / 1 / 47 | -5 | 0.5 | 48 / 48 | 21 / 21 | 28 / 28 | 14 / 14 | - |
| 5 + 0 | VASP vs VA (O) | 48 | 96.0 / 93.2 | 6 / 8 / 34 | -83 | 0.395 | 40 / 39 | 34 / 42 | 21 / 20 | 11 / 12 | - |
| 5 + 0 | XDP vs XD (M) | 48 | 95.7 / 93.8 | 9 / 7 / 32 | -58 | 0.773 | 39 / 39 | 32 / 40 | 20 / 21 | 11 / 12 | - |
| 5 + 0 | XDP here vs XDP (N) | 48 | 93.7 / 93.8 | 1 / 0 / 47 | +3 | 1 | 39 / 39 | 40 / 40 | 21 / 21 | 12 / 12 | - |

## 13. Every case where an arm differs from VAS by 3+ meters or a cabinet line, or keeps more meters


*VASG (greedy at wide nodes (a labelled baseline))* (lines as meters + T true / F false, * a cabinet line):
- M2p_1 s81: kept 67 vs 48 (+19), cabinet lines +0; only in VASG: 35F, 18F; only in VAS: 51F; search-stopped VASG False, VAS True
- M2p_1 s83: kept 53 vs 72 (-19), cabinet lines -2; only in VASG: 28F; only in VAS: 31T*, 22T*; search-stopped VASG False, VAS True

*VAS1 (vote pool off)* (lines as meters + T true / F false, * a cabinet line):
- A2p_1 s83: kept 65 vs 74 (-9), cabinet lines +0; only in VAS1: 14F; only in VAS: -; search-stopped VAS1 True, VAS False
- A2s2_1 s81: kept 64 vs 68 (-4), cabinet lines +0; only in VAS1: 40F; only in VAS: -; search-stopped VAS1 True, VAS False
- M2p_1 s81: kept 69 vs 48 (+21), cabinet lines +1; only in VAS1: 29F, 22T*, 2F; only in VAS: 51F, 3T; search-stopped VAS1 True, VAS True
- M2p_1 s82: kept 66 vs 74 (-8), cabinet lines +0; only in VAS1: 23F; only in VAS: -; search-stopped VAS1 True, VAS False
- M2p_1 s83: kept 63 vs 72 (-9), cabinet lines +0; only in VAS1: 14F; only in VAS: -; search-stopped VAS1 True, VAS True

*VASN (no re-selection)* (lines as meters + T true / F false, * a cabinet line):
- A1_0 s81: kept 35 vs 51 (-16), cabinet lines +0; only in VASN: 15F, 10F; only in VAS: -; search-stopped VASN False, VAS False
- A1_0 s82: kept 39 vs 52 (-13), cabinet lines +0; only in VASN: 17F; only in VAS: -; search-stopped VASN False, VAS False
- A1_1 s81: kept 45 vs 52 (-7), cabinet lines +0; only in VASN: 44F; only in VAS: -; search-stopped VASN False, VAS False
- A1_1 s82: kept 45 vs 52 (-7), cabinet lines +0; only in VASN: 44F; only in VAS: -; search-stopped VASN False, VAS False
- A1_1 s83: kept 39 vs 52 (-13), cabinet lines +0; only in VASN: 17F; only in VAS: -; search-stopped VASN False, VAS False
- A2p_1 s81: kept 70 vs 74 (-4), cabinet lines +0; only in VASN: 27F; only in VAS: -; search-stopped VASN True, VAS True
- A2p_1 s82: kept 63 vs 74 (-11), cabinet lines +0; only in VASN: 16F; only in VAS: -; search-stopped VASN False, VAS False
- A2s2_0 s82: kept 63 vs 68 (-5), cabinet lines +0; only in VASN: 43F; only in VAS: -; search-stopped VASN False, VAS False
- A2s2_0 s83: kept 65 vs 68 (-3), cabinet lines +0; only in VASN: 39F; only in VAS: -; search-stopped VASN False, VAS False
- A2s2_1 s81: kept 53 vs 68 (-15), cabinet lines +0; only in VASN: 45F, 40F, 13F; only in VAS: -; search-stopped VASN False, VAS False
- A2s2_1 s82: kept 60 vs 68 (-8), cabinet lines +0; only in VASN: 40F, 7F; only in VAS: -; search-stopped VASN False, VAS False
- A2s2_1 s83: kept 64 vs 68 (-4), cabinet lines +0; only in VASN: 44F; only in VAS: -; search-stopped VASN False, VAS False
- M0_1 s82: kept 41 vs 55 (-14), cabinet lines +0; only in VASN: 19F; only in VAS: -; search-stopped VASN False, VAS False
- M1_0 s81: kept 41 vs 51 (-10), cabinet lines +0; only in VASN: 15F; only in VAS: -; search-stopped VASN False, VAS False
- M1_0 s82: kept 35 vs 52 (-17), cabinet lines +0; only in VASN: 44F, 14F; only in VAS: -; search-stopped VASN False, VAS False
- M1_1 s81: kept 45 vs 52 (-7), cabinet lines +0; only in VASN: 44F; only in VAS: -; search-stopped VASN False, VAS False
- M2p_0 s81: kept 67 vs 74 (-7), cabinet lines +0; only in VASN: 10F; only in VAS: -; search-stopped VASN False, VAS False
- M2p_0 s82: kept 66 vs 74 (-8), cabinet lines +0; only in VASN: 13F; only in VAS: -; search-stopped VASN False, VAS False
- M2s_0 s81: kept 68 vs 66 (+2), cabinet lines +0; only in VASN: 3T; only in VAS: -; search-stopped VASN False, VAS False
- M2s_1 s82: kept 62 vs 67 (-5), cabinet lines +0; only in VASN: 43F; only in VAS: -; search-stopped VASN False, VAS False
- M2s_1 s83: kept 64 vs 68 (-4), cabinet lines +0; only in VASN: 44F; only in VAS: -; search-stopped VASN False, VAS False

*VASP (no wide-node price)* (lines as meters + T true / F false, * a cabinet line):
- A1_0 s82: kept 39 vs 52 (-13), cabinet lines +0; only in VASP: 17F; only in VAS: -; search-stopped VASP False, VAS False
- M0_0 s82: kept 39 vs 55 (-16), cabinet lines +0; only in VASP: 21F; only in VAS: -; search-stopped VASP False, VAS False
- M0_0 s83: kept 26 vs 53 (-27), cabinet lines +0; only in VASP: 32F; only in VAS: -; search-stopped VASP False, VAS False
- M0_1 s81: kept 41 vs 55 (-14), cabinet lines +0; only in VASP: 19F; only in VAS: -; search-stopped VASP False, VAS False
- M1_0 s82: kept 42 vs 52 (-10), cabinet lines +0; only in VASP: 14F; only in VAS: -; search-stopped VASP False, VAS False
- M1_1 s82: kept 45 vs 52 (-7), cabinet lines +0; only in VASP: 11F; only in VAS: -; search-stopped VASP False, VAS False
- M2p_1 s81: kept 71 vs 48 (+23), cabinet lines +2; only in VASP: 31T*, 22T*; only in VAS: 51F; search-stopped VASP True, VAS True
- M2p_1 s83: kept 63 vs 72 (-9), cabinet lines +0; only in VASP: 14F; only in VAS: -; search-stopped VASP True, VAS True
- N0_0 s83: kept 28 vs 55 (-27), cabinet lines +0; only in VASP: 32F; only in VAS: -; search-stopped VASP False, VAS False

*VASB (no node MIQP at all)* (lines as meters + T true / F false, * a cabinet line):
- A1_0 s81: kept 40 vs 51 (-11), cabinet lines -1; only in VASB: 48F; only in VAS: 37T*; search-stopped VASB False, VAS False
- A1_0 s82: kept 42 vs 52 (-10), cabinet lines -1; only in VASB: 47F; only in VAS: 37T*; search-stopped VASB False, VAS False
- A1_0 s83: kept 19 vs 52 (-33), cabinet lines -1; only in VASB: -; only in VAS: 37T*; search-stopped VASB False, VAS False
- A1_1 s81: kept 42 vs 52 (-10), cabinet lines -1; only in VASB: 47F; only in VAS: 37T*; search-stopped VASB False, VAS False
- A1_1 s82: kept 42 vs 52 (-10), cabinet lines -1; only in VASB: 47F; only in VAS: 37T*; search-stopped VASB False, VAS False
- A1_1 s83: kept 22 vs 52 (-30), cabinet lines -1; only in VASB: 7F; only in VAS: 37T*; search-stopped VASB False, VAS False
- A2p_0 s81: kept 31 vs 74 (-43), cabinet lines -2; only in VASB: -; only in VAS: 31T*, 22T*; search-stopped VASB False, VAS False
- A2p_0 s82: kept 31 vs 74 (-43), cabinet lines -2; only in VASB: -; only in VAS: 31T*, 22T*; search-stopped VASB False, VAS False
- A2p_0 s83: kept 36 vs 74 (-38), cabinet lines -2; only in VASB: 10F; only in VAS: 31T*, 22T*; search-stopped VASB False, VAS False
- A2p_1 s81: kept 31 vs 74 (-43), cabinet lines -2; only in VASB: -; only in VAS: 31T*, 22T*; search-stopped VASB False, VAS True
- A2p_1 s82: kept 45 vs 74 (-29), cabinet lines -2; only in VASB: 19F; only in VAS: 31T*, 22T*; search-stopped VASB False, VAS False
- A2p_1 s83: kept 31 vs 74 (-43), cabinet lines -2; only in VASB: 2F; only in VAS: 31T*, 22T*; search-stopped VASB False, VAS False
- A2s2_0 s81: kept 25 vs 68 (-43), cabinet lines -2; only in VASB: 5F; only in VAS: 48T*, 36T*, 4T; search-stopped VASB False, VAS False
- A2s2_0 s82: kept 25 vs 68 (-43), cabinet lines -2; only in VASB: -; only in VAS: 48T*, 36T*; search-stopped VASB False, VAS False
- A2s2_0 s83: kept 33 vs 68 (-35), cabinet lines -2; only in VASB: 13F; only in VAS: 48T*, 36T*; search-stopped VASB False, VAS False
- A2s2_1 s81: kept 27 vs 68 (-41), cabinet lines -2; only in VASB: 7F, 5F; only in VAS: 48T*, 36T*; search-stopped VASB False, VAS False
- A2s2_1 s82: kept 28 vs 68 (-40), cabinet lines -2; only in VASB: 8F; only in VAS: 48T*, 36T*; search-stopped VASB False, VAS False
- A2s2_1 s83: kept 25 vs 68 (-43), cabinet lines -2; only in VASB: -; only in VAS: 48T*, 36T*; search-stopped VASB False, VAS False
- M1_0 s81: kept 40 vs 51 (-11), cabinet lines -1; only in VASB: 48F; only in VAS: 37T*; search-stopped VASB False, VAS False
- M1_0 s82: kept 42 vs 52 (-10), cabinet lines -1; only in VASB: 47F; only in VAS: 37T*; search-stopped VASB False, VAS False
- M1_0 s83: kept 19 vs 52 (-33), cabinet lines -1; only in VASB: -; only in VAS: 37T*; search-stopped VASB False, VAS False
- M1_1 s81: kept 43 vs 52 (-9), cabinet lines -1; only in VASB: 44F; only in VAS: 37T*, 3T; search-stopped VASB False, VAS False
- M1_1 s82: kept 19 vs 52 (-33), cabinet lines -1; only in VASB: -; only in VAS: 37T*; search-stopped VASB False, VAS False
- M1_1 s83: kept 19 vs 52 (-33), cabinet lines -1; only in VASB: -; only in VAS: 37T*; search-stopped VASB False, VAS False
- M2p_0 s81: kept 31 vs 74 (-43), cabinet lines -2; only in VASB: -; only in VAS: 31T*, 22T*; search-stopped VASB False, VAS False
- M2p_0 s82: kept 35 vs 74 (-39), cabinet lines -2; only in VASB: 9F; only in VAS: 31T*, 22T*; search-stopped VASB False, VAS False
- M2p_0 s83: kept 31 vs 73 (-42), cabinet lines +0; only in VASB: -; only in VAS: 32F, 21F; search-stopped VASB False, VAS True
- M2p_1 s81: kept 31 vs 48 (-17), cabinet lines +0; only in VASB: -; only in VAS: 51F; search-stopped VASB False, VAS True
- M2p_1 s82: kept 31 vs 74 (-43), cabinet lines -2; only in VASB: -; only in VAS: 31T*, 22T*; search-stopped VASB False, VAS False
- M2p_1 s83: kept 31 vs 72 (-41), cabinet lines -2; only in VASB: -; only in VAS: 31T*, 22T*; search-stopped VASB False, VAS True
- M2s_0 s81: kept 25 vs 66 (-41), cabinet lines -2; only in VASB: 5F, 3T; only in VAS: 48T*, 36T*, 4T; search-stopped VASB False, VAS False
- M2s_0 s82: kept 25 vs 68 (-43), cabinet lines -2; only in VASB: -; only in VAS: 48T*, 36T*, 3T; search-stopped VASB False, VAS False
- M2s_0 s83: kept 25 vs 68 (-43), cabinet lines -2; only in VASB: -; only in VAS: 48T*, 36T*; search-stopped VASB False, VAS False
- M2s_1 s81: kept 25 vs 67 (-42), cabinet lines -2; only in VASB: -; only in VAS: 48T*, 36T*; search-stopped VASB False, VAS False
- M2s_1 s82: kept 25 vs 67 (-42), cabinet lines -2; only in VASB: -; only in VAS: 48T*, 36T*; search-stopped VASB False, VAS False
- M2s_1 s83: kept 25 vs 68 (-43), cabinet lines -2; only in VASB: -; only in VAS: 48T*, 36T*; search-stopped VASB False, VAS False

*XDE (N) (no polish (phase N's rows))* (lines as meters + T true / F false, * a cabinet line):
- A2p_0 s83: kept 73 vs 74 (-1), cabinet lines -2; only in XDE (N): 32F, 21F; only in VAS: 31T*, 22T*; search-stopped XDE (N) False, VAS False
- A2p_1 s83: kept 73 vs 74 (-1), cabinet lines -2; only in XDE (N): 30F, 23F, 2F; only in VAS: 31T*, 22T*; search-stopped XDE (N) False, VAS False
- A2s2_1 s83: kept 67 vs 68 (-1), cabinet lines -1; only in XDE (N): 49F, 4F; only in VAS: 48T*, 5T; search-stopped XDE (N) False, VAS False
- M2p_1 s83: kept 71 vs 72 (-1), cabinet lines -2; only in XDE (N): 34F, 19F, 4F; only in VAS: 31T*, 22T*, 5T; search-stopped XDE (N) True, VAS True
- M2s_1 s82: kept 66 vs 67 (-1), cabinet lines -1; only in XDE (N): 35F, 4F, 2F; only in VAS: 36T*, 3T, 3T; search-stopped XDE (N) False, VAS False

*VC (O) (no pass swaps (phase O's rows))* (lines as meters + T true / F false, * a cabinet line):
- M2p_0 s81: kept 71 vs 74 (-3), cabinet lines -2; only in VC (O): 34F, 19F; only in VAS: 31T*, 22T*; search-stopped VC (O) False, VAS False

## 14. Prediction 1 (offline, from phases N, O and M; against VA's phase O rows)

| arm | predicted: net (better / worse), cabinet lines, false lines, exact | against VA (O): net (better / worse), cabinet lines, false lines, exact | against VAS here: the same |
| --- | --- | --- | --- |
| VASG | +0 (1 / 1), 54, 8, 38 | +0 (1 / 1), 54, 8, 38 | +0 (1 / 1), 54, 8, 38 |
| VAS1 | -2 (1 / 4), 57, 10, 34 | -11 (1 / 5), 57, 11, 34 | -11 (1 / 5), 57, 11, 34 |
| VASN | -120 (1 / 14) on 42 cases, 50 vs 50 of 54, 24 vs 6, 22 vs 32 | -176 (1 / 20), 56, 31, 22 | -176 (1 / 20), 56, 31, 22 |
| VASP | -100 (1 / 8), 58, 13, 32 | -100 (1 / 8), 58, 13, 32 | -100 (1 / 8), 58, 13, 32 |
| VASB | -1196 (0 / 36), 0, 21, 10 | -1196 (0 / 36), 0, 21, 10 | -1196 (0 / 36), 0, 21, 10 |
| XDE (N) | -5 (0 / 5), 48, 19, 35 | -5 (0 / 5), 48, 19, 35 | -5 (0 / 5), 48, 19, 35 |

VA (O): 98.7% MAST, 56 cabinet lines, 6 false, 38 exact. VAS here: 98.7%, 56, 6, 38.

Prediction 5 (M2p_1 s86 at 8 + 0: XD and VAS repeat the known wrong certificate; no other): full check at 8 + 0, XD (48, 12, 1), VAS (48, 13, 1) (trees, false cabinet lines, wrong).

The full check's files found: p_6d_P_s8183.jsonl, p_6d_dev_s8486.jsonl, p_8d_1_s8183.jsonl, p_8d_G_s8183.jsonl, p_8d_N_s8183.jsonl, p_8d_P_s8183.jsonl, p_8d_V_s8183.jsonl, p_8d_dev_s8486.jsonl, p_x5_VAS_s8486.jsonl, p_x5_XD_s8486.jsonl

## Appendix: SB and the builders beside VAS (arm_compare.py --builders; all cases, seeds 84-86)

### 8 + 0

| arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SB | 56.5% | 42.6% | 0.0% | 0 / - of 60 | 0.951 | 19 | 5 |
| VAS | 98.0% | 86.4% | 75.7% | 47 / 34 of 60 | 0.986 | 13 | 12 |
| XD | 98.1% | 86.6% | 76.1% | 47 / 34 of 60 | 0.986 | 12 | 12 |
| b:best by truth | 16.9% | 0.8% | 0.0% | 1 / - of 60 | 0.403 | 1624 | 0 |
| b:nj | 13.9% | 0.1% | 0.0% | 0 / - of 60 | 0.465 | 1972 | 0 |
| b:resid | 12.9% | 0.0% | 0.0% | 1 / - of 60 | 0.165 | 2562 | 0 |
| b:rg | 16.4% | 1.1% | 0.0% | 0 / - of 60 | 0.328 | 1340 | 0 |
| b:rnj | 13.9% | 0.2% | 0.0% | 3 / - of 60 | 0.463 | 1975 | 0 |
| b:rrows | 14.2% | 0.1% | 0.0% | 1 / - of 60 | 0.468 | 1965 | 0 |
| b:upgma | 10.3% | 0.4% | 0.0% | 0 / - of 60 | 0.408 | 2086 | 0 |
| b:volt | 11.7% | 1.1% | 0.0% | 0 / - of 60 | 0.467 | 1964 | 0 |
| b:volt_m | 13.2% | 0.5% | 0.0% | 1 / - of 60 | 0.482 | 1934 | 0 |
| b:ward | 11.5% | 0.8% | 0.0% | 0 / - of 60 | 0.403 | 2099 | 0 |

### 6 + 0

| arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SB | 53.2% | 41.1% | 0.0% | 0 / - of 60 | 0.940 | 15 | 5 |
| VAS | 96.6% | 79.5% | 66.1% | 43 / 20 of 60 | 0.969 | 21 | 17 |
| XD | 96.6% | 79.6% | 65.9% | 43 / 21 of 60 | 0.968 | 20 | 17 |
| b:best by truth | 16.2% | 0.7% | 0.0% | 0 / - of 60 | 0.330 | 1812 | 0 |
| b:nj | 14.0% | 0.0% | 0.0% | 0 / - of 60 | 0.412 | 2077 | 0 |
| b:resid | 13.1% | 0.0% | 0.0% | 0 / - of 60 | 0.131 | 2629 | 0 |
| b:rg | 15.5% | 1.0% | 0.0% | 0 / - of 60 | 0.240 | 1456 | 0 |
| b:rnj | 13.7% | 0.2% | 0.0% | 1 / - of 60 | 0.408 | 2083 | 0 |
| b:rrows | 14.0% | 0.1% | 0.0% | 0 / - of 60 | 0.429 | 2045 | 0 |
| b:upgma | 9.8% | 0.2% | 0.0% | 0 / - of 60 | 0.350 | 2199 | 0 |
| b:volt | 11.7% | 1.1% | 0.0% | 0 / - of 60 | 0.448 | 2001 | 0 |
| b:volt_m | 12.9% | 0.3% | 0.1% | 3 / - of 60 | 0.467 | 1961 | 0 |
| b:ward | 11.8% | 0.7% | 0.0% | 0 / - of 60 | 0.346 | 2208 | 0 |

