# P1.3 plan for review (2026-12-20): targeting and economics at matched spend

PROP is compared against three baselines, RAND-H, RAND-F and EXC, at matched settled spend. This is the plan for the user's review: nothing runs before the user's go, no method is frozen, no independent confirmation starts, and seeds 93-94 stay untouched. The same text is in EXPERIMENTS.md (notes f3b6260), after the record of the RAND decision.

## 0. Decision recorded before any P1.3 row

The user, 2026-12-20: "Proceed with planning P1.3 using the existing registered RAND fill (`repair`) unchanged."

The D6 spend gate requires that, on the seed-81 smoke cases, the median settled-spend ratio r_S of the registered fill is at least 0.95 for both RAND-H and RAND-F.

| run | resource model | plans | RAND-F median r_S (days) | RAND-H median r_S (days) | EXC | gate |
|---|---|---|---|---|---|---|
| P0S-2, 2026-12-19 | v1 (battery 1, the leaked cap) | WG's days | 0.927 (0.913, 0.924, 0.931, 0.998) | 0.960 | 1.000 | FAILED (RAND-F) |
| P1.2M M4, 2026-12-20 | v2 (battery 2, cap 2) | PROP's days | 0.955 (0.935, 0.937, 0.972, 1.000) | 0.959 (0.897, 0.924, 0.994, 1.000) | 0.999 | met |

Both runs used the same four cases (M2p_1, M2p_0, M2s_0, A2p_0 at seed 81) with repetition 1.

- Under v2, 2 of the 4 days fall below 0.95 for each RAND rule.
- The power cap still stops RAND in about half its plan hours: 54 of 96 for RAND-F and 47 of 96 for RAND-H.
- The fill is not revised. The ratios are reported as measured, with their full distribution and the sensitivity in section 3.

## 1. Arms, cases and stages (point 1)

| rule | repetitions | what it holds equal to PROP's day | what it randomises or changes |
|---|---|---|---|
| RAND-H | 5 | plan hours and hourly settled amounts | the participants and directions (random), then the spend repair |
| RAND-F | 2 | the daily total and the set of hourly amounts | the hours (K distinct hours drawn from 0-23), the participants and directions |
| EXC | 1 | plan hours and hourly amounts | buys the most power: the largest sum of \|u\| within 1 W, then the most CNY |

- **Stage 1:** seed 81, 16 cases, 128 baseline days.
- **Stage 2:** seeds 82-86, 80 cases, 640 baseline days. It starts only on the user's word, after the stage-1 readout.
- **Reused days:** rep 1 of each rule already exists at v2 on M2p_1 and M1_0 (from OFC) and on M2p_0, M2s_0 and A2p_0 (from P1.2M M4), all at seed 81. They used the same starts and plans and code that behaves the same (90e65e0 and fbe496d differ only in preflight.py). These 15 days are reused, listed by md5, and P1.3 adds their DUAL ends.

## 2. Fairness (point 2)

| what | how it is held equal | checked by |
|---|---|---|
| comparator | PROP's 5 + 1 day of the same case: for M, P1.2M's v2 rows; for A, P1.2R's rows (valid under battery 2, cap 2) | plan file md5; baseline_ratio checks that each day's plan equals PROP's day |
| start tree | PROP's starts_WGT_s8186.jsonl (md5 2a711655) | md5 in each day's log; rows preflight |
| resource model | battery 2 (participants form their own menus; MIN_KW 0.01 kW for every policy; the operator filters and never resizes) and cap 2 (the cap computed from the passive days only) | preflight versions=b2/c2 on every M day; of_check on every day |
| settings | P2, PTID_ETA_HOURS=120, D3, --arm VAL0, the hourly loop's 240 s solves | preflight settings |
| physical limits | budget (12, 2000, 30000, 20000), the power cap, the transformer, the band margin, at most 12 participants | per hour: the cap and budget are equal to PROP's day (G1) |
| exogenous data and noise | the loads, PV and PCC voltage come from streams keyed by case and day; meter gain and reading errors come from one stream per case, drawn in a fixed call sequence | G2 (below) |
| day end | the same DUAL: leader_fixed --dual --arms D --loop-arm WG --dual-limits WGT --certs --whole-tree --audit | rows --end --dual-limits WGT |

## 3. What is reported

### Spend (point 3)

Every quantity is given per rule, and for A, M and A + M.

- r_S = settled(baseline day) / settled(PROP's day), per case and repetition. Its distribution: median, quartiles, minimum, and the share below 0.95.
- The per-case mean of r_S over repetitions.
- The aggregate ratio: the sum of settled CNY over cases, divided by PROP's sum.
- r_C, the same ratio on committed CNY.
- Delivered kWh, and its ratio to PROP's.
- Participants ordered: in total, and per order hour.
- Procurement (order) hours.
- Plan hours by stop reason: target, cap, homes, band, transformer, no offer.
- Unspent CNY.
- Up and down counts.

**Sensitivity:** every accuracy comparison is repeated on the cases whose per-case mean r_S is at least 0.95, per rule. The number of cases kept is stated, and the results sit beside the full sample.

### Accuracy (point 4)

Each comparison is reported for A, M and A + M, in this order:

1. MAST accuracy;
2. right path;
3. behind cabinets;
4. cabinet lines found (out of the truth's);
5. extra (false) lines;
6. certificates (certified and found; wrong ones, in the rows and in the full check);
7. solver status. This covers the DUAL topology node MIQPs proved and stopped, the gaps in H against m = 4.6, and which differences rest on a stopped solve. Every paired comparison is also repeated on the cases where both days' DUAL solves were all proved.

**Pairing:** repetitions are averaged within each case first (the mean MAST over RAND-H's 5 or RAND-F's 2 repetitions). PROP is then compared with each rule case by case: better, worse or tie, the exact two-sided sign test, and the mean difference in meters kept.

### Interpretation (point 5)

- **The main tests** of topology-targeted procurement are PROP against RAND-H and PROP against EXC. Both use the same hours and hourly amounts as PROP; only who is ordered, and in which direction, differs.
- **RAND-F is secondary.** PROP orders in 95.1% of all hours (2192 of 2304: 1123 for A, 1069 for M, each out of 1152). So RAND-F's random timing changes little, and its timing effect should be read with caution.

## 4. Validation gates

| gate | when | must pass |
|---|---|---|
| G0 | before stage 1 | pinned code (fbe496d, unless the script needs a readout-only change, which is named before launch); strict pytest; preflight settings for every kind; inputs and the 15 reused days checked by md5; SCHEDTEST on the server |
| G2 | before stage 1 | exogenous data and reading noise match. Test on seed-81 days (PROP, plus a rep-1 RAND-H, RAND-F and EXC day) for 2 cases, one A and one M: the exogenous series and the realised reading errors (measured against true, less the fixed gains) must be equal hour by hour and meter by meter. Any difference stops P1.3 and goes to the user. |
| G1 | after stage 1 | every chain exits 0; rows preflight passes on every day; baseline_ratio prints "BASELINE CHECK PASSED" (plans equal PROP's, no order outside the plan hours or above the target, every repetition present); of_check passes on every day; DUAL ends are checked; per hour, the cap and budget equal PROP's day; the solver check is done. Then the stage-1 readout goes to the user, and stage 2 starts only on the user's word. |

## 5. Computational budget

Timings come from P1.2R and P1.2M. One 5 + 1 day plus its DUAL and the wrong-certificate check costs about 1.6 job-h for an M case, 1.2 for A1, A2p and A2s2, and 0.7 for N0. Baseline days ran at or below PROP's day time. That gives about 1.3 job-h per baseline day.

| stage | days | job-h | wall time (56 slots) |
|---|---|---|---|
| G2 test (on the server, before stage 1) | about 8 short days | about 5-10 | under 1 h |
| stage 1, seed 81 | 128 (113 new + 15 DUAL only) | about 155-170 | 3.5-4.5 h |
| stage 2, seeds 82-86 | 640 | about 830-870 | 16-18 h |
| total | 768 | about 1000 | about 21-24 h |

The registration estimated about 920 job-h. The code work (the phase script, the P1.3 readout and the G2 test) is done on the PC.

## 6. Not in P1.3 (point 7)

- The psi sensitivity, the transfer experiments (P1.5) and the EDP evaluation (P1.4) stay in the next plan.
- No further methodological change.
- No freeze and no independent confirmation.
- Seeds 93-94 stay untouched, and the EDP hold-out feeders are never accessed.
