# OFC readout: the seed-81 M cases, original (battery 1, cap 1: P1.2R's rows, code a6f837c) against final (battery 2, cap 2: OF + CAP, the combined head), case by case

PROP 5 + 1 from PROP's 5-day starts; the tree is DUAL's (leader_fixed --dual --arms D --loop-arm WG --dual-limits WGT). MAST accuracy first (meters the root-preserving MAST keeps / meters), cabinet lines the tree has (of the case's), false lines, whether the tree is the same (whole: with the unmetered load / on the meters); committed and settled CNY, delivered kWh, orders (meter orders, in order hours) as of_check recomputes them; DUAL's node MIQPs proved/stopped in the topology steps (largest stopped gap in H; m = 4.6); of_check's own-range / resized blocks (the original's version-1 M orders); order hours at the power cap (sum |accepted kW| within of_check's tolerance of the cap as each row's code computed it).

| case | MAST orig | MAST final | cabinet lines orig / final (of) | false lines orig / final | same tree (whole / meters) | committed CNY orig / final | settled CNY orig / final | delivered kWh orig / final | orders (hours) orig / final | node MIQPs proved/stopped orig | final | own / resized (orig) | hours at the cap orig / final |
| --- | ---: | ---: | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| M2p_0 | 74/74 | 74/74 | 2 / 2 (2) | 0 / 0 | yes / yes | 749.1 / 795.7 | 718.2 / 777.4 | 318.22 / 317.75 | 96 (24) / 105 (24) | 39/0 | 39/0 | 96 / 0 | 0 / 1 |
| M2p_1 | 74/74 | 74/74 | 2 / 2 (2) | 0 / 0 | yes / yes | 767.8 / 782.1 | 750.4 / 762.7 | 300.74 / 298.00 | 87 (24) / 87 (24) | 57/0 | 70/0 | 87 / 0 | 0 / 0 |
| M2s_0 | 68/68 | 68/68 | 2 / 2 (2) | 0 / 0 | yes / yes | 694.9 / 666.1 | 687.0 / 657.2 | 271.19 / 272.07 | 121 (24) / 103 (24) | 60/0 | 70/0 | 121 / 0 | 0 / 1 |
| M2s_1 | 68/68 | 68/68 | 2 / 2 (2) | 0 / 0 | yes / yes | 770.5 / 719.8 | 755.5 / 709.3 | 295.46 / 266.45 | 120 (24) / 89 (20) | 39/0 | 38/0 | 120 / 0 | 2 / 0 |
| M0_0 | 55/55 | 55/55 | 0 / 0 (0) | 0 / 0 | yes / yes | 522.6 / 487.6 | 509.7 / 484.1 | 235.84 / 238.26 | 85 (24) / 74 (24) | 44/0 | 43/0 | 85 / 0 | 0 / 0 |
| M0_1 | 55/55 | 55/55 | 0 / 0 (0) | 0 / 0 | yes / yes | 422.5 / 397.2 | 409.6 / 374.4 | 213.72 / 205.14 | 85 (24) / 83 (24) | 15/0 | 15/0 | 85 / 0 | 0 / 0 |
| M1_0 | 52/52 | 52/52 | 1 / 1 (1) | 0 / 0 | yes / yes | 555.2 / 562.1 | 547.7 / 558.7 | 211.16 / 210.09 | 83 (24) / 70 (24) | 40/0 | 65/0 | 83 / 0 | 0 / 0 |
| M1_1 | 51/52 | 51/52 | 0 / 0 (1) | 1 / 1 | yes / yes | 478.0 / 479.9 | 466.5 / 473.2 | 192.18 / 195.66 | 93 (24) / 73 (24) | 65/0 | 65/0 | 93 / 0 | 0 / 0 |

Pooled, 8 cases: MAST original 497/498 (99.8%), final 497/498 (99.8%), +0.0 points; final better on 0, worse on 0; cabinet lines 9 / 9 of 10; false lines 1 / 1; trees the same 8 (on the meters 8); committed 4960.6 / 4890.5 CNY; settled 4844.8 / 4797.0 CNY; delivered 2038.51 / 2003.43 kWh; orders 770 / 684 in 192 / 188 order hours; the original's own-range blocks 770, resized 0; order hours at the power cap 2 / 2.

Solver: DUAL's node MIQPs in the topology steps, original 359 proved, 0 stopped (largest gap 0.00 H); final 405 proved, 0 stopped (largest 0.00 H); m = 4.6. Certificates' node MIQPs stopped: 0 / 0. Cases whose node MIQPs all proved in both: 8 of 8. Differences (MAST, cabinet lines or meter groupings) resting on a stopped solve: none.

of_check: original: OF CHECK PASSED; final PROP: OF CHECK PASSED; baselines: OF CHECK PASSED.
- original: orig_x5_WGT_M_s81.jsonl: no violation
- final PROP: x5_WGT_M0_s81.jsonl: no violation
- final PROP: x5_WGT_M1_s81.jsonl: no violation
- final PROP: x5_WGT_M2p_s81.jsonl: no violation
- final PROP: x5_WGT_M2s_s81.jsonl: no violation
- baselines: x5_EXC1_M1_0_s81.jsonl: no violation
- baselines: x5_EXC1_M2p_1_s81.jsonl: no violation
- baselines: x5_RAND-F1_M1_0_s81.jsonl: no violation
- baselines: x5_RAND-F1_M2p_1_s81.jsonl: no violation
- baselines: x5_RAND-H1_M1_0_s81.jsonl: no violation
- baselines: x5_RAND-H1_M2p_1_s81.jsonl: no violation

## The baselines (days only; plan = the final PROP day of the same case)

| case | rule | rep | of_check (its file) | r_S (settled / plan) | plan CNY | committed CNY | settled CNY | delivered kWh | orders (hours) | final PROP day: settled CNY, delivered kWh |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | --- | --- |
| M2p_1 | EXC | 1 | no violation | 0.9989 | 762.7 | 776.4 | 761.9 | 305.00 | 229 (24) | 762.7, 298.00 |
| M2p_1 | RAND-F | 1 | no violation | 0.9998 | 762.7 | 783.9 | 762.6 | 279.14 | 141 (24) | 762.7, 298.00 |
| M2p_1 | RAND-H | 1 | no violation | 0.9936 | 762.7 | 775.5 | 757.8 | 279.96 | 145 (24) | 762.7, 298.00 |
| M1_0 | EXC | 1 | no violation | 1.0000 | 558.7 | 579.4 | 558.7 | 207.51 | 175 (24) | 558.7, 210.09 |
| M1_0 | RAND-F | 1 | no violation | 0.9894 | 558.7 | 587.7 | 552.8 | 199.09 | 111 (24) | 558.7, 210.09 |
| M1_0 | RAND-H | 1 | no violation | 0.9746 | 558.7 | 561.2 | 544.6 | 189.18 | 100 (24) | 558.7, 210.09 |

## The plan's four material criteria (EXPERIMENTS.md, PLANNED 2026-12-19 16:03 UTC)

- 1. any of_check violation: not met (none: the original, the final PROP days and the baseline days all OF CHECK PASSED)
- 2. a MAST change of 1 point pooled: not met (99.80% -> 99.80%, +0.00 points)
- 3. a cabinet line found or lost on a case whose node MIQPs all proved in both: not met (on such cases: none; on any case: none)
- 4. settled CNY or delivered kWh pooled changed by 10% or more: not met (settled 4844.8 -> 4797.0 CNY (-1.0%), delivered 2038.51 -> 2003.43 kWh (-1.7%))

MATERIAL: no, none of the four criteria met
