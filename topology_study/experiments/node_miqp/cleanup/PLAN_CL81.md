# CL81: the cleaned probing settings against the current ones, seed 81

Written 2026-12-27, before any run. Development evidence only: seed 81, 16 cases (8 residential, 8 microgrid, 996 meters). No adoption, freeze or tag follows from it; seeds 93-94 stay untouched.

## Question

Is final accuracy no worse, and what does probing cost, with the settings of the cleanup (power limit round(0.2 N) kW, no limit on customers, no budgets, no lower limit on kappa)?

## Runs

| Group | Settings | Code | Jobs |
|---|---|---|---|
| CLN81 | new | d10a7409 | 16 probing days |
| CLO81 | current PROP, run again | eb22a6ac | 16 probing days |
| stored | current PROP | fbe496d (P1.2R for A, P1.2M for M) | none |

- Every day begins from PROP's stored start after 5 passive days (starts_WGT_s8186.jsonl, md5 2a711655). The new days read copies in which only the budget differs.
- One job is a full day: 24 hourly decisions, final identification from both starts, and every check of the earlier runs (settings, same demand, noise and start as the stored day, orders from offers, false certificates).
- Why run the current settings again: hourly orders stop at 20 s, so two runs with equal settings differ. CLO81 less the stored days shows that difference; it also shows whether newer code changed anything.
- The new code differs from eb22a6ac in the cleanup only.
- No benchmark, no no-order day: those come after a decision.

## Reading, fixed now

Main measure: MAST accuracy, meters misplaced in the 16 final trees. The stored days misplace 2 of 996.

1. **Valid** only if both groups pass every check.
2. **Not worse** if the new days misplace at most 5 meters (0.5 points) more than the worse of the two current runs, and have no more false certificates than it.
3. Otherwise **worse**: stop, and find the cause.

"Not worse" only means that seeds 82-86 are worth asking for. Sixteen cases cannot prove equality.

Also reported, without a rule: right path, behind cabinets, F1, cabinet lines, false lines, certificates; settled CNY, kW, customers ordered (most in an hour), hours at the power limit; solves stopped and their gaps; each case beside its two current runs. Every case in which the new day misplaces more meters than both current runs is looked at.

## Cost

About 35 job-hours on 32 cores: 2.5 to 3 hours, the largest microgrid cases last. It runs beside X3M in the queue ~/runs/PIPE (at most 58 cores).

## Repair during the run (2026-12-27, 16:50 UTC, before any accuracy was read)

Two new microgrid days (M1_1, M0_1) were refused after their 24 hours by noise_gate.py, which accepted power-limit version 2 only. The new settings are version 3, which preflight.py had already confirmed. The copy in ~/CLin now accepts versions 2 and 3; nothing else changed. cl_resume.sh continues both days from their last finished step and runs the group's final check when all 16 are done. No order or result was recomputed.

## Reading (2026-12-27)

Both groups passed. READING: not worse. New 2 of 996 meters misplaced, stored 2, repeated current 5; no false certificate. Settled 9,469 / 9,122 / 8,908 CNY. Table: PROBING_CLEANUP_REVIEW.md, section 5.

Reader change after the results arrived: collect.dual refused M2s_1 (new) because a false line inside the true line 63-65 makes the true line 63-67 hold two lines, which its bookkeeping identity counts as a cabinet line. All counts agree with the saved certificate (2 of 2 found, 0 false). cl_read.py now accepts exactly this situation and prints it; no measure and no rule changed. collect.py is not changed.
