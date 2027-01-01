# CL8286: the cleaned probing settings on seeds 82-86

Written 2026-12-28, before any run. The user: "Yes, run them". Development evidence only: seeds 82-86, 80 cases (40 residential, 40 microgrid, 4,980 meters). No adoption, freeze or tag follows from it; seeds 93-94 stay untouched.

## Runs

One group, CLN8286: 80 probing days with the new settings, code d10a7409, exactly as CLN81 (PLAN_CL81.md): PROP's stored start after 5 passive days with only the budget changed, 24 hourly decisions, final identification from both starts, all checks. The current settings are **not** run again; the stored PROP days (P1.2R for A, P1.2M for M) are the reference. On seed 81 a repeat of the current settings differed from the stored days by 3 of 996 meters.

## Reading, fixed now

The stored days misplace 27 of 4,980 meters (A 16, M 11; MAST 99.46%) with 1 false certificate.

1. **Valid** only if the group passes every check.
2. **Not worse** if the new days misplace at most 25 meters (0.5 points) more than the stored ones, so at most 52, and have at most 1 false certificate.
3. Otherwise **worse**: find the cause before anything else.

Also reported: the paired difference with its interval, for seeds 82-86 and for all 96 cases, A and M apart; right path, behind cabinets, F1, cabinet lines, false lines, certificates; settled CNY; most customers in an hour; hours at the power limit; stopped solves. Each case that misplaces more meters than its stored day is listed, and those worse by 3 meters or more are looked at. "Not worse" is a reason to propose adoption, not adoption.

## Cost

About 88 job-hours: 2.5 to 3.5 hours at 58 cores.

## Result (2026-12-28)

Group CLN8286 passed every check; copied with equal checksums. **Reading: not worse.** 30 of 4,980 meters misplaced (limit 52; stored 27), 0 false certificates (limit 1; stored 1). MAST 99.40% against 99.46%: -0.06 points [-0.23, +0.06], 3 cases better, 4 worse, 73 equal, none worse by 3 meters. All 96 cases: 99.46% against 99.51%, -0.05 [-0.20, +0.07]. Settled 45,696 CNY against 43,297 (+5.5%). 0 of 3,605 solves stopped. Full table: PROBING_CLEANUP_REVIEW.md, section 5.
