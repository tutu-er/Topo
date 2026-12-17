# D + D3 pilot, seed 81: result (2026-12-17)

Run on the server (not this PC, see PLAN.md: same-machine rule), phaseDD3.sh (md5 b84681af), checkout ~/Topo_W at
81908429, `PTID_PENALTY=orig`, launched 17:24 UTC by the coordinator (PID 172070). Control D + D0 = the W pilot's W1
chain on the same machine and code (x5_W1_s81, end_W1_s81). Both arms start from the same 16 W1 starting trees
(starts_W1_s81.jsonl, md5 5e933cd0). D + D3 rows carry `overrides: START_CLIMB 0, SWITCH_CLIMB 0`. The PC copy
(run_s81.sh) was stopped before it made any row. Rows copied to `server_s81/`.

D + D3 = D's day end (dual start, re-selection and Polish in every pass, no End Climb) after a probing day with no
intraday Climb. D + D0 = the same day end after VAL0's day with the Climb on. VAL0 = W1's logged tree (VAL0's day and
VAL0's own day end).

## 16 corrected cases at 5 + 1, in the registered order

| Measure | D + D0 | D + D3 | VAL0 |
|---|---|---|---|
| MAST accuracy (meters kept) | 99.90% (995/996) | 99.90% (995/996) | 99.90% (995/996) |
| Better / worse than D + D0 (cases) | - | 0 / 0 | - |
| Right path | 993 | 993 | 993 |
| Behind cabinets | 549/552 | 549/552 | 549/552 |
| Exact trees | 15 | 15 | 15 |
| Cabinet lines found | 20/20 | 20/20 | 20/20 |
| False lines | 0 | 0 | 0 |
| Certified cabinet lines | 8 | 11 | - |
| Wrong certificates (row check) | 0 | 0 | - |
| Probing cost (sum over 16 days) | 8,983 | 8,564 (-4.7%) | - |
| Probing hours / home-hours / kWh | 370 / 1,905 / 3,140 | 363 / 1,844 / 2,981 | - |
| Questions (targets) | 173 | 173 | - |
| Loop passes (chosen path) | 32 | 32 | - |
| Day minutes (sum) | 762 | 720 (-5.6%) | - |
| Day-end minutes (sum) | 292 | 289 | - |

Trees: D + D3 and D + D0 end with the same tree in all 16 cases, and that tree is VAL0's logged tree in all 16. Both
arms keep T_N's path everywhere (T_L ties or loses).

Certificates differ in 4 cases: A2p_0 0 -> 1, M2p_0 0 -> 2, M2s_0 1 -> 2, M2p_1 2 -> 1. With the trees the same, the
certificates differ only through the day's data (the probing hours differ) and the time-limited solves. In S8's
seed-81 interim, the order was the other way round: D0 11 and D3 7. Across two runs, the sign flips, which reads as
run-to-run spread, not a D3 effect.

Solver: node MIQPs proved / stopped: D + D0 791 / 5, D + D3 761 / 8. Every stopped solve's gap is below 0.02 in H, far
below one line's price (beta about 7), so no result rests on an unproved solve.

## Reading against the registration (PLAN.md section 1)

Satisfactory: MAST net 0 (>= 0), worse 0 (<= 1), exact trees, cabinet lines and false lines equal. The only material
difference is certificates, and those flip sign between runs. Dropping the intraday Climb changes no tree and costs
about 5% less probing and day time.

The registered follow-up for "certificates only" was one repeat of the days per arm to measure the spread. S8's
seed-81 rows already give a second run of the same comparison with the opposite sign, so a repeat adds little.
Whether to run it, and whether to extend D + D3 to seeds 82-86 (#3), is the user's call: they have since asked to
test the combined method (D3 + P2 + W2) instead of one change at a time.

The full wrong-certificate check of x5_DD3 (wrong_cert_check.py) was still running when this was written: see below.

**Full wrong-certificate check (exit 0, 20:11:43 UTC):** x5_DD3, day 1: 16 trees, 0 false cabinet lines, 0 certified
wrong (the starts: 7 false cabinet lines, 0 certified wrong). The day-end D trees equal the logged trees in all 16
cases, so this check covers them. Full log: server_s81/phaseDD3.log.
