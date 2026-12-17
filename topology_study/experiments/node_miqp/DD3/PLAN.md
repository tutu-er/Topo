# D + D3 pilot and the remaining schedule (registered 2026-12-17 ~13:10 UTC, before any D + D3 row)

The user (2026-12-17): "Please prioritise a quick D + D3 closed-loop test and reorganise the remaining experimental
schedule ... allow the ongoing S8 and P2 experiments to finish without interruption ... Avoid redundant experiments and
keep individual methodological changes independently interpretable. Prioritize establishing the simplest reliable
final framework before launching further extensive comparisons. Do not freeze a new version or use confirmation seeds
93-94 yet ... We may use seed 81 to do all quick checks."

## 1. D + D3, the pilot

- **Method (one candidate framework, two changes at once on purpose; each was tested apart in S0 and S8):**
  - x + 0 and the 5 + 0 start: Algorithm 1 = arm `VLPE` (VAL0's search, re-selection in every pass, Polish inside the
    loop, no out-of-loop Polish, End Climb, root swap, prune or decided step) = S0's C (no probing leader yet).
  - Probing day: VAL0's daytime policy with the intraday Climb off (S8's D3: `START_CLIMB=0,SWITCH_CLIMB=0`; the
    questions are built from the start tree and from each new leader directly). Everything else VAL0's (margins, window,
    rivals, evidence, order MIQP, psi fixed, corrected participants, budget).
  - Day end: D (`leader_fixed.py --dual --arms D --certs`): T_N^0 and T_L^0 (leader after hour 24) through the same
    loop, the lower H kept (tie keeps T_N), then the full certificate check. No End Climb, no day-end Polish outside the
    loop. The day end follows hour 24, so running it after the day equals running it inside `probe_cert`. The day row's
    own logged rule-B end is a reference only.
- **Code:** cf9eb02 (branch exp/p2_penalty_20261217) with `PTID_PENALTY=orig`, which is dc8faa7 bit for bit (P2 study's
  PROTOCOL.md). No code change for this pilot.
- **Control D + D0:** the P2 study's ORIG chain on seed 81 (running on this PC since 12:28 UTC): the same 5 + 0 starts
  (`starts_orig.jsonl`, copied here as `starts_D.jsonl` with its md5), VAL0's daytime with the Climb on, the same D day
  end. So D + D3 and D + D0 differ only in the intraday Climb. **Reference:** VAL0's own 5 + 1 on seed 81 (K100's A days,
  P1's corrected M days) from VAL0's starts (its starts differ, so it is read beside, not paired as the control).
- **Run:** `DD3/run_s81.sh` (4 workers on this PC, beside P2's 6): waits for P2's 16 ORIG starts, then the 16 days,
  the participants check, D's day end with certificates.
- **Measures**, in this order, against D + D0 paired by case (VAL0 beside): MAST (net, better / worse / equal); exact
  trees, cabinet lines exact, right paths (all, behind cabinets), false lines; certified cabinet lines and wrong
  certificates (full check); probing cost (CNY a day, orders, kWh); convergence (leader switches, questions rebuilt,
  Algorithm 1's passes and stop reasons at the day end, per start); runtime (day minutes, day-end seconds); solver check
  (hourly order MIQPs stopped at 20 s; node MIQPs proved / stopped; differences resting on stopped solves named).
- **Pilot verdict (seed 81, 16 cases; interim):** satisfactory when, against D + D0, MAST net >= 0 with worse <= 1, and
  exact trees, cabinet lines, false lines each within 1. If certification is the only material difference, it is
  checked apart for solver variability before any reading: the same 16 days rerun once more under each arm (as S8
  found: the time-limited hourly order MIQP alone changes the orders from the first stopped hour), and a difference
  inside the D0-vs-D0 spread is not counted.
- **Then (on the user's word):** the 80 cases of seeds 82-86 on the server, R1's comparable / better criteria on the
  96 pooled, D3 preferred when comparable (simpler). It reuses D's starts and D + D0 from the P2 study's ORIG chain on
  82-86 (phaseP2.sh), so only D + D3's 80 days and day ends are new.

## 2. The remaining schedule, by priority (one change at a time against one base)

The base for every new comparison is **D + D0 under ORIG** (the P2 study's ORIG chain). Each change (intraday Climb,
line price, node price) is tested alone against it; only the changes that pass are combined, and the combination is
run once at the end. Cost: job-hours (one worker-hour; server ~$0.055 per job-hour at 62 slots), from measured rates: a
5 + 1 day ~0.9 h (VA: 2577 min / 48 days), D's day end ~0.29 h (S0: 1027 s), a 5 + 0 start ~0.3 h, an 8 + 0 / 6 + 0
tree ~0.25 h; the long M2p cases set the tails.

| # | Task | Purpose | Depends on | Done | Reusable | Still to run | Cost (job-h) |
|---|---|---|---|---|---|---|---|
| 0 | **S8 (running, server)**: D1, D3 on VAL0's day, seeds 82-86 | Can the intraday Climb go (VAL0 day end)? | - | s81 (D0 = D1 = D3 on MAST; certified 11/8/7, solver noise) | D0 = VAL0's days | the 82-86 groups and wrong checks already queued | in the queue (~145) |
| 1 | **P2 study s81 (running, this PC)**: ORIG / BIC / P2 on D | Line price; ORIG = the D + D0 base | - | P2 PRELIMINARY (eta, prices) | - | its chains (starts, days, D ends, 8 + 0, 6 + 0) | ~100 (running) |
| 2 | **D + D3 pilot s81 (this PC)** | One loop + no intraday Climb, closed loop | 1's ORIG starts | - | D + D0 = 1's ORIG | 16 days + 16 D ends | ~19 |
| 3 | D + D3 seeds 82-86 (server) | The 96-case verdict for #2 | 2 satisfactory; 4's ORIG chain | - | D starts, D + D0 from 4 | 80 days + 80 D ends | ~95 |
| 4 | P2 study seeds 82-86 (server, phaseP2.sh) | Line price verdict; D + D0 base on 96 | 1's interim | - | - | 3 arms x 80 (start, day, end, 8 + 0, 6 + 0) | ~490 (ORIG alone ~165) |
| 5 | W0-W2 node-level complexity on D (registration by the Repository overview session): W0 = no node price, W1 = D's price (0.5 ln(2^c-c-2) at nodes with c > 9) = ORIG = the base, W2 = that price at every node with c >= 3 | Wide-node price: keep, change or drop | 1 (W1 = the base) | - | s81: W1 rerun on the server beside W0, W2 (the PC's ORIG rows read as a cross-machine repeat: time-limited solves make PC and server rows differ); 82-86: W1 = 4's ORIG server rows | s81: W0, W1, W2 on the server (~33); 82-86: W0, W2 | s81 ~33; 82-86 ~260 |
| 6 | The combination (only the changes that passed 3, 4, 5) | One final framework, 4 points, 96 dev cases, SB and best builder beside | 3, 4, 5 | - | each passing arm's rows if only one change passed | 96 x (8 + 0, 6 + 0, 5 + 0, 5 + 1) if two or more changes combine | 0 to ~210 |
| 7 | Solver variability (only if a verdict rests on certificates) | Run-to-run spread of the time-limited order MIQP | 2 or 3 | S8 s81 | - | one repeat of the days in question | ~15-90 |
| 8 | Paper tables on the final framework (dev 81-86): I (E1), II (E4 ladder x = 3-7), III census, IV ablations (E2, on the final structure), E3/N1 solve times, E4b (s81 hourly logs), E5 hidden load (72 twins + 12 days), E10 data/noise curve (+ E6 cables), E12 one day, E13 baselines on probed data, E14 cost frontier (6 + 2, 5 + 3), random baseline at matched CNY, R3 margins (offline `cert_margin.py`) | The paper's development evidence | 6 | for VAL0 / X240 only | 6's rows (Table I, II at x = 5, 6, 8), all logs for E3/N1, E4b, E12, III; R3 offline from the certificates | the ladder x = 3, 4, 6, 7; E2's arms; E5; E10; E13; E14; random baseline | ~900-1300 |
| 9 | Freeze, amendment, E7 confirmation on seeds 93-94 | The registered predictions | 8 and the user's word | - | - | 24 cases, E7's points | ~150 |

**Held (recommended): phase S's queue after S8.** S1/S2 (day-end paths and End Climb under VAL0's rules): D has no End
Climb and S0 already measured the second start (B vs A), so they answer a question the base no longer asks. S3 (VLP's
M days), R3 and R5a (margins and day-end rules under VAL0) and the random baseline's M days under VAL0: their
results would be rerun on the final framework in #8 anyway (R3 offline from its certificates). Holding them frees the
server for #3-#5. They are not deleted; any can run later if the final framework keeps VAL0's day end.

Same machine for paired arms: the hourly order MIQP and other limits are time-bound, so a control is reused only from
the same machine (D + D3 and D + D0 both on this PC for seed 81; both on the server for 82-86).

**Hold applied (the user: "Yes, pause it"; coordinator, 13:08 UTC):** phase S's scheduler 5639 paused (kill -STOP), S8's
running groups left to finish. Already ended before the pause, so their rows are reusable: S1/S2 (s12_A_*, s12_M_*, all
6), S3 (s3_VLP_s81, s3_VLP_s8286) and the random baseline's q_M_s81_r1. Not started: the other random repetitions,
R3, R5a. S8's wrong-cert checks (d1_wrong, d3_wrong) sit behind them in the queue and need a separate launch (the
user's call in the coordinator session).

Rules kept: one change per arm against the same base, seed 81 first for every new variant, no new arms beyond this
table without the user's word, MAST first, solver check in every report, seeds 93-94 untouched, nothing frozen.
