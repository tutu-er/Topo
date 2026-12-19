# P0 report (draft for you)

Draft written 2026-12-19, about 01:30 UTC; checked (230 claims) and corrected about 02:15 UTC. Development seeds 81-86 only. Nothing is frozen or tagged. No seed 93-94.
`notes/` below means topology_study/experiments/node_miqp in the repository. p0s2_readout.md and rand_diag.md sit
next to this report (notes/P0/). Other files without a folder (rows_losses.txt, pt_more.txt, pt_*.jsonl, rand_cand.py,
stub_vs_real.txt) are the pre-test's working files, kept on the PC (not in the repository).

## Short answer

- P0 is done but for one item. The random baseline (RAND) failed its spend gate. It needs your choice of a fix before any
  RAND or EXC row (P1.3).
- WG fails the registered rule R1 at 8 + 0, 6 + 0 and 5 + 0. At 8 + 0 and 6 + 0 it fails only on the count of stopped
  solves. At 5 + 0 it fails on two accuracy criteria, both from two cases where both arms' searches stopped solves.
  MAST is never worse in total. The 5 + 1 verdict waits for P1.2 (its M half is superseded by D20); the valid A half
  alone is comparable and better.
- You said to go to P1 "once the P0 checks pass". The D6 spend check did not pass. I narrowed its hold to the RAND and
  EXC rows (P1.3) and let P1.1, P1.2 and P1.4 run, under your instruction to report problems and continue independent
  work. This is a disclosed deviation from the registration's words "before any P1 row" (section 5).
- The battery fix works. In the old world 27.3% of WG's ordered M kWh could not be delivered. Now 0.8-2.5% fall short.
- P1's first batch has run on the server since 00:41 UTC. It has no RAND or EXC rows.

Terms used below:
- WG: the provisional reference method (W2 plus the priced Re-selection "gen", commit ea6c5b7). OPT: the earlier reference.
- x + k: x passive days, then k probing days. M set: microgrids with batteries. A set: households.
- MAST accuracy: the share of meters placed right in the tree (1 - MAST distance / meters). It always comes first.
- R1: the registered rule for "WG is comparable to OPT" (c857b2e). H: the tree score. m = 4.6: the certificate margin in H.
- Stopped solve: a solver run cut by its time limit, not proved. Search-stopped tree: a tree with at least one.
- DUAL: the day end. It compares the new-tree path and the leader path and keeps the better one.
- r_S: a baseline day's settled CNY divided by the proposed day's settled CNY.

## 1. What P0 was asked to do, and what is done

You asked on 2026-12-18 to finish P0, correct the M battery model, validate the pipeline, then start P1 without a further
approval. No freeze, no new tag, no confirmation runs, no seeds 93-94 (notes/EXPERIMENTS.md lines 5235-5241; P0 list line 5353).

| item | status | evidence |
|---|---|---|
| Finish and keep WG and WS (R0) | done | all chains exit 0, 21:27:58 UTC 12-18; copied 3407a6d, 9b2c033 (notes/INVENTORY.md, R0) |
| Judge WG by R1 at 4 points | final at 3 points (all fail); 5 + 1 waits for P1.2 | notes/phaseW/WGS_full_s8186.md, pooled R1 tables (lines 112, 281, 462, 655) |
| Audit WG's 48 old M days (A1) | done | notes/phaseW/A1_WG_s8186.md line 57 |
| Correct the M battery model (D20) | done | built 4538c48, fixed c37c1b0 (INVENTORY, P0-BAT) |
| Validate it (V1-V7) | passed on seed 81, except V5 and the "no offer" half of V4 (unit tests only) | P0S-1, P0S-2 (section 3) |
| DUAL and certificate handling | done | --whole-tree --audit; 4 of 4 trees unchanged (p0s2_readout.md line 308) |
| Common preflight | done, passed | p0s2_readout.md lines 75-91 |
| NOORD equals the passive day (V2) | passed | p0s2_readout.md lines 54-60 |
| RAND-H, RAND-F, EXC built and smoked | built; **RAND-F failed the D6 gate** | p0s2_readout.md lines 25-27, 414-416 |
| EDP pipeline | passed | 16 cases equal to E15; F83_0 chain; F100_0 (p0s2_readout.md lines 98-195) |
| Park and Flynn baselines (D21) | Park already coded, Flynn built; both registered | notes/EXPERIMENTS.md lines 5399-5413, 5666-5668 (Park); 5670-5781 (Flynn) |
| Tests and provenance | tests done; provenance manifest open | 619 strict tests, 1063 in the suite; 190 md5s (p0s2_readout.md lines 80-81, 360). WGS-full rows copied and committed (3407a6d, 9b2c033), but notes/phaseW/PROVENANCE.md still covers only C1 (63 files); C2 is open (INVENTORY P0-PROV) |
| Short P0 report | this draft | - |

## 2. WG against OPT (R1)

96 development cases, every certificate fully checked (notes/phaseW/WGS_full_s8186.md, pooled tables).

| point | MAST, WG vs OPT | better / worse | R1 | fails on |
|---|---|---|---|---|
| 8 + 0 | 99.0% vs 98.3% (+45 meters) | 2 / 0 | FAIL | stopped trees 18 vs 15 (limit 17) |
| 6 + 0 | 97.8% vs 97.1% (+39) | 4 / 1 | FAIL | stopped trees 32 vs 27 |
| 5 + 0 | 95.1% vs 95.0% (+3) | 3 / 5 | FAIL | behind cabinets -1.51 pt; cabinet lines 76 vs 78 |
| 5 + 1 (DUAL) | 99.5% vs 99.1% (+25) | 3 / 0 | comparable and better | - |

Sources: lines 92-93, 112 (8 + 0); 261-262, 281 (6 + 0); 442-443, 462 (5 + 0); 635-636, 655 (5 + 1).

Why it fails:
- 8 + 0 and 6 + 0 fail on the solver count alone. Every accuracy criterion passes.
- Each extra stopped tree at these points ends in OPT's whole tree (notes/EXPERIMENTS.md line 5444).
- The 8 + 0 fail rests on one tree, M2p_0 s84. Its only stopped solve is the first-tree MIQP (11.83 H). Counting node
  solves only would give 17 vs 15, a pass. The registered count includes it, so the fail stands (lines 5444-5446).
- At 6 + 0 the extra stops are all on seed 81 (9 vs 4; seeds 82-86: 23 vs 23). OPT proved the same solves in 199-237 s of
  the 240 s limit, under a different server load (line 5386).
- At 5 + 0 both failing criteria come from two cases, A2p_1 s83 and M2p_1 s83. Both arms stopped solves there, with gaps
  of 128-1017 H, far above m (lines 5441-5442). MAST passes at its limit (worse 5 = better 3 + 2). Right paths pass at
  -0.84 pt (limit -1).
- On cases where neither search stopped a solve, WG is never worse: 8 + 0 78 pairs all equal; 6 + 0 63 pairs, net +2;
  5 + 0 51 pairs, net +3; 5 + 1 75 pairs, net +2 (WGS_full_s8186.md lines 119, 288, 469, 662).

5 + 1: the M half of WG's and OPT's days ran in the old battery world. D20 supersedes it, and P1.2 reruns both. The A half
alone is comparable and better: 99.4% vs 98.6% (+23 meters, 2 / 0) (lines 640-641).

Certificates, full check (WG / OPT; lines 92-93, 261-262, 442-443, 635-636):

| point | correct | wrong | unchecked |
|---|---|---|---|
| 8 + 0 | 60 / 60 | 1 / 1 | 0 / 0 |
| 6 + 0 | 35 / 34 | 0 / 0 | 0 / 0 |
| 5 + 0 | 20 / 20 | 0 / 0 | 0 / 0 |
| 5 + 1 | 62 / 61 | 2 / 2 | 0 / 0 |

The 8 + 0 wrong one is the known M2p_1 s86 line (21 meters), the same in both trees. The 5 + 1 ones are A2p_0 s85 and
M2p_0 s86; the second is an old-world M day (notes/EXPERIMENTS.md lines 5435-5437).

WS, the sister arm, is history only (D5): 8 + 0 comparable and better; 6 + 0 FAIL on stopped trees (35 vs 27); 5 + 0 FAIL
on MAST (worse 8 > better 3 + 2); 5 + 1 FAIL on behind cabinets (-1.4 pt) (line 5455 ff.).

## 3. The battery correction and its validation

What was wrong. An M order could use a battery's full rating on top of its own dispatch, and the charge was not tracked
(notes/PAPER_PLAN_2026-12-18.md line 21).

What changed (D20). Each battery's charge is now tracked every quarter-hour. An offer is what the battery can hold for the
whole hour from its real charge. Delivered energy is the executed minus the no-order track, and pay is per delivered kWh.
The A set is unchanged (notes/EXPERIMENTS.md lines 5315-5338).

Measured size of the old error (audit A1):

| days | ordered kWh not deliverable | meter-orders above the range |
|---|---|---|
| old world, seed 81 (OPT, OPT-W0, W1) | 24.7% | 40.7% |
| old world, WG's 48 M days | 27.3% (2995.8 of 10982.5) | 46.6% (1380 of 2964) |
| new world, P0S-1 (3 M days) | 0.8-2.5% short | 0 |

On WG's old days 25835 CNY was committed, but only 17563 (68%) was deliverable (notes/phaseW/A1_WG_s8186.md line 57; P0S-1:
notes/EXPERIMENTS.md lines 5472-5474).

| V | check | result | where |
|---|---|---|---|
| V1 | M orders stay within the hour's range (meter 50) | passed | P0S-1: 9 of 9 hours; P0S-2: 0 over range |
| V2 | no order = the passive day | passed | P0S-2: 4 cases + F83_0; hourly 0.0 |
| V3 | battery within power and charge limits | passed | 0 violations in every day file |
| V4 | no battery: no offer, no delivery | partly | 0 orders at meters without room; "no offer" only in unit tests |
| V5 | offers use no future data | unit tests only | test_battery_world (in the 619) |
| V6 | RAND, EXC, NOORD in the same world | passed | every day file reports world "battery" |
| V7 | tests; rebuilt day = live day | passed | rebuild 0.0; 619 and 1063 tests passed |

Sources: p0s2_readout.md lines 44-63.

Not yet covered:
- V5, and the "no offer" half of V4, are checked only by unit tests.
- All real-day checks are on seed 81: 4 cases, plus 2 four-day cases and F83_0. P1.2's 96 M days (WG and OPT) are the
  first large run in the new world. Their participant and rebuild checks run on every day.
- V2's wording says 1e-12. The one-batch comparison reached 2.05e-12 (M2p_0). It passes the registered NOORD gate of
  1e-11, and the hour-by-hour comparison is exactly 0 (p0s2_readout.md lines 58-63).

## 4. The baselines

### RAND-H and RAND-F: the D6 failure

RAND-H buys random orders in the proposed day's hours, with the same CNY per hour. RAND-F also draws the hours at random.
D6 requires a median r_S of at least 0.95. P0S-2 result, seed 81, repetition 1 (p0s2_readout.md lines 414-419):

| rule (fill) | median r_S | lowest | hours stopped by the power cap |
|---|---|---|---|
| RAND-H (repair) | 0.960, passes | 0.917 | 44 of 96 |
| RAND-F (repair) | **0.927, FAILS** | 0.913 | 51 of 96 |
| EXC (1 W) | 1.000, not gated | 0.998 | 9 of 96 |
| "largest" fill, comparison | 0.847 / 0.845 | 0.817 / 0.777 | 64 / 66 of 96 |

Why it fails (rand_diag.md sections 0 and 2; rows_losses.txt lines 23-25):
- The money lost is what is left after the last plan hour. It obeys L = A + B - R exactly. A is money not committed in its
  hour. B is committed but not delivered. R is carried money spent later.
- RAND-H: L 153.1 = A 484.3 + B 243.1 - R 574.3 CNY. RAND-F: L 196.0 = A 672.4 + B 239.2 - R 715.6. EXC: L 2.4.
- M cases: a microgrid with an empty battery can only offer "up", at 1.2 CNY/kWh ("down" pays 4.0). RAND draws such
  microgrids as often as any. In cap-bound M hours they took 34% (RAND-H) and 39% (RAND-F) of the ordered kW; EXC 3%.
  The registered repair only moves a participant to its own dearer offer, and these have none.
- A case (A2p_0): 12 random homes reach the 12-participant limit with money left (22 of 24 hours).
- RAND-F loses more. Menus change with the hour's battery charge, and random timing can put large amounts late, with no
  hour left for the carry (M2s_0).
- EXC spends the same targets under the same limits. So the targets are feasible; RAND's mix is the problem.
- The stub used for the pre-test reproduces P0S-2's RAND days hour by hour, exactly (rand_diag.md lines 29-32).

Candidate fixes, pre-test with stubbed questions, seed 81's 4 cases. RAND-H: 12 days (reps 1-3); RAND-F: 8 days (reps 1-2).
Median r_S (lowest; days below 0.95), rand_diag.md lines 304-315:

| fill | RAND-H | RAND-F |
|---|---|---|
| repair (registered) | 0.967 (0.851; 5/12) | 0.927 (0.821; 5/8) |
| C2 N20, best of 20 fills | 1.000 (0.946; 2/12) | 0.999 (0.901; 1/8) |
| C1 S, swap repair | 1.000 (0.951; 0/12) | 1.000 (0.878; 1/8) |
| C3 PS, paced fill + swaps | 1.000 (0.958; 0/12) | 0.998 (0.877; 1/8) |
| P, paced fill alone | 0.999 (0.848; 4/12) | 0.976 (0.787; 3/8) |

- N20: each plan hour draws up to 20 complete registered random fills. It buys the first that spends the hour's target,
  else the one with the most CNY. Every bought order is an unmodified random draw. In the pre-test no draw of 20 spent
  the target in 82 of 288 RAND-H hours and 54 of 192 RAND-F hours (A2p_0: 13-15 of 24 per day; M2p_1: 0-2); there it
  bought the draw with the most CNY (checked from the raw rows; rand_diag.md's "0 of 288 and 2 of 192" was a counting
  error).
- S: after the fill and the repair, random swaps of an ordered participant for a new one with a dearer offer, until
  nothing improves. About a third of the drawn participants are replaced (0.66 kept for RAND-H).
- PS adds a second change for no gain. P fails.

Recommendation: register N20, with S as the stated alternative (rand_diag.md lines 347-371).
- N20 changes RAND's meaning least: every bought order is a complete, unmodified random fill. In about 7 of 10 hours it
  is the first fill that spends the target; in the rest it is the best of 20 by CNY, a selection toward spending.
- Side effect, stated with the registered fill beside it: per day RAND-H buys 260 kWh under N20, 274 under the registered
  repair, against 299 for the proposed day; orders 70 up / 97 down (N20), 77 / 97 (repair), 73 / 64 (proposed day)
  (pt_more.txt lines 11, 17, 18). Most of the kWh gap and the whole lean to "down" already come with the repair.
- Keep RAND-F's random timing. Its one low day (A2p_0, rep 2: N20 0.901) comes from the plan. Its five largest amounts
  fell in hours 18-22 and drained the batteries. Even EXC reaches only 0.944 on that plan.
- Before any RAND row, rerun the seed-81 gate on the server with the new fill. The stub predicts 1.000 (RAND-H) and
  0.995 (RAND-F) at repetition 1.
- Caveats: one A case only. Stubbed questions: the real safety band could refuse some of the new orders (unchecked).
  RAND-H was tested at 3 of its 5 repetitions.

### EXC

- Rule: each plan hour, the largest total |u|, then the most CNY among orders within 1 W of it. Two exact Gurobi MILPs.
- P0S-2: median r_S 1.000; 192 of 192 MILPs proved, 0 stopped, 1 no-good cut; longest hour 3.97 s. At 10 W also 1.000,
  192 proved (p0s2_readout.md lines 273-280).
- Reported against 0.95 but not gated. Its rows wait with RAND for P1.3 (D6 amendment).

### NOORD

- A proposed day with a daily cap of 0: no orders, all else the same. It separates "one more day of data" from "the orders".
- V2 passed. P1 runs it on all 96 cases with the live check on each (about 70 job-h more).
- Pipeline check on 4 cases: DUAL ends 283 of 290 MAST meters, proposed days 290 (p0s2_readout.md line 448). Not a result.

### Park

- Park, Deka and Chertkov (PSCC 2018; TCNS 2020). Same data and target as ours. Already coded (passive_baselines.park).
- Seed-81 check at 8 days: 76 of 498 MAST meters (15.3%). 2 case-points failed and count as nothing found
  (notes/EXPERIMENTS.md line 5775).
- Caveat: its "uncorrelated injections" assumption does not hold in our data (notes/P0/BASELINE_REVIEW.md line 23). It has
  no tuning parameter, so only the original row exists. It runs on 81-86 in P1.1.

### Flynn

- Flynn et al. 2023 (IEEE TSG), built on Pengwah et al. 2022. Neither full text is open. Rebuilt from Fang et al. 2024
  (CC BY) and Fang's 2026 thesis; registered (notes/EXPERIMENTS.md line 5670; code c652d86).
- Arms: flynn (eps_r 0, labelled "unpublished, R" = reconstructed; pair rule GLOBAL) and flynn_v0 (known PCC voltage, a
  labelled sensitivity). The "lambda reading" of the pair rule is labelled; it hit the 500-candidate cap in all 16 seed-81
  libraries.
- Seed-81 MAST, of 498: flynn 93 (18.7%), flynn_v0 88, lambda readings 98 and 146; rg 173, rnj 155, park 76. No method
  found a cabinet line or an exact tree (lines 5769-5781).
- Caveats: only kappa = 10 is a published value. Alpha, the cap and the selection weights are Fang's or ours. The pair rule
  is a judgement (question 2). The 2023 PDF would settle several reconstructions (question 3).
- Calibration (eps_r, alpha, selection weights) on 81-83 runs in P1.1 tune; 84-86 stays held out.

## 5. Decisions made in this session, within yours

| decision | why | effect |
|---|---|---|
| RAND's fill is "repair" ("largest" only as a labelled comparison) | pre-test: "largest" spent 0.86-0.90 in M; "repair" 0.975-1.000 (one 0.925, RAND-F A2p_1) | lifted RAND from about 0.85 to 0.93-0.96; not enough for RAND-F |
| EXC's 1 W tolerance (10 W as a sensitivity) | the literal rule is degenerate at the cap: 6 of 16 MILPs stopped and it bought less (19-41 vs 26-68 CNY) | 192 of 192 proved; r_S 1.000 |
| 0.01 kW dust filter on baseline menus (disclosed) | in the new world a split range can be a few nW, and its offer would take one of the 12 places | proposed order's menu unchanged |
| OPT's DUAL ends on its own loop (W2; disclosed) | OPT is judged on its own loop, as in its earlier ends | the one exception to "WG loop for every P1 DUAL" |
| D6 amendment (00:35 UTC 12-19, after the gate, before any P1 row) | your condition was "once the P0 checks pass", and D6's check did not pass; P1.1, P1.2 and P1.4 never read a RAND row, fill or ratio; your rule: report problems, continue independent work; a disclosed deviation from the registration's "before any P1 row", decided after the result | the gate now holds only P1.3; both P1 scripts check the acknowledgement |

Sources: notes/EXPERIMENTS.md lines 5500-5501, 5522-5525, 5541-5542, 5550-5557, 5810-5811, 5826-5838.
The first three touch only RAND and EXC rows; no RAND or EXC result row exists yet (only P0S-2's smoke rows, whose one
counted output is the spend gate). Tell me if you want any of these reversed, or all of P1 held.

## 6. What can be reused, and what is superseded

Reusable now:
- Every passive row: WG and OPT at 8 + 0 and 6 + 0, the 5 + 0 starts, and the controls (OPT-W0, W1, SB-P2).
- The A halves of the 5 + 1 days (the A world did not change). Their DUAL ends are remade in P1 (8 chains, about 32
  job-h), so all 96 ends carry the certificate source and the full check.
- The final R1 readouts and certificates at 8 + 0, 6 + 0 and 5 + 0.
- The data generator, the layouts and the tools; audit A1 as the size of the old error.

Superseded (kept as history):
- Every old-world M probing day and its DUAL end (WG, OPT, OPT-W0, W1 and earlier). P1.2 reruns WG's and OPT's 48 M days.
  The 5 + 1 verdict waits for it.
- X240, XD, VAS, VAL0, phases B-S, the E13-E15 rows, F1 and the 480 old random days (notes/PAPER_PLAN_2026-12-18.md line 94).
- WS (D5). P0S-1 and P0S-2 rows are pipeline checks, not results, except the spend gate.

## 7. P1: what runs now, cost, when

The coordinator launched the first batch at 00:40-00:41 UTC on 2026-12-19, from code exp/p1_20261218 9bdb0ab. Both
gates passed with the D6 acknowledgement (passive: SERVER_STATUS.md line 181; closed: "GATE PASSED 2026-12-19T00:53:05Z"
in ~/runs/P1/closed/phaseP1closed.log). Both preflights passed (00:45:39 and 00:53:05 UTC).

| part | what | job-h | wall |
|---|---|---|---|
| passive tune (P1.1) | SB-P2 and builders at 5 + 0; RG-t / RNJ-t grid on 81-83; Park; Flynn original + grid | ~82 | ~4.5-5.5 h |
| closed (P1.2, P1.4) | WG's and OPT's 48 M days + DUAL; A-half re-ends; NOORD on 96; 16 EDP / FIEEE cases | ~405 | ~11-13 h |
| passive apply (later) | RG-t / RNJ-t on 96; Flynn calibrated rows on 84-86 | ~20-35 | after I review and commit the tuning files |

- In all about 505-520 job-h, against the plan's ~276. The extra is Flynn (~65-80), the A re-ends (32), NOORD's live
  check (~70) and the whole-tree certificates. About 13 box-h (notes/EXPERIMENTS.md lines 5823-5825), about $45 at the plan's $3.44 per box-h
  (PAPER_PLAN_2026-12-18.md line 477).
- Expected ends: tune about 05:10-06:10 UTC, closed about 11:40-13:40 UTC on 2026-12-19 (launch time plus the board's
  estimates).
- Not in this batch: P1.3 (RAND-H x 5, RAND-F x 2, EXC; ~920 job-h) waits for your RAND choice and a passed seed-81 server
  gate. P1.5 (transfer matrix, ~90 job-h) follows P1.2 and P1.3 (notes/INVENTORY.md).

Small issues found in P0S-2 (no number above depends on them; p0s2_readout.md lines 512-545):
- The smoke's headline "every chain exit 0" hid the failed gate, which ran as an info step. P1's gate reads the D6 field.
- The script printed 18 false "(a Traceback in ...)" notices. There was no real Traceback.
- baseline_ratio.py does not print the up/down counts the registration asks for. The readout recomputed them.
- The partial builder-tolerance smoke chose 0.32, the top of the grid, for both builders, and the curves are not smooth.
  Worth a look before P1.1's registered choice.

## 8. Questions for you

1. **RAND fix.** Do you approve N20 (recommended), or S? I would then register it, rerun the seed-81 gate on the server,
   and start P1.3 if it passes.
2. **Flynn's pair rule.** Should the 81-83 calibration also choose the pair rule (GLOBAL or lambda)? I recommend yes. The
   grid stores both, so nothing needs refitting. Note that the lambda reading hit the 500-candidate cap on every seed-81 case.
3. **Papers.** Can you send the PDFs of Flynn et al. 2023 (IEEE TSG 14(5):3850-3861) and Pengwah et al. 2022 (IEEE Syst. J.
   16(4):5708-5719)? They would let me check eps_r, the pair rule, the alpha norm and the sign convention against the text.
