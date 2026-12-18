# Live experiment inventory (paper programme, WG provisional reference)

Started 2026-12-18 08:45 UTC from `PAPER_PLAN_2026-12-18.md` and the user's decisions of 2026-12-18 (EXPERIMENTS.md,
"Decisions on the consolidated plan and phase P0"). One row per experiment; updated as each item moves. Job-h are
CPU-hours of one worker; "est." from the plan's unit costs, "actual" from the rows. Nothing here touches seeds 93-94.

Reference: WG = main_cases arm `WG` (W2 + select_price "gen") at ea6c5b7, `PTID_PENALTY=p2`, eta from the passive
hours (`PTID_ETA_HOURS` = 24 x passive days at x + 1), D3 days (`START_CLIMB=0,SWITCH_CLIMB=0`), DUAL day end
(`leader_fixed --dual --arms D --loop-arm WG --certs`). M-set world: the corrected battery world (D20) once built;
until then the P0 world ("menus").

| ID | Experiment and purpose | Cases, seeds | Reusable now | To run | Depends on | Status | Job-h est. / actual | Findings, open issues |
|---|---|---|---|---|---|---|---|---|
| R0 | WGS PART=full: WG and WS at 8 + 0, 6 + 0 (82-86), 5 + 0 starts, 5 + 1 + DUAL (81-86) | 96 x 2 arms | s81 at 8 + 0, 6 + 0 (copied) | running on the server since 06:20 UTC | - | running | ~330 / - | M halves of its 5 + 1 days are old-world (superseded by D20); A halves and all passive rows stay |
| P0-A0 | Readouts of R0: R1 rule at 8 + 0, 6 + 0, 5 + 0, 5 + 1 (WG vs OPT; 82-86 apart); DUAL path audit; certificates (unchecked != correct); cap_reached; solver | 96 | OPT, OPT-W0, W1, SB-P2 controls (mirrored; commit before P1) | analysis | R0 copied | 8 + 0, 6 + 0, 5 + 0 read (5 + 0: db877c4, `phaseW/WGS_starts_s8186.md`); 5 + 1 waits for WG's day and DUAL | ~8 / - | R1 as registered: WG fails search-stopped trees at 8 + 0 (18 vs 15) and 6 + 0 (32 vs 27; all from seed 81, 9 vs 4); every accuracy criterion passes; 6 + 0 wrong-cert UNDECIDED until WG's 82-86 full check; the 08:44 note's "passes every criterion" corrected (it used node MIQPs); 5 + 0: MAST 95.1% vs 95.0% (+3), FAILS behind cabinets (-1.5 pt) and exact cabinet lines (-2), both from cases with stopped solves; start-tree certificates undecided until the x5 checks |
| P0-A1 | Audit of old-world M orders under corrected physics | OPT, OPT-W0, W1 s81 M days now; WG 48 M days after R0 | x5 rows' hourly logs | analysis | - | s81 done (`phaseW/m_audit.py`); WG 48 after R0 | ~2 / <1 | 24 old-world M days (OPT, OPT-W0, W1 s81): 24.7% of ordered kWh not deliverable; 40.7% of meter-orders above the corrected hourly range; old shadow charge outside [0, E] in 2894 meter-hours; import over the limit 0 |
| P0-BAT | Corrected M-set battery world (F1's SoC world as the M world; D20) + validation V1-V7 | M2p_1 s81 (meter 50), zero-order days, pytest | F1 code (battery_replay.py) | code + PC smokes | - | built 4538c48, reviewed, fixed c37c1b0 (branch exp/paper_p0_20261218); one real closed-loop day (M2p_1 s81) running on the PC | ~5 / - | V1-V7 unit tests pass (63); review: multi-day M probing now refused (battery_days); V2 against the 6 + 0 batch within 2e-12 (power-flow floor), exact against the hour-by-hour passive day |
| P0-DUAL | DUAL extraction and certificate handling (merge x5 wrong-cert; unchecked certificates kept apart; recompute where the load leaf differs) | 96 | end_*.json, wrong-cert logs | code | - | readouts built (`phaseW/wgs_full_report.py`, `dual_audit.py`); job_dual reuse rule + logging in implementation | <1 / - | three certificate classes (correct / wrong / unchecked); UNDECIDED verdict when unchecked lines could decide |
| P0-PRE | Common preflight (P2, eta, WG settings, D3, world kind, participants) | - | phaseWGS.sh preflight | code | P0-BAT | pending | - | |
| P0-NOORD | No-order day equals the passive day (A1_0, M1_0 s81) | 2 | - | PC smoke | P0-BAT | pending | ~2 / - | |
| P0-BASE | RAND-H spend filling, RAND-F, EXC: code, registration, smokes | ~6 smokes | random_order (8859faa lineage) | code + smokes | P0-BAT | pending | ~6 / - | |
| P0-EDP | EDP pipeline under WG, P2, eta, D3, DUAL, corrected world (read-only check of the E15 scripts; their owner session coordinated) | 2 smokes | E15 layouts and generators | check + smokes | E15 owner | pending | ~4 / - | |
| P0-PROV | Durability: copy, md5, commit all WG/WS/control rows (phaseW) with commit ids and settings | - | mirrorW, runs/WGS | copy + commit | R0 | C1 done (3962a7b logs; 0187a14 `phaseW/PROVENANCE.md` by `phaseW/provenance.py`); C2 (WGS full) and C3 (OPT86 5 + x) when their chains end | - | 63 files, 1334 rows, all md5 records equal; end_*_s81.json hold no code field (commit from chain logs) |
| P1.1 | Passive: WG, SB-P2, builders, RG-t, RNJ-t at 8, 6, 5 + 0 | 96 | WG and SB-P2 at 8 + 0, 6 + 0; WG 5 + 0 starts | SB-P2 + builders 5 + 0; RG-t, RNJ-t (tuned on 81-83) | R0 | pending | ~16 / - | |
| P1.2 | Active vs passive: 5 + 0, 6 + 0, NOORD 5 + 1, proposed 5 + 1, all with DUAL, corrected world; OPT's 48 M days beside for D1 | 96 (+48 OPT M) | passive rows; A probing days of R0 | M proposed days, NOORD 96, OPT M 48 | P0 | pending | ~200 / - | |
| P1.3 | Targeting and economics: RAND-H x 5, RAND-F x 2, EXC vs proposed at matched settled spend | 96 each | none (old random days are VAL0-era) | all | P1.2 proposed days | pending | ~920 / - | |
| P1.4 | EDP own loads (14) + FIEEE (2): 8 + 0, 6 + 0, 5 + 0, 5 + 1 + DUAL, NOORD; baselines | 16 | layouts only (X240 rows are history) | all | P0-EDP | pending | ~60 / - | |
| P1.5 | Transfer matrix: passive, random, EXC, proposed data x RNJ/RG, SB-P2, Algorithm 1 (single start), DUAL | 96 x 4 data | DUAL and SS-N from the ends | baselines on each dataset | P1.2, P1.3 | pending | ~90 / - | |
| P2 | E2 batch (WG-r2, W0, W0N, WGB, SB-P2 at 8 + 0, 6 + 0); UW; FQ; SS-N/SS-L; psi 5000 and 80000; 4 + 1 vs 5 + 0; closed-loop noise band; solver checks | 96 | first tree, pass logs | as listed | P1 | pending | ~1,100 / - | |
| P3 | Noise, cables, unmetered, participation, delivery and battery use, model mismatch, scalability | representative | - | as listed | P1 | pending | ~185 / - | |
| P4 | Standalone, final registration, 93-94, seven EDP feeders, eight new layouts | - | - | ON HOLD (planning only) | freeze (not authorised) | on hold | - | |
