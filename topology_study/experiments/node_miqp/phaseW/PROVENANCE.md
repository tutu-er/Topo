# phaseW provenance manifest (D18)

Written by `provenance.py` on top of notes commit 3962a7b: 63 files (36 row files, 27 logs), 1334 rows; by kind: current reference 8 row files, 384 rows; control 27 row files, 946 rows; historical 1 row file, 4 rows.
Regenerate: `python -B phaseW/provenance.py --md5 <dir of the md5 records> [uncommitted files]` from `topology_study/experiments/node_miqp`.

| file | kind | rows | bytes | md5 | md5 record | server run dir | code commit (dirty) | penalty kind / eta_hours | arms (switch set) | node MIQPs proved / stopped | logs naming it, or last line | notes commit | note |
| --- | --- | ---: | ---: | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| d6_WG_s81.jsonl | current reference | 16 | 701431 | ef928de8 | - | ~/runs/WGS/ (log) | ea6c5b7a clean | p2 / None | arm WG | 608 / 14 of 622; 10 trees with a stop | chain_WG_s81.log | 1f13a8a | - |
| d6_WG_s8286.jsonl | current reference | 80 | 3432242 | 858c3482 | - | ~/runs/WGS/ (name) | ea6c5b7a clean | p2 / None | arm WG | 2790 / 54 of 2844; 26 trees with a stop | - | dc9fe6b | - |
| d6_WS_s81.jsonl | current reference | 16 | 702075 | f7e33c0e | - | ~/runs/WGS/ (log) | ea6c5b7a clean | p2 / None | arm WS | 609 / 13 of 622; 10 trees with a stop | chain_WS_s81.log | 1f13a8a | - |
| d6_WS_s8286.jsonl | current reference | 80 | 3461162 | 04809548 | - | ~/runs/WGS/ (name) | ea6c5b7a clean | p2 / None | arm WS | 2857 / 60 of 2917; 30 trees with a stop | - | dc9fe6b | - |
| d8_WG_s81.jsonl | current reference | 16 | 652535 | 4160c74a | - | ~/runs/WGS/ (log) | ea6c5b7a clean | p2 / None | arm WG | 480 / 4 of 484; 2 trees with a stop | chain_WG_s81.log | 4486acb | - |
| d8_WG_s8286.jsonl | current reference | 80 | 3153413 | 6f8f6110 | - | ~/runs/WGS/ (name) | ea6c5b7a clean | p2 / None | arm WG | 2182 / 17 of 2199; 15 trees with a stop | - | c32078b | - |
| d8_WS_s81.jsonl | current reference | 16 | 652453 | 70d1f033 | - | ~/runs/WGS/ (log) | ea6c5b7a clean | p2 / None | arm WS | 481 / 3 of 484; 2 trees with a stop | chain_WS_s81.log | 4486acb | - |
| d8_WS_s8286.jsonl | current reference | 80 | 3162950 | ebd0ecf3 | - | ~/runs/WGS/ (name) | ea6c5b7a clean | p2 / None | arm WS | 2196 / 16 of 2212; 14 trees with a stop | - | c32078b | - |
| chain_WG_s81.log | current reference | - | 4990 | d3521c24 | - | ~/runs/WGS/ (its paths) | log: ea6c5b7a | - | - | - | last: exit 0 2026-12-18T05:49:11Z | 1f13a8a | - |
| chain_WS_s81.log | current reference | - | 4992 | 1052aef7 | - | ~/runs/WGS/ (its paths) | log: ea6c5b7a | - | - | - | last: exit 0 2026-12-18T06:18:26Z | 1f13a8a | - |
| pytest_wgs_s81.log | current reference | - | 100 | 92d45c9e | - | ~/runs/WGS/ (name) | - | - | - | - | last: 63 passed in 23.54s | 8855d4c | - |
| d6_OPTW0_s81.jsonl | control | 16 | 649679 | 3a16e28c | equal (optw0_all) | ~/runs/W/ (log) | 81908429 clean | p2 / None | arm W0 | 582 / 8 of 590; 5 trees with a stop | chain_OPTW0_s81.log | 0baa0f6 | - |
| d6_OPTW0_s8286.jsonl | control | 80 | 3312398 | 483600a7 | - | ~/runs/W/ (name) | 81908429 clean | p2 / None | arm W0 | 2884 / 41 of 2925; 23 trees with a stop | - | fbbc5d7 | - |
| d6_OPT_s81.jsonl | control | 16 | 656760 | adf83ae5 | equal (opt_srv, srv) | ~/runs/W/ (log) | 81908429 clean | p2 / None | arm W2 | 603 / 8 of 611; 5 trees with a stop | opt2_d6.log, opt2_wrong_d86.log | 29f0855 | - |
| d6_OPT_s8286.jsonl | control | 80 | 3274384 | 55a40c5b | - | ~/runs/W/ (name) | 81908429 clean | p2 / None | arm W2 | 2898 / 58 of 2956; 26 trees with a stop | - | fbbc5d7 | - |
| d6_SBP2_s8186.jsonl | control | 96 | 2512946 | 0775e4c0 | equal (batch3) | ~/runs/W/ (log) | 81908429 clean | p2 / None | arm SB | none (the arm logs no node MIQP) | chain_SBP2_s8186.log | fbbc5d7 | - |
| d6_W1_s81.jsonl | control | 16 | 656031 | 64875af8 | equal (srv, w1_all) | ~/runs/W/ (log) | 81908429 clean | orig / None | arm W1 | 596 / 8 of 604; 4 trees with a stop | chain_W1_s81.log | 29f0855 | - |
| d6_W1_s8286.jsonl | control | 80 | 3288320 | 0e2b8cb1 | - | ~/runs/W/ (log) | 81908429 clean | orig / None | arm W1 | 2900 / 49 of 2949; 26 trees with a stop | chain_W1_s8286.log | fbbc5d7 | - |
| d8_OPTW0_s81.jsonl | control | 16 | 626623 | 17d0bc6a | equal (batch3, optw0_all) | ~/runs/W/ (log) | 81908429 clean | p2 / None | arm W0 | 488 / 3 of 491; 2 trees with a stop | chain_OPTW0_s81.log | 0baa0f6 | - |
| d8_OPTW0_s8286.jsonl | control | 80 | 3032959 | 056fea6c | - | ~/runs/W/ (name) | 81908429 clean | p2 / None | arm W0 | 2169 / 14 of 2183; 13 trees with a stop | - | fbbc5d7 | - |
| d8_OPT_s81.jsonl | control | 16 | 621385 | 2751b2bd | equal (opt_srv, srv) | ~/runs/W/ (log) | 81908429 clean | p2 / None | arm W2 | 493 / 7 of 500; 2 trees with a stop | chain_OPT_s81.log, opt2_wrong_d86.log | 29f0855 | - |
| d8_OPT_s8286.jsonl | control | 80 | 2994294 | eb9b03c4 | equal (b4) | ~/runs/W/ (name) | 81908429 clean | p2 / None | arm W2 | 2183 / 15 of 2198; 13 trees with a stop | - | fbbc5d7 | - |
| d8_SBP2_s8186.jsonl | control | 96 | 2476237 | acc3b02c | equal (batch3) | ~/runs/W/ (log) | 81908429 clean | p2 / None | arm SB | none (the arm logs no node MIQP) | chain_SBP2_s8186.log | fbbc5d7 | - |
| d8_W0_s81.jsonl | control | 16 | 626585 | ffc9cd13 | - | ~/runs/W/ (log) | 81908429 clean | orig / None | arm W0 | 487 / 4 of 491; 3 trees with a stop | chain_W0_s81.log | 29f0855 | - |
| d8_W0repro_s81.jsonl | control | 2 | 64665 | 0a6d5aa6 | - | ~/runs/WGS/ (log) | ea6c5b7a clean | p2 / None | arm W0 | 57 / 0 of 57; 0 trees with a stop | chain_REPRO_s81.log | 8855d4c | - |
| d8_W1_s81.jsonl | control | 16 | 622355 | b87e1421 | equal (srv, w1_all) | ~/runs/W/ (log) | 81908429 clean | orig / None | arm W1 | 491 / 8 of 499; 2 trees with a stop | chain_W1_s81.log | 29f0855 | - |
| d8_W1_s8286.jsonl | control | 80 | 3023161 | 1a2c20a2 | - | ~/runs/W/ (log) | 81908429 clean | orig / None | arm W1 | 2196 / 15 of 2211; 13 trees with a stop | chain_W1_s8286.log | fbbc5d7 | - |
| d8_W2_s81.jsonl | control | 14 | 512975 | 76634829 | - | ~/runs/W/ (log) | 81908429 clean | orig / None | arm W2 | 399 / 0 of 399; 0 trees with a stop | chain_W2_s81.log | 29f0855 | 14 of 16 planned (log) |
| d8_W2repro_s81.jsonl | control | 2 | 64696 | 7c23027b | - | ~/runs/WGS/ (log) | ea6c5b7a clean | p2 / None | arm W2 | 57 / 0 of 57; 0 trees with a stop | chain_REPRO_s81.log | 8855d4c | - |
| end_OPTW0_s81.json | control; A valid; M superseded by D20 (old-world M probing days) | 16 (A 8, M 8) | 264958 | 16238aaa | equal (batch3, optw0_all) | ~/runs/W/ (log) | not in rows; logs naming it: 81908429 | p2 / n/r | loop W0 (node_gamma 0.0, node_price_from 0, K 9) | - | chain_OPTW0_s81.log | dac9bc7 | - |
| end_OPT_s81.json | control; A valid; M superseded by D20 (old-world M probing days) | 16 (A 8, M 8) | 254248 | 5526c41f | equal (opt_srv) | ~/runs/W/ (log) | not in rows | p2 / n/r | loop W2 (node_gamma 0.5, node_price_from 3, K 9) | - | opt2_end.log | 067e51d | - |
| end_W1_s81.json | control; A valid; M superseded by D20 (old-world M probing days) | 16 (A 8, M 8) | 261619 | 4d31b117 | equal (w1_all) | ~/runs/W/ (log and md5 record) | not in rows; logs naming it: 81908429 | orig / n/r | loop W1 (node_gamma 0.5, node_price_from 0, K 9) | - | chain_W1_s81.log | 067e51d | - |
| starts_OPTW0_s81.jsonl | control | 16 | 337458 | 629e8014 | equal (optw0_a, optw0_all) | ~/runs/W/ (log) | 81908429 clean | start p2 / 120 | refit W0; switches S1 | start: 765 / 22 of 787 | chain_OPTW0_s81.log | dac9bc7 | - |
| starts_OPT_s81.jsonl | control | 16 | 325240 | 326cba0f | equal (opt_srv) | ~/runs/W/ (log) | 81908429 clean | start p2 / 120 | refit W2; switches S1 | start: 718 / 31 of 749 | opt2_starts.log, opt2_x5.log | 067e51d | - |
| starts_W1_s81.jsonl | control | 16 | 328496 | 5e933cd0 | equal (w1_all, w1_srv) | ~/runs/W/ (log) | 81908429 clean | start orig / None | refit W1; switches S1 | start: 726 / 25 of 751 | chain_W1_s81.log | 067e51d | - |
| x5_OPTW0_s81.jsonl | control; A valid; M superseded by D20 (old-world M probing days) | 16 (A 8, M 8) | 1083630 | 8401a6f6 | equal (optw0_a, optw0_all) | ~/runs/W/ (log) | 81908429 clean | days p2 / 120; start p2 / 120 | start W0 -> refit VAL0; switches S1 | start: 765 / 22 of 787; day ends: 550 / 7 of 557 | chain_OPTW0_s81.log | dac9bc7 | - |
| x5_OPT_s81.jsonl | control; A valid; M superseded by D20 (old-world M probing days) | 16 (A 8, M 8) | 1137075 | 606e8286 | equal (opt_srv) | ~/runs/W/ (log) | 81908429 clean | days p2 / 120; start p2 / 120 | start W2 -> refit VAL0; switches S1 | start: 718 / 31 of 749; day ends: 571 / 5 of 576 | opt2_end.log, opt2_participants.log, opt2_switch.log (+2) | 067e51d | - |
| x5_W1_s81.jsonl | control; A valid; M superseded by D20 (old-world M probing days) | 16 (A 8, M 8) | 1097921 | 95d08bee | equal (w1_all, w1_srv) | ~/runs/W/ (log and md5 record) | 81908429 clean | days orig / None; start orig / None | start W1 -> refit VAL0; switches S1 | start: 726 / 25 of 751; day ends: 538 / 10 of 548 | chain_W1_s81.log | 067e51d | - |
| chain_OPTW0_s81.log | control; its x5 / end M lines superseded by D20 (old-world M probing days) | - | 16487 | aa4164aa | equal (optw0_all) | ~/runs/W/ (its paths) | log: 81908429 | - | - | - | last: exit 0 2026-12-17T22:55:03Z | 0baa0f6 | - |
| chain_OPT_s81.log | control | - | 2137 | 7a8c6e7d | equal (opt_srv) | ~/runs/W/ (its paths) | log: 81908429 | - | - | - | last: main_edp_dev_M2p_1_n74_s81: evidence [34.8, 35.1]; W2 [False, False] F1 0.926 extra 1 certified [False, False]... | 067e51d | last line is not 'exit 0' |
| chain_REPRO_s81.log | control | - | 1190 | 907d219c | - | ~/runs/WGS/ (its paths) | log: ea6c5b7a | - | - | - | last: exit 0 2026-12-18T04:26:08Z | 8855d4c | - |
| chain_SBP2_s8186.log | control | - | 17083 | 1b3ef7c3 | equal (batch3) | ~/runs/W/ (its paths) | log: 81908429 | - | - | - | last: exit 0 2026-12-17T21:30:48Z | fbbc5d7 | - |
| chain_W0_s81.log | control | - | 2455 | 67607d5e | - | ~/runs/W/ (its paths) | log: 81908429 | - | - | - | last: 16 feeders to run (0 done, limits mid) -> /home/ubuntu/runs/W/d6_W0_s81.jsonl | 29f0855 | last line is not 'exit 0' |
| chain_W1_s81.log | control; its x5 / end M lines superseded by D20 (old-world M probing days) | - | 15243 | 1b42df58 | equal (w1_all) | ~/runs/W/ (its paths) | log: 81908429 | - | - | - | last: exit 0 2026-12-17T19:39:24Z | 067e51d | - |
| chain_W1_s8286.log | control | - | 18452 | 3482ac14 | - | ~/runs/W/ (its paths) | log: 81908429 | - | - | - | last: exit 0 2026-12-18T02:09:32Z | 629bcb2 | - |
| chain_W2_s81.log | control | - | 1853 | 1e9814db | - | ~/runs/W/ (its paths) | log: 81908429 | - | - | - | last: main_edp_dev_M2p_0_n74_s81: evidence [53.6, 34.5]; W2 [True, True] F1 1.000 extra 0 certified [False, False]; ... | 29f0855 | last line is not 'exit 0' |
| opt2_d6.log | control | - | 2039 | 6d9e76d0 | equal (opt_srv) | ~/runs/W/ (its paths) | - | - | - | - | last: exit 0 | 3962a7b | - |
| opt2_end.log | control; its x5 / end M lines superseded by D20 (old-world M probing days) | - | 5701 | 99e46df1 | equal (opt_srv) | ~/runs/W/ (its paths) | - | - | - | - | last: exit 0 | 067e51d | - |
| opt2_participants.log | control; its x5 / end M lines superseded by D20 (old-world M probing days) | - | 695 | 23393880 | equal (opt_srv) | ~/runs/W/ (its paths) | - | - | - | - | last: exit 0 | 067e51d | - |
| opt2_starts.log | control | - | 1773 | 6af63d9c | equal (opt_srv) | ~/runs/W/ (its paths) | - | - | - | - | last: exit 0 | 067e51d | - |
| opt2_switch.log | control; its x5 / end M lines superseded by D20 (old-world M probing days) | - | 751 | a07da7d3 | equal (opt_srv) | ~/runs/W/ (its paths) | - | - | - | - | last: exit 0 | 067e51d | - |
| opt2_wrong_d86.log | control | - | 837 | 1c503ad8 | equal (opt_srv, srv) | ~/runs/W/ (its paths) | - | - | - | - | last: exit 0 | 29f0855 | - |
| opt2_wrong_x5.log | control; its x5 / end M lines superseded by D20 (old-world M probing days) | - | 548 | 066b1f36 | equal (opt_srv) | ~/runs/W/ (its paths) | - | - | - | - | last: exit 0 | 067e51d | - |
| opt2_x5.log | control; its x5 / end M lines superseded by D20 (old-world M probing days) | - | 1850 | 2de821fc | equal (opt_srv) | ~/runs/W/ (its paths) | - | - | - | - | last: exit 0 | 067e51d | - |
| phaseOPT.log | control | - | 94 | a57b0430 | equal (opt_srv) | ~/runs/W/ (name) | log: 81908429 | - | - | - | last: PREFLIGHT PASSED 2026-12-17T14:13:41Z commit 81908429: 14 passed in 10.12s | 3962a7b | - |
| phaseOPT2.log | control | - | 1072 | 9e0e630e | equal (opt_srv) | ~/runs/W/ (name) | log: 81908429 | - | - | - | last: 2026-12-17T17:46:18Z phaseOPT2: all done (critical exit 0, side exit 0) | 067e51d | - |
| phaseOPT86D.log | control | - | 246 | b6537b39 | - | ~/runs/W/ (name) | log: 81908429 | - | - | - | last: all chains ended 2026-12-18T02:09:32Z: W1 exit 0 | 629bcb2 | - |
| phaseOPTW0.log | control | - | 93 | 3d0ece21 | equal (optw0_all) | ~/runs/W/ (name) | log: 81908429 | - | - | - | last: PREFLIGHT PASSED 2026-12-17T17:04:40Z commit 81908429: 14 passed in 6.66s | 0baa0f6 | - |
| phaseW_pilot.log | control | - | 172 | cf66f769 | equal (w1_all) | ~/runs/W/ (name) | log: 81908429 | - | - | - | last: all chains ended 2026-12-17T19:39:24Z: exit 0 2026-12-17T19:39:24Z | 3962a7b | - |
| pytest_OPTW0_s81.log | control | - | 99 | beb086ad | equal (optw0_all) | ~/runs/W/ (name) | - | - | - | - | last: 14 passed in 6.66s | 0baa0f6 | - |
| pytest_OPT_s81.log | control | - | 100 | ca29f815 | equal (opt_srv) | ~/runs/W/ (name) | - | - | - | - | last: 14 passed in 10.12s | 3962a7b | - |
| pytest_opt86d.log | control | - | 99 | deb55071 | - | ~/runs/W/ (name) | - | - | - | - | last: 14 passed in 7.41s | 629bcb2 | - |
| d5_OPT_mech_s81.jsonl | historical | 4 | 154552 | 819cd593 | - | unknown (PC re-run) | 6d251378 clean | p2 / None | arm W2 | 162 / 4 of 166; 3 trees with a stop | - | 067e51d | PC re-run of OPT's 5-day search for its gain log (OPT_REPORT_s81.md, 5 + 0 mechanism); not a server row; CRLF line ends |

## Columns

- **file**: the name in phaseW/; rows are `.jsonl` / `.json`, logs `.log`.
- **kind**: *current reference* = WG / WS (and their run's preflight); *control* = OPT, OPT-W0, W0, W1, W2, SB-P2 (and the REPRO rows, W2 / W0 re-run at ea6c5b7); *historical* = anything else. x5_* / end_* files: the A layouts' probing days stay valid; the M layouts' probing days ran in the old M-set battery world, superseded by D20. A log that names an x5 / end file carries the same mark for its M lines.
- **rows**: non-empty lines of a .jsonl; top-level keys of a .json; x5 / end also by half (A = A1, A2s2, A2p, N0; M = M0, M1, M2s, M2p). Logs: -.
- **bytes**, **md5**: of the file as it is in phaseW/ (first 8 hex of the md5).
- **md5 record**: the md5 records kept outside the repo (`md5sum` output saved at copy time; named here by file name only, without .md5, as one holds absolute server paths): *equal (records)*, or *DIFFERS* with the recorded md5; - = not in any record.
- **server run dir**: where the file was written on the server, relative to the home directory. *(log)* = a log in phaseW/ (or *(md5 record)*) names it under that directory; *(its paths)* = a log whose own paths all lie there; *(name)* = from the arm token in the name (WG, WS, REPRO, wgs: ~/runs/WGS/; OPT, OPT-W0, W0-W2, SB-P2: ~/runs/W/, as the server board's launch entries place them); unknown otherwise.
- **code commit (dirty)**: the distinct `code` commits recorded in the rows (`row.code` in x + 0 rows; `splits.<k>.switches.code` and `start_switches.code` in starts / x5 rows), first 8 hex, with the dirty flag. end_*.json rows record none (*not in rows*, then the commits named by the logs that name the file). Logs: the commits they name.
- **penalty kind / eta_hours**: `row.penalty` (x + 0), `splits.<k>.penalty` (*days*, x5 refit) and `splits.<k>.start.penalty` (*start*); eta_hours None = eta from all passive hours; n/r = not recorded.
- **arms (switch set)**: `row.arms` keys (x + 0), refit_arm (starts), start_arm -> refit_arm (x5), loop_arm with its loop_rule (end); switch set ids as listed below.
- **node MIQPs proved / stopped**: Gurobi status 2 (proved within MIPGap) / 9 (stopped by its time limit) of all node MIQPs. x + 0 rows: each arm's `node_solves` (as arm_compare's "Solver:" table counts them), with the number of trees that hold a stopped one. starts / x5 rows: the `solve_log` entries of kind node in the start and in each day's end step. end rows hold no node MIQP log (-).
- **logs naming it, or last line**: for rows, the phaseW logs that name the file under a server path (up to three); for logs, the last non-empty line.
- **notes commit**: the notes-branch commit that added the file (`git log --diff-filter=A`); *not committed when written* for files given on the command line that were not yet committed (re-run after committing them).
- **note**: rows short of the count their chain log planned, CRLF files, non-'exit 0' chain ends, files changed after they were added, and the sources of the hand-set entries.

## Switch sets (starts and x5 rows)

- **S1**: `{"a_r": "one", "attach": true, "budget (row)": {"cap_day": 30000.0, "cap_hour": 2000.0, "homes": 12.0, "value": 20000.0}, "devices": 0, "end_climb": true, "half_gap": true, "kappa": "usefulness", "kappa_half": true, "lead_margin": 4.6, "new_lines": true, "order_gap": 0.01, "order_seconds": 20.0, "p_s": 2, "passive_hours": 168, "phi": true, "pi": "decided", "rb_max": 0.1, "refit": {"end_prune": false, "first_seconds": 900.0, "first_votes": 3, "labels": false, "loop_prune": false, "node_seconds": 240.0, "node_swap": true, "prev_margin": false, "prev_prune": false, "prev_root_swap": false, "root_swap": false, "rounds": 8, "select": true, "select_loop": true, "until_stable": true}, "root": 2.0, "stakes": true, "steady": true, "weights": "accuracy", "world": {"battery": [3.0, 6.0, 0.5], "battery_share": 0.25, "defer": 0.25, "export_auth": 1.0, "kind": "menus", "load": [2.0, 2.0], "prices": [1.2, 4.0], "rebound": 0.5, "share": 0.4, "sizes": 4}}`

## Driver scripts

| script | md5 | bytes | lines | board md5 (server copy) | notes commit |
| --- | --- | ---: | ---: | --- | --- |
| phaseOPT.sh | c02f7712 | 6662 | 102 | c02f7712 (equal) | 628e502 |
| phaseOPT2.sh | f9e8d1f4 | 6321 | 110 | f9e8d1f4 (equal) | 9ea84af |
| phaseOPT86.sh | e9be578e | 10898 | 170 | e9be578e (equal) | fd2844a |
| phaseOPT86D.sh | 2655495a | 8371 | 141 | 2655495a (equal) | 21d00b2 |
| phaseOPTW0.sh | 78716e59 | 6830 | 104 | 78716e59 (equal) | ad5ae16 |
| phaseW.sh | 39f9df33 | 7743 | 122 | 39f9df33 (equal) | cfb2790 |
| phaseWGS.sh | 29ae7e2e | 10882 | 159 | 29ae7e2e (equal) | bc25ae0 |

## md5 records

Read: b4.md5, batch3.md5, opt_srv.md5, optw0_a.md5, optw0_all.md5, srv.md5, w1_all.md5, w1_srv.md5.
Files named in a record but not in this manifest: none. Files whose recorded md5 differs from the file: none.

## Local-path check

Files containing a local Windows path: none.
