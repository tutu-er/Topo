# Where every number in the paper comes from

For `procedure.tex` v37 (2027-01-01). All results are **development evidence**: seeds 81-86, method not frozen, no
independent confirmation, seeds 93-94 untouched.

## 0. Version 37 (2027-01-01): probing days with the adopted limits

The user adopted simpler probing limits on 2026-12-28: an order's total power is at most 0.2 kW per customer (rounded to whole kW, at least 1), there is no customer limit and no budget, and
`kappa_R <= 1` has no lower bound. Code: commit `d10a7409`. All probing results on synthetic layouts were run again. The collected records are in a new folder (`PAPER_v37` of the local run archive); the
records of v36 stay in `PAPER`.

| Results | Source now | Source until v36 |
|---|---|---|
| PROP 5 + 1 | `PIPE/CLN81`, `CLN8286` | `P13/*/plan.jsonl`, `prop_end.json` (now point "5+1 earlier limits") |
| RAND-H, RAND-F, EXC | `PIPE/BMK81`, `BMK8286` | `P13/*/jobs` |
| Value of evidence, sets A and M | `PIPE/PSN81`, `PSN8286` | `PSI81`, `PSI8286`, set M only |
| Every method on every rule's data | `PIPE/TRN81`, `TRN8286` (`read_TRN.json`, written by `cleanup/ab_read.py trn`); the day without orders still from `TRA*` | `TRA81`, `TRA8286` |
| Other layouts, PROP 5 + 1 | `PIPE/LYN81`, `LYN8286` | `LAY81`, `LAY8286b` (now "5+1 other, earlier limits") |

Unchanged: every passive result, all baselines on passive data, NOORD, the ablations (E2), robustness, the unmetered load. **Still with the earlier limits, and labelled so in the text:** the probing days
on the real feeders and the two studies of the order MIQP (Appendix D). Statements below about P1.2R, P1.2M and P1.3 days describe the records of v36.

`collect.adopted_day` stops if a day has a budget, a customer limit, another value of evidence or an order above the limit. The numbers that the text quotes beside the tables are printed by
`scripts/quoted.py`. The written rule of the value-of-evidence study was ambiguous (a difference within 0.5 points is "insensitive", an interval without zero is "sensitive"; `psi/4` meets both); the text says so.

Certificates: in the tree of PROP, M2s, draw 1, seed 81, a false line lies inside a true lateral, which then holds two lines. The run did not test this line. It is none of the 120 cabinet lines and cannot be a false
certificate; the caption of the certificate table names it, and `make_tables.py` allows exactly this case.

## 1. Reference code

- **PROP** is code arm `WGT` of `topology_study/ptid` at commit **`fbe496d`** (branch `exp/p1m_noord_reuse_20261220`).
  This is the reference for the method sections, the P1.2M M days and all 768 P1.3 baseline days.
- **`47288963`** (branch `exp/review_fixes_20261222`) is `fbe496d` plus one commit. That commit only adds logging and
  refusals: the probing day logs its certificate solves and the hourly solve counts, `day_replay` refuses a plan made
  under another resource-model version, and `leader_fixed` says when it drops repeated rows. It makes the same solves,
  orders and trees (746 tests; the 12-meter check day is identical). No result in the paper was produced by it.
- Older commits below produced rows that are used because the arm and its settings are the same, or because equality was
  checked row by row (section 3).

## 2. Applicability of the results to PROP

| Class | Results | Reason |
|---|---|---|
| **Directly applicable** | PROP at 8 + 0 and 6 + 0 and its three ablations (E2P); PROP at 5 + 0 (the starts of the probing days); PROP's M days (P1.2M); RAND-H, RAND-F, EXC (P1.3) | arm WGT, or a baseline on PROP's own start trees and plans, current resource model |
| **Reusable, equivalence documented** | PROP's A days (P1.2R); NOORD, A and M (P1.2R); SB, the nine builders, RNJ and RG with tuned tolerances, Park et al., Flynn et al. (P1.1) | see section 3 |
| **Documented difference** | The panel of other layouts (48 cases at 8 + 0) | PROP itself since 2026-12-23 (`ROB/rows.jsonl`); the earlier rows of arm WG (240 s limits instead of 3600 s) are still collected but no longer reported |
| **Historical only** | Noise, cable, short-record and unmetered-load studies (E5, E6, E10), the real-feeder case (E15), phases N to S, all X240 tables and the whole of the former Section IV | earlier arms (X240 to VAL0); several rows before the resource and offer corrections; not quoted as evidence for PROP |
| **Needs a new run** | EDP feeders with their own loads (P1.4); transfer matrix (P1.5); value-of-evidence sensitivity; probing days with better orders | see `MISSING_EXPERIMENTS.md` |
| **Pending** | Independent confirmation on seeds 93-94 | not authorised |

## 3. Equivalence checks behind the reused rows

- **Baselines against PROP's data (P1.1).** For every case and record length the row's data are PROP's: 192 SB rows have
  the same N and eta; 192 builder rows have the same nine trees; 144 Park and 288 Flynn rows have the same data md5.
  `scripts/collect.py` stops if one differs.
- **PROP's x + 0 rows.** `ptid/method`, `node_probe2.py` and `node_study.py` are byte-identical at `a1672e9` and `fbe496d`
  (`git diff`); `a6f837c` differs in none of them.
- **PROP's A days (P1.2R).** Produced before the battery (version 2) and power-cap (version 2) corrections, which concern
  microgrids: the homes' offers are byte-identical under both, and the deterministic day of A1 seed 81 is identical at
  `a6f837c` and `90e65e0`. P1.3's check G2 compared draws, gains, relative errors, exogenous series and initial states of
  all 96 days with the baselines' days.
- **NOORD (P1.2R).** A day without orders cannot depend on the offer model. The M rows were made under battery 1 / cap 1
  and were verified equal under battery 2 / cap 2 before reuse (the named exception `--v1-noord-reuse` in the preflight).
- **M days before P1.2M** (battery 1, cap 1) are historical and are not used.
- **SB at 8 + 0 and 6 + 0** comes from code `8190842`, at 5 + 0 from `9bdb0ab`; arm `SB` has the same settings in both.

## 4. Final outcomes only

Every 5 + 1 result is the **DUAL** day end (`end.json`: the better of the passes from the first tree and from the last
leader). The tree logged at hour 24 is used only where the text says "final hourly leader".

## 5. Certificate counts

`certified` in the records counts certified **true** cabinet lines only (`node_probe2.outcome`); certified **false** lines
are `full_wrong` (`leader_fixed.full_check`, `diagnostics/wrong_cert_check.py`). The older field `wrong` looks only at
lines holding more than half the meters and is not used. Reported for every method:

- identification recall = true cabinet lines found / 120 (times the repetitions);
- certification coverage = certified true lines / the same denominator;
- false-certificate proportion = `full_wrong` / (`certified` + `full_wrong`).

On every day-end tree the found true and the false cabinet lines are exactly the tree's cabinet lines, so the categories
are exhaustive and exclusive (asserted in `scripts/collect.py`). For PROP at 6 + 0 and 8 + 0 the stored rows held only the
restricted count; `scripts/passive_full_check.py` re-certified every false cabinet line of the stored trees offline (the
rebuilt model's eta, beta and N equal the row's; nothing was searched again).

The five-day start trees (corrected 2026-12-28): their rows hold only the restricted count too. The full check of a start is in `wrong.log` of the probing days
that begin from it. Main cases: 0 of 19 (all false lines checked). Real feeders: 0 of 6 (14 of 14 starts checked). Other layouts: **2 of 38**, both on A2p2, draw 1,
seed 85; the paper said 0 until v34. `remaining/readout.py` now reads this check, and `make_tables.py` refuses the table of the other layouts if a count is missing.

One definition (2026-12-28, v36): `../experiments/node_miqp/certificates/certificates.py` counts correct and wrong certificates for every experiment, for the junction lines of the found
tree only. On the real feeders with probing days this takes one correct certificate away at 7 + 0, 5 + 2 and 5 + 3 (true lines that hold fewer than two lines of the found tree); every other
count of the paper stays. A tree with a false junction line and no full check is "not verified" and stops the tables that would print it. Audit: `../experiments/node_miqp/certificates/AUDIT.md`.

## 6. Tables and figures

| Item | File | Script | Sources |
|---|---|---|---|
| Fig. 1 workflow | `figures/fig1_workflow.pdf` | `make_figures.py workflow` | diagram |
| Fig. 2 feeder | `figures/fig2_feeder.pdf` | `make_figures.py feeder` | `cases.json` (case M2p, seed 81, draw 0) |
| Fig. 3 refinement | `figures/fig3_refinement.pdf` | `make_figures.py refinement` | illustration, invented gains, labelled so |
| Fig. 4 passive accuracy | `figures/fig4_passive.pdf` | `make_figures.py passive` | E2P, starts, P1.1 |
| Fig. 5 passive against active | `figures/fig5_active.pdf` | `make_figures.py active` | starts, E2P, NOORD, PROP |
| Fig. 6 matched spend | `figures/fig6_matched.pdf` | `make_figures.py matched` | CLN, BMK |
| Fig. 7, Fig. 9 probing days | `figures/fig7_day.pdf`, `figA1_day_contrast.pdf` | `make_figures.py day` | the hourly logs of CLN81, CLN8286; selection rule in `chosen_days` |
| Fig. 8 energy and accuracy | `figures/fig8_tradeoff.pdf` | `make_figures.py tradeoff` | CLN, BMK |
| Real feeders | `figures/fig9_feeders.pdf` | `make_figures.py feeders` | `RF_repaired/` (records and causes) |
| Transfer | `figures/fig10_transfer.pdf` | `make_figures.py transfer` | TRN81, TRN8286; TRA81, TRA8286 (no orders) |
| Value of evidence | `figures/fig11_value.pdf` | `make_figures.py value` | PSN81, PSN8286, CLN, BMK |
| Voltage noise | `figures/fig12_noise.pdf` | `make_figures.py noise` | ROB, NOI81b, NOI8286 |
| Probing days on the real feeders | `figures/fig14_feeder_days.pdf` | `make_figures.py feeder_days` | EDP1-3, EDM1-2, `RF_repaired/` |
| Two reconstructions | `figures/fig13_examples.pdf` | `examples.py`, then `make_figures.py examples` | stored trees of the case of `chosen_days` (SB 6 + 0, starts, PROP) and of the case of `chosen_feeder` (EDP2); the kept meters equal the records' |
| Benchmark | `tables/benchmark.tex` | `make_tables.py` | `cases.json` (the generator at `fbe496d`) |
| Passive comparison | `tables/passive.tex` | `make_tables.py` | E2P, starts, P1.1 |
| Ablations | `tables/ablation.tex` | `make_tables.py` | E2P |
| Passive against active | `tables/active.tex` | `make_tables.py` | starts, E2P, NOORD, PROP |
| Matched spend; its sensitivity | `tables/matched.tex`, `sensitivity.tex` | `make_tables.py` | CLN, BMK |
| Economics | `tables/economics.tex` | `make_tables.py` | CLN, BMK |
| Real feeders, passive; with one probing day | `tables/feeders.tex`, `feeder_days.tex` | `make_tables.py` | `RF_repaired/`; EDP1, EDP2, EDP3 |
| Robustness; other layouts; unmetered load | `tables/robustness.tex`, `layouts.tex`, `load.tex` | `make_tables.py` | ROB, NOI81b, NOI8286; LYN81, LYN8286, LAY81, LAY8286b; UNM81 |
| Transfer; value of evidence | `tables/transfer.tex`, `value.tex` | `make_tables.py` | TRN81, TRN8286, TRA (no orders); PSN81, PSN8286 |
| Certificates and solver | `tables/certificates.tex` | `make_tables.py` | all of the above and `passive_full.json` |
| Stopped orders (Appendix D, text of E5 "Solver"); two formulations at 20 s | `tables/order_quality.tex`, `order_solver.tex` | `order_solver.py`, with `diagnostics/order_quality.py` and `order_formulations.py` | `OQ/hours.jsonl` (2235 rows, md5 `08df7bef`), `OQb/hours.jsonl` (24 rows, `88e3c6b0`), the two `plan.jsonl`; `OFM/rows.jsonl` (2751 rows, `a61f9fd4`), `OFM/recheck.jsonl` (2259, `31d9f94a`), `OFMh/rows.jsonl` (2751, `4a1270db`); `P1/READ_ORDER_QUALITY.md`, `P1/READ_FORMULATION_COMPARISON.md` |

Rebuild (the records are local, not in the repository):

```
bash: PTID_PENALTY=p2 PYTHONPATH=<topology_study at fbe496d>:<paper/scripts>
python -B collect.py passive RUNS OUT;  python -B collect.py probing RUNS OUT;  python -B collect.py join RUNS OUT
(the same for the other parts named in collect.py, before join)
python -B cases.py OUT;  python -B examples.py OUT RUNS;  python -B make_tables.py OUT tables;  python -B make_figures.py OUT RUNS figures
```

`collect.py` recomputes every accuracy measure from the stored trees with one function; it copies no number from a report.
`check_theorem.py` checks Theorem 1 numerically.

## 7. Source files

<!-- sources -->
| File (under the local run archive) | What | Records | md5 | Code | Resource model |
|---|---|---|---|---|---|
| `PAPER/passive_full.json` | full false-certificate check, PROP 8 + 0 and 6 + 0 | 2 | `1d9fec6b` | fbe496d | no orders |
| `E2P/d8_E2P_s8186.jsonl` | PROP and ablations 8 + 0 | 96 | `3bd92a65` | a1672e9 | no orders |
| `E2P/d6_E2P_s8186.jsonl` | PROP and ablations 6 + 0 | 96 | `253eccc8` | a1672e9 | no orders |
| `WGT_full/parts/starts_WGT_s8182.jsonl` | PROP 5 + 0 | 32 | `453c36f7` | a6f837c | no orders |
| `WGT_full/parts/starts_WGT_s8384.jsonl` | PROP 5 + 0 | 32 | `25559170` | a6f837c | no orders |
| `WGT_full/parts/starts_WGT_s8586.jsonl` | PROP 5 + 0 | 32 | `0b036932` | a6f837c | no orders |
| `P1_apply/ref/d8_SBP2_s8186.jsonl` | SB 8 + 0 | 96 | `acc3b02c` | 8190842 | no orders |
| `P1_apply/bt_apply_d8.jsonl` | tree builders 8 + 0 | 96 | `dfa369ae` | 903f182 | no orders |
| `P1_apply/ref/d6_SBP2_s8186.jsonl` | SB 6 + 0 | 96 | `0775e4c0` | 8190842 | no orders |
| `P1_apply/bt_apply_d6.jsonl` | tree builders 6 + 0 | 96 | `ef8a404d` | 903f182 | no orders |
| `P1_apply/ref/d5_SBP2_s8186.jsonl` | SB 5 + 0 | 96 | `b29a1bf5` | 9bdb0ab | no orders |
| `P1_apply/bt_apply_d5.jsonl` | tree builders 5 + 0 | 96 | `a6bfc5b0` | 903f182 | no orders |
| `P1_apply/ref/park_s8486.jsonl` | Park et al. 84-86 | 144 | `e3673944` | 9bdb0ab | no orders |
| `P1_apply/ref/d8_WG_regime_s8186.jsonl` | other layouts, WG-240s | 48 | `4a27d871` | 9bdb0ab | no orders |
| `P1_apply/ref/d8_SBP2_regime_s8186.jsonl` | other layouts, SB | 48 | `4ea4c078` | 9bdb0ab | no orders |
| `P1_apply/bt_apply_regime_d8.jsonl` | other layouts, builders | 48 | `707c5abb` | 903f182 | no orders |
| `P1_closedR/x5_WGTnoord_s8186.jsonl` | NOORD 5 + 1, days | 96 | `f4f27988` | a6f837c | no orders |
| `P1_closedR/end_WGTnoord_s8186.json` | NOORD 5 + 1, DUAL ends | 96 | `f26cda66` | a6f837c | no orders (M: battery 1, cap 1; equivalence to 2/2 verified) |
| `PIPE/CLN81/SHA256SUMS` | PROP 5 + 1, days and DUAL ends, digests of the group's files | 16 | `a5b4c468` | d10a7409 | M: battery 2; adopted limits (cap 3) |
| `PIPE/BMK81/SHA256SUMS` | RAND-H, RAND-F, EXC 5 + 1, days and DUAL ends, digests of the group's files | 128 | `1e6b59bc` | d10a7409 | M: battery 2; adopted limits (cap 3) |
| `PIPE/CLN8286/SHA256SUMS` | PROP 5 + 1, days and DUAL ends, digests of the group's files | 80 | `628e3fbe` | d10a7409 | M: battery 2; adopted limits (cap 3) |
| `PIPE/BMK8286/SHA256SUMS` | RAND-H, RAND-F, EXC 5 + 1, days and DUAL ends, digests of the group's files | 640 | `373cd0f1` | d10a7409 | M: battery 2; adopted limits (cap 3) |
| `P13/P13S81/prop_end.json` | PROP 5 + 1, earlier limits, DUAL ends | 16 | `8c817cb8` | a6f837c (A) / 90e65e0, fbe496d (M) | M: battery 2, cap 2; earlier limits |
| `P13/P13S81/plan.jsonl` | PROP 5 + 1, earlier limits, days | 16 | `e8a3af8c` | see the days | M: battery 2, cap 2; earlier limits |
| `P13/P13S82to86/prop_end.json` | PROP 5 + 1, earlier limits, DUAL ends | 80 | `6ad2013a` | a6f837c (A) / 90e65e0, fbe496d (M) | M: battery 2, cap 2; earlier limits |
| `P13/P13S82to86/plan.jsonl` | PROP 5 + 1, earlier limits, days | 80 | `652ad3f6` | see the days | M: battery 2, cap 2; earlier limits |
| `ROB/rows.jsonl` | robustness 8 + 0, PROP and SB | 724 | `7b68bc50` | fbe496d | no orders |
| `RF_repaired/rows.jsonl` | real feeders, PROP and SB with the builders; 18 rows repeated with the repaired R-hat | 98 | `79512544` | fbe496d | no orders |
| `RF_repaired/tuned.jsonl` | real feeders, RNJ and RG with the paper's tolerances | 48 | `3a285e51` | fbe496d | no orders |
| `RF_repaired/why.jsonl` | real feeders, what makes PROP's wrong trees fit | 37 | `0875090e` | fbe496d | no orders |
| `PIPE/EDP1/SHA256SUMS` | real feeders, 5 + 0, 6 + 0 and 5 + 1, digests of the group's files | 5 | `9f1adb03` | fbe496d | M: battery 2, cap 2 |
| `PIPE/EDP2/SHA256SUMS` | real feeders, 5 + 0, 6 + 0 and 5 + 1, digests of the group's files | 45 | `15f25bf1` | fbe496d | M: battery 2, cap 2 |
| `PIPE/EDP3/SHA256SUMS` | real feeders, 5 + 0, 6 + 0 and 5 + 1, digests of the group's files | 20 | `321d008c` | fbe496d | M: battery 2, cap 2 |
| `PIPE/EDM1/SHA256SUMS` | real feeders, 7 + 0, 5 + 2 and 5 + 3, digests of the group's files | 32 | `58039d77` | fbe496d | M: battery 2, cap 2 |
| `PIPE/EDM2/SHA256SUMS` | real feeders, 7 + 0, 5 + 2 and 5 + 3, digests of the group's files | 52 | `e2aee811` | fbe496d | M: battery 2, cap 2 |
| `PIPE/TRA81/SHA256SUMS` | every method on the data of the day without orders, digests of the group's files | 160 | `141df1ca` | fbe496d | no orders |
| `PIPE/TRA8286/SHA256SUMS` | every method on the data of the day without orders, digests of the group's files | 800 | `4a0f5e8b` | fbe496d | no orders |
| `PIPE/TRN81/SHA256SUMS` | every method on every rule's data, digests of the group's files | 144 | `1254b5c3` | d10a7409 | M: battery 2; adopted limits (cap 3) |
| `PIPE/TRN8286/SHA256SUMS` | every method on every rule's data, digests of the group's files | 720 | `c4be711f` | d10a7409 | M: battery 2; adopted limits (cap 3) |
| `PIPE/PSN81/SHA256SUMS` | PROP 5 + 1 at two other values of evidence, digests of the group's files | 32 | `e8a53ac0` | d10a7409 | M: battery 2; adopted limits (cap 3) |
| `PIPE/PSN8286/SHA256SUMS` | PROP 5 + 1 at two other values of evidence, digests of the group's files | 160 | `140f9cae` | d10a7409 | M: battery 2; adopted limits (cap 3) |
| `PIPE/LAY81/SHA256SUMS` | other layouts, 5 + 0, 6 + 0 and 5 + 1, digests of the group's files | 48 | `a7c797a8` | fbe496d | M: battery 2, cap 2 |
| `PIPE/LAY8286b/SHA256SUMS` | other layouts, 5 + 0, 6 + 0 and 5 + 1, digests of the group's files | 240 | `0c4378e7` | fbe496d | M: battery 2, cap 2 |
| `PIPE/LYN81/SHA256SUMS` | other layouts, PROP 5 + 1, digests of the group's files | 8 | `954de6bd` | d10a7409 | M: battery 2; adopted limits (cap 3) |
| `PIPE/LYN8286/SHA256SUMS` | other layouts, PROP 5 + 1, digests of the group's files | 40 | `2851f13f` | d10a7409 | M: battery 2; adopted limits (cap 3) |
| `PIPE/NOI81b/SHA256SUMS` | longer records under noise x1.5, digests of the group's files | 120 | `299fe350` | fbe496d | no orders |
| `PIPE/NOI8286/SHA256SUMS` | longer records under noise x1.5, digests of the group's files | 96 | `1b15ca0c` | fbe496d | no orders |
| `PIPE/ABL81/SHA256SUMS` | PROP without the vote pool, without swaps, digests of the group's files | 64 | `e4b919cb` | fbe496d | no orders |
| `PIPE/ABL8286/SHA256SUMS` | PROP without the vote pool, without swaps, digests of the group's files | 320 | `3e631ecc` | fbe496d | no orders |
| `PIPE/GRD81/SHA256SUMS` | PROP with a greedy union search, digests of the group's files | 48 | `71b677eb` | fbe496d | no orders |
| `PIPE/GRD8286/SHA256SUMS` | PROP with a greedy union search, digests of the group's files | 240 | `c2b73970` | fbe496d | no orders |
| `PIPE/UNM81/SHA256SUMS` | one unmetered load, 8 + 0, digests of the group's files | 48 | `b8b260ff` | fbe496d | no orders |
| `P1_apply/fl_apply_*.jsonl`, `fl_insample_*.jsonl` (16 files) | Flynn et al., calibrated | 288 | each in provenance.json | 903f182 | no orders |
<!-- /sources -->
