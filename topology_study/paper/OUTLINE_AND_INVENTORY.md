# Outline of `procedure.tex` v22 and inventory of its figures and tables

Development evidence throughout: seeds 81-86, no freeze, no confirmation. Sources and md5s: `PROVENANCE.md`.

## Outline

| Section | Content | Changed from v21 |
|---|---|---|
| I Introduction | hidden cabinets, limits of existing methods, gap, four contributions, status of the evidence | new |
| II Measurement model and topology scoring | measurements; linear model; bounded fit; score and P2 price; what the data can tell apart (Theorem 1) | the unmetered load moved to Appendix B; the lambda = 1.96 prior removed |
| III Passive identification, Algorithm 1 | candidates and votes; tree MIQP; node MIQP; Re-selection and width price; swaps and polish; termination; when the true tree is kept; local certificate | results moved to V |
| IV Active probing, Algorithm 2 | questions; predicted separation; feedback; order value; offers and limits; order MIQP; leader; two-start day end; status of the statements | before the experiments, not after; bids of the homes corrected |
| V Numerical experiments | setting; E1 to E6 | entirely new; the old Section IV (v16-v19 code) removed |
| VI Conclusions and limitations | | new |
| Appendix A | proofs | Theorem 1's obsolete second proof removed |
| Appendix B | unmetered load | from the old Sections II-A and III |
| Appendix C | builders, baselines, settings | baselines added |
| Appendix D | sensitivity of the matched-spend result, contrasting day | new |

## Research questions

| | Question | Data | Answer (development) |
|---|---|---|---|
| E1 | Does Algorithm 1 find the feeder from passive data? | PROP, SB, nine builders, RNJ and RG tuned, Park, Flynn at 5, 6, 8 days | MAST 95.7 / 98.0 / 99.1%; best baseline 51.9 / 54.1 / 57.0% |
| E2 | Which steps are needed? | three ablations at 8 and 6 days; pass logs; vote counts | the search of wide nodes and the Re-selection; an exact search there adds about 1 point over a greedy one, unevenly (P4.3, 8, 6 and 5 days); the width price is not shown to matter by the sign test |
| E3 | What does probing add beyond one more day? | 5 + 0, 6 + 0, NOORD, PROP 5 + 1 | orders +1.59 points; the second start and held price ratio -0.08; mostly microgrids |
| E4 | Does targeting matter at equal spend? | PROP, RAND-H x 5, EXC, RAND-F x 2 | M +0.82 to +1.06 points; A inconclusive |
| E5 | What does a day cost, and is it feasible? | delivery and solver logs | about 550 CNY; no limit violated; stopped orders lose 1.1% (A) and 0.6% (M) in total, more than 5% in one stopped hour of seven; another 0.25% (A) and 1.3% (M) is still open; a second formulation is faster at 20 s, PROP keeps its own (Appendix D) |
| E6 | How far do the results reach? | PROP and SB with more voltage noise, other cabinet cables, and on four other layouts, 8 + 0 | holds with stronger cables and on the other layouts; 91.7% at 1.5 times and 76.4% at twice the noise; no claim for unseen networks |

## Figures

| Fig. | Purpose | Data | Script | Available |
|---|---|---|---|---|
| 1 | the two algorithms | diagram | `make_figures.py workflow` | yes |
| 2 | a test feeder with its hidden cabinets | cases.json | `feeder` | yes |
| 3 | generation, Re-selection, swap and polish | illustration | `refinement` | yes (conceptual) |
| 4 | accuracy against record length | E2P, starts, P1.1 | `passive` | yes |
| 5 | paired errors 5 + 0, 6 + 0, NOORD, PROP | starts, E2P, P1.2R, P1.2M | `active` | yes |
| 6 | PROP minus each rule, spend and energy ratios | P1.2M, P1.3 | `matched` | yes |
| 7 | one probing day, chosen by a stated rule | hourly log | `day` | yes |
| 8 | delivered energy and accuracy at equal spend | P1.2M, P1.3 | `tradeoff` | yes |
| 9 (appendix) | the contrasting day | hourly log | `day` | yes |
| `fig9` | real feeders: accuracy by days, by feeder, causes of the losses | RF_repaired | `feeders` | yes, 2026-12-24 |
| `fig10` | every method on the data of every rule | TRA | `transfer` | yes, 2026-12-24 |
| `fig11` | accuracy against spending at three values of the evidence | PSI, P1.3 | `value` | yes, 2026-12-24 |
| `fig12` | voltage noise; more days under noise | ROB, NOI | `noise` | yes, 2026-12-24 |
| `fig13` | two reconstructions: a synthetic case and a real feeder, chosen by stated rules | stored trees | `examples` | yes, 2026-12-24 |
| `fig14` | real feeders with one to three probing days: accuracy, paired differences, gain by feeder | EDP, EDM, RF_repaired | `feeder_days` | yes, 2026-12-25 |

The numbers of the later figures are those of the files; the paper numbers them by place.

## Tables

| Table | Data | Available |
|---|---|---|
| benchmark; resources and prices | cases.json; the generator at fbe496d | yes |
| passive comparison | E2P, starts, P1.1 | yes |
| ablations | E2P; votes, swaps (ABL81, ABL8286); greedy search (GRD81, GRD8286) | yes |
| passive against active | starts, E2P, P1.2R, P1.2M | yes |
| matched spend; sensitivity (appendix) | P1.2M, P1.3 | yes |
| certificates, coverage, solver, time | all, `passive_full.json` | yes |
| economics and limits of a day | P1.2M, P1.3 | yes |
| status of the statements | - | yes |
| stopped orders: found loss and open gap; two formulations at 20 s (Appendix D) | order quality check, formulation comparison (offline) | yes |
| robustness (noise, cabinet cables, other layouts; 8 + 0) | ROB | yes, 2026-12-23 |
| real feeders, passive; with one probing day | RF_repaired; EDP1-3 | yes, 2026-12-24 |
| transfer; value of evidence; other layouts with a probing day; unmetered load | TRA; PSI; LAY; UNM | yes, 2026-12-24 |
| real feeders with two and three probing days (in the table with one day) | EDM1, EDM2 | yes, 2026-12-25 |
