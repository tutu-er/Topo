# Final audit of the stored results, 2026-12-28

Existing results only: no search, probing day or solver run was made again, and no method, setting or selection rule was changed. Counts of all groups: [COUNTS.md](COUNTS.md).

## 1. Result

- **No topology accuracy and no experimental setting changed.**
- **The main experiments' certificate numbers stay**: 0 of 19, 0 of 35 and 1 of 61 certificates wrong after 5, 6 and 8 days; 0 of 38 without orders; 1 of 57 with PROP's orders.
- **On real feeders fewer certificates are correct than reported.** 122 of them belonged to lines that PROP would not certify. None of the real-feeder certificates is wrong.
- 215 trees of three ablation arms have no full check in the archive. Their wrong certificates are now "not verified", not zero.

## 2. One definition ([certificates.py](certificates.py))

PROP certifies the junction lines of its **found** tree: lines that hold two or more other lines of that tree. The found tree alone decides which lines these are. The truth is used only afterwards:

| count | meaning |
|---|---|
| correct | such a line, certified, and true |
| wrong | such a line, certified, and false (needs the full check of every false junction line) |
| not verified | the archive has no full check for a tree with false junction lines |

A tree without a false junction line has a verified zero. The definition is the same for correct and wrong certificates and for all experiments.

What was wrong before:

- *Correct* certificates were counted for the junction lines of the **true** tree, *wrong* ones for those of the found tree. The two sets are the same in the main experiments, not on real feeders, where a junction can hold a single other line in the found tree.
- Some readers wrote 0 wrong certificates where no check existed, or for SB, which makes no certificates.
- Some readers used the runs' own short check (false lines of more than half the customers). It is neither a part of the full count nor a bound of it. It is no longer used anywhere.

## 3. Numerical corrections

All 3917 stored trees with certificates were read again from their run files; all of them fit the definition.

| experiments | trees | correct: before -> now | wrong: before -> now | not verified |
|---|---:|---|---|---:|
| main cases: passive, probing, ablations, value of evidence, unmetered load | 2616 | 1109 -> 1109 | 10 -> 10 | 215 trees |
| more noise, weaker cables, other layouts (8 + 0) | 494 | 219 -> 219 | 1 -> 1 | 0 |
| other layouts (5 + 0, 6 + 0, 5 + 1) | 192 | 177 -> 177 | 3 -> 5 (already corrected in paper v35) | 0 |
| real feeders, all customers | 255 | 416 -> 327 | 0 -> 0 | 1 tree, replaced by its repeat and not used |
| screened feeders (SF) | 160 | 32 -> 28 | 0 -> 0 | 0 |
| X3M / X2M | 36 / 24 | 46 -> 36 / 42 -> 31 | 0 -> 0 | 0 |
| LONG, runs finished so far | 28 | 58 -> 50 | 0 -> 0 | 0 |

(The other 112 trees belong to another study and were only read.)

Reported numbers that changed:

| where | before | now |
|---|---|---|
| paper, Table "probing days on the real feeders": 7 + 0; no orders 5 + 2, 5 + 3; PROP 5 + 2, 5 + 3 | 9; 9, 10; 11, 15 | 8; 8, 9; 10, 14 |
| paper text, same place | "15 lines instead of 9" | 14 instead of 9 |
| `REPORT_RF.md`, 8 / 12 / 16 / 20 days | 10 / 9 / 16 / 18 | 9 / 8 / 14 / 16 |
| IEEE feeder in `RESULTS_RF2.md`, the same days | 30 / 31 / 39 / 43 | 20 / 22 / 28 / 28 |
| `REPORT_SF.md`: load x 3 at 8 and 20 days; with microgrids at 20 days | 12, 14; 4 | 11, 12; 3 |
| `RESULTS_X3M.md` / `RESULTS_X2M.md`, all trees | 46 / 42 | 36 / 31 |
| case study F34, PROP 5 + 1 | 3 correct, "one more line" | 2 correct, as without orders |

Unchanged: the paper's tables of the passive real feeders (9 / 11 / 13), of the main experiments, of robustness, layouts, value of evidence and load. (The transfer runs make no certificates.)

## 4. Order gap ([order_gap.py](order_gap.py))

The gap was bound / J - 1. It failed for J = 0 (no order found) and gave NaN for an infinite bound. Now: both zero (or equal up to the three stored decimals) = closed, gap 0; J = 0 with a bound above 0, or an infinite bound = no finite gap, counted apart.
In this study's stored days 59 order problems have J = 0 with a bound above 0 and 6 have an infinite bound. Five of these had put NaN into the paper's data file; no table or figure uses that field. The gaps of the two case studies are unchanged (271 / 5622% on F101, 2662 / 4946% on F34).

## 5. Wording

- **F101's hourly Leader.** The log *names* the Leader after each of 24 updates; it stores no trees. In both days it names the start tree every time, no questions were built again, and the stored final Leader is the start tree. So the claim is now "no tree with line A led after any logged update", with a table in the case study. On F34 with orders questions were built again twice; which trees led in between is not stored.
- **Solver time.** "Did not decide the result" and "more solver time would not repair it" are replaced. What the archive shows: F101's reported tree without orders does not rest on the two stopped problems, but a better-scoring tree that a longer search would find is not excluded.
- **"Not the search."** What the archive shows is that the true tree scores worse than the found one, so even a complete search would not end at the true tree. Whether it would end at a more accurate tree is not known. Changed in the paper (two places) and in seven reports.

## 6. Tests and reproduction

Everything was made again in a temporary folder, compared with the kept version, and only then installed.

| check | result |
|---|---|
| archives: 38 folders with a checksum list, 2 packed files | every checksum equal; the case-study copy holds 62 of its group's 279 files, all equal; three smoke tests (no results) have lists that do not fit their folders and were not checked |
| the paper's data: 14482 records | accuracy, lines, money, energy, solver and settings equal in every record; only certificate fields and the 5 NaN order gaps differ |
| readers against `audit.py`, which reads the archive by its own code (same definition) | 3494 of 3494 paper records with certificates equal |
| the paper's 17 tables | 16 byte for byte the same; `feeder_days.tex` differs in the 5 cells above |
| the paper's 15 data and method figures | byte for byte the same |
| screened feeders, X3M, X2M (`rebuild.py check`) | 9 of 9 checks passed; accuracies unchanged |
| case studies (`case_study/run.sh check`) | 25 of 25 checks passed; figure and `settings.json` byte for byte the same |
| passive real feeders (RF2): 360 trees | everything but certificates equal |
| tests | `test_certificates.py` 11 (one definition, missing records, checks of other lines, zero-objective cases), `test_stored.py` 8 (2 new: order problems of value 0, the Leader's log); all pass |

Commands: `python -B test_certificates.py`; `facts.py main|real|merged|screened RUNS OUT.json` (needs the case code), then `audit.py RUNS FACTS OUT.json`; `../screened_feeders/rebuild.py check`; `../screened_feeders/case_study/run.sh check`; the paper as in `paper/PROVENANCE.md`.
The archives, records and the paper's PDF (v36) are local; the repository holds code, aggregated tables, checksums and figures.

## 7. Limitations

1. *Not verified*: 215 trees of the ablation arms PROP-price, PROP-price-reselect and PROP-nodeMIQP hold 289 false junction lines that were never tested. No table reports their certificates. The 48 trees of the older arm WG-240s (other layouts, 8 + 0) have no full check either. Closing these gaps needs solver runs.
2. Three true junction lines of found trees have no answer in the archive (two in PROP-nodeMIQP, one in the other study). They are counted apart, not as "not certified".
3. "0 wrong" on real feeders rests on few chances: only 58 false junction lines, in 503 trees, were tested. It is no error rate.
4. Older studies of this folder, before PROP (phases A to W), keep their own readers and were not read again.
5. The study LONG ended on 2026-12-28 at 11:50 UTC, after this audit. Its table (`../screened_feeders/RESULTS_LONG.md`) is written with these readers: 88 correct certificates in its 48 new trees, 0 wrong, and no tree has a false junction line. The rows of LONG in section 3 and in `COUNTS.md` are those of the runs finished at the time of the audit.
6. Two gaps between a found and a better tree cannot be judged from the archive: how the Leader changed inside the days where it was rebuilt, and what longer searches would have found.
