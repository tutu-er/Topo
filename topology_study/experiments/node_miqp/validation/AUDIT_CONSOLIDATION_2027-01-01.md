# Consolidation audit, 2027-01-01

What was asked: consolidate the code of PROP, correct what is wrong in it or around it, and show that nothing of the method changed. PROP and its settings are as adopted on 2026-12-28. No new experiment, no freeze, seeds 93 and 94 and the reserved feeders not touched, the manuscript left aside.

**Result in short.** The production code is now one package, `ptid/prop`, and the standalone is a generated copy of it. On full days with DUAL, the old code, the package and the standalone are identical, compared at full precision, and the package reproduces all 96 stored PROP days at the adopted settings. Ten issues were confirmed in the old code, checks and reports, one fault was made and corrected while merging, and eight were found in the new package before any result was made with it; none of them affected a stored result. Three spend ratios change by 0.001, and the counts of "hours at the cap" and of checked day ends change; no accuracy, line, interval or certificate number does. The last server runs arrived during the audit and passed every check; with them a gain from the orders on the four other layouts is **not shown** at the adopted settings, and the package says so now (section 3). The one question about the method's definition, the time limit of the hourly order, was decided the same day: it stays at 20 seconds (section 7, point 1).

## 1. The authoritative versions

| What | Where | Commit |
|---|---|---|
| Research code | branch `exp/prop_consolidated_20270101`, `topology_study/ptid/prop` | `e07491f5` (since `0f0bc792` only the row's record and its check changed, findings 19 and 20; the algorithms are the same files) |
| Standalone | the same commit, `topology_study/standalone`: a generated copy of `ptid/prop` | `e07491f5` |
| Experiment records, checks, reports | branch `exp/node_miqp_20261128`, `topology_study/experiments/node_miqp` | the commit that holds this file |
| The code that made the adopted results | branch `exp/probing_cleanup_20261227` | `d10a7409`: verified as the exact revision of every CLN, BMK, PSN, LYN and TRN record, and the server's checkout |

Which commit made which older group, the environment and the solver limits are in [VERSIONS.md](VERSIONS.md). Before this audit `d10a7409` and the scripts, plans and results of the cleanup studies were not on the remote; both are now.

The jobs that ran during this audit (PSN8286, LYN8286) were not touched: no file was written to their folders, and nothing was started on the server.

## 2. Findings and resolutions

Kinds: **C** code cleanup, **R** reporting, **V** validation, **I** implementation issue that could affect a result.

| # | Finding | Checked how | Kind | Effect on results | Resolution |
|---|---|---|---|---|---|
| 1 | `check_ends.py` searched each file's text for a cap version and compared it per study. A record without one, or with another wrong setting, could pass; PSN, LYN and TRN were not read at all | read the code; spoiled records on purpose | V | none: every record was right | `settings.py` holds the exact expected settings of every group; 5,610 records compared field by field; a missing, unknown or other value is refused. PSN, LYN and TRN included |
| 2 | NOORD and the microgrid-free P13 days come from older code than the rows beside them | read both versions; deterministic reruns of 2026-12-20; the readings compared | V | none | documented in VERSIONS.md with the reason why each reuse is right |
| 3 | The text said "0.2 kW a customer"; the code rounds to whole kW | code; all 864 adopted days | R | none: PROP, RAND-H, RAND-F and EXC call one function, so all had the same limit (10, 11, 14, 15 kW) case by case | wording corrected; one function `orders.cap_kw` in `ptid/prop`; each day's own logged cap is checked |
| 4 | "Hours at the cap" had two definitions (99.9% of the cap; within 1 W) | recomputed hour by hour | R | the counts on the real feeders change, section 3 | one definition: within 1 W |
| 5 | The readers checked the day end with scores rounded to 0.001 and a tolerance of 0.001, while the method uses 1e-9 on full scores | recomputed for 2,268 day ends | V | none: every stored tree is the method's choice. The closest two different trees lie 0.0049 apart | the checks use full scores and the method's own rule; numerical tolerances and decision margins are listed apart (`tolerances.py`, `config.py`) |
| 6 | Medians of an even number of spend ratios took the upper middle value | recomputed | R | three ratios change by 0.001, section 3; no decision on matched spending changes (all at least 0.99, the limit is 0.95) | the standard median; cases without spending are counted apart (one PROP day, not in these comparisons) |
| 7 | Certificates: several counts of eligible lines existed; a reused certificate was trusted without comparing the trees | recounted from the lines for 2,268 day ends | V | none | one definition (`certificates/certificates.py`, and `evaluation/certificates.py` in `ptid/prop`); a certificate is reused only when the two trees are the same, line by line |
| 8 | Reports held sentences and counts written by hand | read; compared with the data | R | none was wrong, but they could not have changed with the data | computed from the records; missing or refused records stop the report |
| 9 | The standalone still had the limits of before 2026-12-28 (12 customers, 2,000 and 30,000 CNY, a quarter of the demand, kappa at least 0.25), and its two algorithms were a second, separately written text | read; its settings compared | C | none: no result came from it | replaced by a generated copy of `ptid/prop` |
| 10 | `CODE_GUIDE.md` described commit fbe496d and `PROPOSED_METHOD.md` the freeze of 2026-12-04 | read | R | none | both rewritten from the production code; the old texts kept under their own names as history |
| 11 | While merging, this audit itself broke `day_replay.py:194` (a name that no longer existed) | the merged tests | I, in the merge only | none: no run used the merge | corrected in `31f71a17`, with a test |

The new package was then read line by line by a second reader who had not written it. No stored result came from the package, so none of these could affect one. Each was checked in both codes and corrected, and has a test where it is code.

| # | Finding in the new package | Kind | Resolution |
|---|---|---|---|
| 12 | A day stored its cap as 14.000000000000002 kW (divided by 200 and multiplied back), and the row check wants 14: every probing day of a layout with 68 customers (24 of the 96 cases) would have been refused after it had run | I | the day stores the rule's own number; tested on all eight layouts |
| 13 | The adapter for SB left out SB's two removal steps after the loop, so it was not the SB of the tables | I | the same steps as the reported runs; it gives the stored SB tree of A1_0, seed 81, six days |
| 14 | With an unmetered load, a line with the load and the same line without it counted as two eligible lines, and the line of all meters as one (none of the 96 cases has such a load) | I | lines are told apart by their meters, as in the study's code |
| 15 | The solves of the certificates were not in the row | R | `certificate_solver` in every row |
| 16 | `config.py` was not complete (kappa's prior, the sizes of the offers and of the homes' devices), and the MIQP gap of 1e-4 stood under "rounding only" although it is 0.4 to 0.7 H | C | all moved there; the gap is now listed as a solver limit, with its size |
| 17 | The texts said that the old leader "stays as a rival" when the leader changes. It is then at least m behind, so it never does; it can return at a later rebuild. The stored runs did the same | R | the texts corrected; the behaviour is unchanged |
| 18 | Branches that cannot be reached, in the leader update and in the tree MIQP's check | C | removed |
| 19 | The row check refused an hour above the cap by more than 1e-6 kW, but the order problem keeps the cap only within its solver's tolerance, 1e-6 pu = 2e-4 kW. Found with the stored days: 3 of the 144 PROP days (one on the other layouts) have such an hour, by 6e-5 kW at most, so each would have been refused after hours of computing, and its row lost | V | an hour is over the cap from 1 W, as in the study's checks; a refused row is kept in a file of its own (`.refused`) |
| 20 | A row did not say which code made it | V | every row has the package's name and a digest of its source files; rows of two codes are not read together |

No finding invalidates a stored result, and none needs a change of the algorithm.

## 3. Changes of reported numbers

Against the evidence package of 2026-12-31. **No accuracy, line, interval or certificate number changed.**

| Number | Before | Now | Why |
|---|---|---|---|
| Spend ratio, adopted settings, homes, RAND-F | 0.995 | 0.994 | 6 |
| Spend ratio, earlier settings, microgrids, RAND-F | 0.993 | 0.992 | 6 |
| Spend ratio, earlier settings, all cases, RAND-H | 0.998 | 0.997 | 6 |
| Hours at the cap: SF, X3M, X2M, LONG, LONGS | 11, 14, 8, 20, 13 | 0, 1, 2, 2, 0 | 4 |
| Day ends checked | 2,212 | 2,468 | 1, and the days of PSN and LYN (240) that arrived; CLO (16, a repeat) is checked and in no table |
| of them with a result other than the day's last Leader / than the day's own end | 804 / 184 | 870 / 189 | the same |

**New results in the package.** PSN, LYN and TRN (the other session's plan, `../cleanup/PLAN_AB.md`) repeat three older studies with the adopted settings. They are not corrections: the older numbers stand beside them, each with its settings.

| Question | Earlier settings | Adopted settings |
|---|---|---|
| Other layouts, 48 cases: PROP less no orders | +1.08 [+0.24, +2.54], a gain is shown | **+0.70 [-0.94, +2.35], no gain is shown**; 10 cases better, 1 worse |
| A quarter of PROP's value of the evidence | microgrid cases only, no paired comparison in the package | all 96 cases: +0.20 [+0.03, +0.46], with 26% less money |
| Four times PROP's value | the same | all 96 cases: +0.05 [+0.00, +0.15], with 16% more money; 1 wrong certificate |

One case makes the interval of the other layouts so wide: A1b_1 of seed 82, where one false line of 20 meters misplaces 16 of 52. It was checked by itself: every node MIQP of both searches is proved; the new path has H 3770.650 and the leader's path, which is the true tree, 3770.867; DUAL took the lower one, as its rule says. The package gives the same two trees when it searches again. The package's sentence on the other layouts named no settings and said that a gain is shown; it now gives both results with their settings.

## 4. The production code

`ptid/prop` replaces about 20,000 lines of study code by 3,400 in five parts: identification (Algorithm 1 and its one search loop), probing (Algorithm 2, questions, weights, orders, DUAL), resources (cases A, M and EDP-M, offers, delivery, device states), baselines (NOORD needs no code; RAND-H, RAND-F, EXC; adapters to the passive methods) and evaluation (accuracy, certificates, money, the check of a finished row). The map is [CODE_GUIDE.md](../../../CODE_GUIDE.md).

- **One of each.** One Algorithm 1, one DUAL for every method, one power cap, one certificate definition, one file with every setting and tolerance (`config.py`: settings, decision margins and numerical tolerances in separate groups).
- **Left out of it:** every other arm and switch, environment variables, the climbs, the root swap, prune and decided step, the old budgets' defaults, diagnostics in the day's log.
- **The study's code stays** where it is, unchanged but for its package text, because the stored rows are replayed with it. A test checks that the production package imports none of it, apart from two adapters (passive methods; the reader of the real feeders).
- **kappa is kept as it was.** What it does is now written down exactly (`PROPOSED_METHOD.md`, section 3): it scales the predicted separation of a question inside the order by kappa, and nothing else: not the target, not the gap, not the leader, not the voltage limits, not its own evidence sums. It is not a weight on the objective.

## 5. Equivalence

**One day, three codes.** `equivalence/trace.py` runs one probing day with DUAL from the stored five-day start tree, and `compare.py` compares every step at full precision: readings, model, menus and limits, leader, scores, targets, weights, kappa, orders with their solver values, money, energy, device states, the new data, both searches of DUAL pass by pass, the choice, the tree, accuracy and certificates. All on seed 81.

| Case | Method | Codes | The day | Result |
|---|---|---|---|---|
| A1_0, homes | PROP | study, package, standalone | 50 orders in 10 hours, 114.61 CNY; DUAL takes the new path | identical; the package again at `e07491f5`: identical |
| M1_0, microgrids | PROP | study, package, standalone | 67 orders in 24 hours, 594.28 CNY, batteries; questions built 5 times; the two searches of DUAL end apart (H 3752.70 and 3756.21) | identical |
| M2p_1, microgrids, 74 customers | PROP | study, package, standalone | 86 orders in 24 hours, 889.74 CNY; 7,401 offers; questions built 6 times; H 5468.4326 from both searches | identical |
| A1_1, homes | PROP | study, package, standalone (2027-01-02) | 144 orders in 17 hours, 294.98 CNY; 4,011 offers; DUAL takes the leader's path: H 3734.69550005103 from new trees, 3729.1096814848775 from the leader | identical |
| A1_0 | NOORD, RAND-H, RAND-F, EXC | study, package | the spending rules with the money of PROP's day | identical |
| A1_0, M2p_1 | Algorithm 1 on five days | study, package | 17 lines in 2 passes; 26 lines in 3 passes | identical |

Where the study's log says less (energy to 4 decimals, the number of new lines and not the lines, the gaps at the end to 0.01), both sides are compared in that detail. For the three spending rules the study writes no question weights and no filtered menu; they use no weight, and their offers and orders are compared.

**The stored days.** `stored.py` gives the package the orders and trees that the server stored.

| Group | Days | Reproduced | MAST accuracy |
|---|---|---|---|
| CLN81 | 16 | 16 | 994 of 996 |
| CLN8286 | 80 | 80 | 4,950 of 4,980 |
| both: PROP, all 96 cases | 96 | 96 | 5,944 of 5,976 = 99.46%, as in the evidence package |
| BMK81: RAND-H, RAND-F, EXC on seed 81 | 128 | 128 | 7,921 of 7,968 |
| LYN81, LYN8286: PROP on the four other layouts | 48 | 48 | 3,120 of 3,144 = 99.24% |

Largest differences: committed and settled money 0; the distance of an order from an offer 5e-7 kW and the energy 4.7e-4 kWh, both from the rounding of the log; H 1.8e-9. The 640 days of BMK8286 and the 192 of PSN were not replayed. Five of these days (two of A1, two of M1, and A1b_1 of seed 82) also ran both searches of DUAL again with the production limits, and gave the stored trees.

**What is not the same in production.** The traces replace every limit in seconds by a fixed amount of solver work, because a limit in seconds depends on the computer. In production the package has the study's limits. Where one binds, two computers, or one computer under another load, can return different answers from the same code. On the 96 stored days this concerns the hourly orders only (section 7, point 1).

## 6. Tests and checks

| Check | Result |
|---|---|
| Code branch, all tests (the study's own, the package's, the standalone's, the comparison tools') | 1,360 passed, none failed |
| of them one or more for each confirmed issue in code | `test_prop_package.py`, `test_prop_resources.py`, `test_standalone.py`, `test_equivalence.py` |
| Notes branch: certificates, longer tests, stored-run readers, validation | passed |
| The whole archive: settings, day ends, money and energy, certificates | passed: 5,810 records, 2,468 day ends, the last server runs included |
| Evidence package rebuilt from the stored runs | passed: 17 tables and 7 figures |
| Screened feeders, case study, the paper's tables rebuilt | passed; all 17 of the paper's tables unchanged |
| Old and new reading scripts on the seed-81 groups PSN, LYN, TRN and CLN | the same output files |
| The reader of the package's rows (`evidence/rows.py`, `validation/rows.py`) | 33 faults made on purpose are refused; 912 stored days (PROP, RAND-H, RAND-F, EXC on the 96 cases; PROP on the other layouts), written in the new format and read back, give exactly the records of the evidence package, and the 168 cells of its table of matched spending; rows that the package itself wrote on this PC are read: A1_0, seed 81 (six ordinary days; PROP, NOORD, RAND-H, RAND-F and EXC after five days) and M1_0, seed 81 (PROP and NOORD), 10 records with the two starts. Accuracy, paths, lines and certificates equal those of the stored server runs in all 10. The money is equal too, but for two days: PROP on M1_0 (593 against 663 CNY), where order problems stop after 20 s of clock time, and EXC on A1_0 (143.8 against 144.0 CNY), where both solutions are optimal within the solver's tolerance |
| The standalone is the package | `make_standalone.py --check`: 35 files |

The evidence package was rebuilt three times: after the corrections of the readers, where the numbers of section 3 changed; after the cleaning of the production code, where all 43 files stayed the same; and with the last server runs, where the day-end counts and the new results of section 3 were added and every other number stayed the same. After the paper's version 37 only its source list (`INVENTORY.csv`) changed: it names the runs behind the new tables.

## 7. What is decided, and what is not resolved

1. **Decided: the hourly order keeps its limit of 20 seconds** (the user, 2027-01-01: "Keep 20 seconds"). So the order can depend on the computer's speed. In the 96 adopted PROP days 1,399 of 2,238 orders stopped there (microgrids 845 of 1,098, homes 554 of 1,140); 91 of the 96 days have at least one. The same code on another computer can then buy another order and get other readings. All other solves of these days finished: every start tree, and all 4,227 node MIQPs of the day ends. What follows: nothing changes in the code or the results; runs that are compared must come from the same kind of computer under a similar load (all the adopted ones come from the same server); and the paper has to say that orders can depend on the computer, which its text does not say yet for the adopted settings.
2. **A gain from the orders on the other layouts is not shown at the adopted settings** (section 3). Any text that says so holds for the earlier settings only.
3. **Three old ablation variants (215 trees) have no certificates** and stay "not verified". No experiment was started for them.
4. **Two probing settings exist.** The real feeders have the earlier ones; the synthetic cases were run with both, and CLN, BMK, PSN, LYN and TRN are the adopted ones. No table mixes them, and the checks refuse it.
5. **The manuscript** was left aside in this audit, as asked. Its tables at version 36 were rebuilt and all 17 were unchanged. Another session then updated it to the adopted settings (version 37, `879af345`); that text was not reviewed here. Its records and the evidence package's were compared by that session: the 1,104 common days are equal in every shared field.
6. **The older log rounds hourly costs to 0.1 CNY** in 35 P13 days. Their day totals are exact.
7. **The rebuild of the evidence needs two checkouts of older code** (`fbe496d` and the branch of the screened feeders, `../evidence/run.sh`). On this computer they lie in temporary folders, and an automatic cleanup emptied one on 2027-01-01; it was restored from git. The raw runs and the data were not touched.

## 8. Ready for a freeze?

**The code, the records and the method's definition are ready.** What a freeze still needs, in this order:

1. ~~Write the reader for the new rows.~~ **Done** (`../evidence/rows.py`). It reads the package's rows into the records that every table is made from, and computes each number twice: by the study's functions and by the package.
2. **Register the confirmation** (cases, comparisons, decision rule) before seeds 93 and 94 are opened. The production package and the reader refuse these seeds until that is done.

No freeze, tag or confirmation was made.

## 9. Findings closed on 2027-01-02

The user (2027-01-02) asked for the remaining findings to be closed before the planned runs go on. Both algorithms, all defaults and all solver settings are unchanged (code `8cba147f`; the change touches `check.py`, `solvelog.summary` and tests).

| Finding | What was wrong | Now | Effect on stored results |
|---|---|---|---|
| Imports above a contract | `over_import` (an order makes a microgrid import more than its contract) was logged, and no check looked at it | the package's check refuses it; `validation/economics.py` counts it beside the hours in which a customer is above its contract without any order, which are the case's own | none: 0 imports above a contract caused or made worse by an order in 2,468 stored days and the 288 new ones. Without orders customers are above their contract in LONG5, LONG10, LONGS2 and LONGS3 (38, 13, 27 and 27 hours) |
| Unknown gaps | a stopped solve without a known gap was counted among those open by at least m | counted apart (`unknown`), with the solver's own status of each stopped solve; a summary whose counts do not add up is refused | none: no stored search or node problem stopped without a known gap |
| Certificates with an unmetered load | the notes counted a junction's lines with the load as one more line; the package did not | one rule: a line with and without the load is one line, the load with one customer is none | none: no stored tree holds the load in a line (24 runs of UNM81) |
| Standalone when DUAL takes the leader | compared only for the study's code and the package | A1_1 of seed 81, all three codes: identical (section 5); a quick test of both paths of `dual` in the suite | none |
| Several values of psi | the readers knew one value and a name without it | `validation/values.py` is the one list; V is part of every experiment's name; the default's check stays as strict as before and refuses 312.5 | none: P1's tables are reproduced exactly |
| Matched spending | checked on the server by the code that made the days | computed again from the logs alone (`effectiveness/matched.py`) | none: 384 days of the two rules pass |
| 4 + 1 days | the window was set, and not tested from outside | `effectiveness/window.py`: start, eta and forecasts from 96 hours, the same charge, nothing later is known | see `EXPERIMENTS.md`, "Checks added 2027-01-02" |
| The start that two 4 + 1 groups share (afternoon of 2027-01-02) | the days at V = 5,000 use the 4 + 0 start of the group at V = 20,000; `window.py` looked for it in each group's own folder, so the check could not run on them; `matched.py` compared each group only with itself | both read the two groups of a part together: exactly one start, the same whole record of it in every day at both values, one world, the same charge and offers in hour 0; the calculation with another future for a PROP day of each value | none yet: no day at V = 5,000 had run. 29 faults made on purpose in either group are found |
| Unknown gaps of the order problems | `effectiveness/hours.py` wrote 1 for the gap of an order that stopped without a finite bound, and the medians of P0 and P1 counted it as 100% | no number; counted in a column of its own; the medians are over the known gaps | 12 of 6,748 order problems in P0 (two medians change by 0.01); up to 14% of them in P1 at the lowest V. No accuracy, money or conclusion changes |
| Words for the matched spending | the protocol said that each hour of a rule settles at most what PROP settled in that hour | the target holds what earlier hours left (the carry); the day's running total never exceeds PROP's. Checked hour by hour. A day's ratio and a case's ratio are named and given apart | the rules did settle more than PROP's same hour in 6 to 10 hours a day; the runs followed the rule as coded and as registered in P1.3 |

Tests: 1,368 of the code branch passed before the last three were added, and these three passed; the notes' tests, the whole archive (5,810 records and the new groups) and faults made on purpose for each new check passed.
