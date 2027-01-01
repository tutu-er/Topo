# Plan P0: the evidence in one place, and the figures

Written 2026-12-29 (UTC). Asked for by the user on the same day. **Finished 2026-12-29** (`EVIDENCE.md`, `FIGURES.md`); P1 and the matched spending with the adopted settings added 2026-12-31. Stored results only: no search, no probing day, no server. Part P1 is `../screened_feeders/PLAN_LONGS.md` and follows when P0 is finished.

## Two facts that shape the plan

1. **There are two versions of PROP's probing settings.** The adopted ones (2026-12-28: cap of 0.2 kW per customer rounded to whole kW, no customer limit, no budgets) have PROP's day on all 96 synthetic cases. Their benchmarks exist for seed 81; seeds 82-86 (BMK8286) run now, expected until 00:30-02:00 UTC on 2026-12-30.
   The earlier settings have every arm on all 96 cases. All real-feeder runs, and P1, use the earlier settings.
   **Rule: no comparison mixes the two.** The adopted set is the main one where it is complete. The matched-spend table shows the complete earlier set, labelled so, until BMK8286 has passed its checks; then the adopted set takes its place.
2. **F101 supports less than "probing finds the upstream line earlier".** Line A (38 customers) is found one day earlier with orders in one of F101's twelve matched cases (x 3, scenario 0: with orders at 5+1, without at 5+2). At x 3 the day without orders finds it too in scenarios 1 and 3, and in scenario 2 it is there after 5+0. At x 1 and x 2 no 5+1 day finds it.
   Its support at 5+1 is +1.1 with orders and +0.2 without. The figure and its text will say this.

## Step 1. The evidence by research question

`EVIDENCE.md`, one table for each question. In every table: MAST accuracy first; then structure (complete paths, behind junctions, F1, lines found, false lines); then support; then certificates correct / wrong / not verified.

| Question | Sources | State |
|---|---|---|
| Q1 passive identification | PROP, SB, builders, RNJ, RG, Flynn at 5, 6, 8 days, 96 cases; Park on 48 (E2P, P1.1) | complete |
| Q2 which parts are needed | three ablations (E2P); votes and swaps (ABL81, ABL8286); greedy search (GRD81, GRD8286) | complete; 215 trees of the three ablations have wrong certificates "not verified" |
| Q3 what probing adds | PROP 5+0, 6+0, NOORD, PROP 5+1 (CLN81, CLN8286; earlier: P1.2) | complete in both settings |
| Q4 the same money, other rules | RAND-H, RAND-F, EXC (P1.3; BMK81, BMK8286) | earlier settings complete; adopted: seed 81, the rest running |
| Q5 robustness | noise, cables, other layouts, unmetered load, transfer, value of evidence (ROB, NOI, LAY, UNM, TRA, PSI) | complete; probing days with the earlier settings |
| Q6 real feeders | RF1, RF2, RF3 below | complete; P1 adds to it |

`INVENTORY.csv`: one row for each result: file, group, commit, settings version, checksum list, script, state (**verified**, **check incomplete**, **superseded** and by what).

**Day-end check**, new script `check_ends.py`: for every reported 5+1 and later day the reported tree is the DUAL tree, both starts are present and the limits are PROP's. It prints a count for each group and stops at the first difference.

## Step 2. The real feeders as three studies

| Study | Scope | Runs |
|---|---|---|
| RF1 | seven screened feeders, x 1 and x 3, 8 and 20 ordinary days, two draws, **without microgrids** | SFP8, SFP20, SFX8, SFX20 |
| RF2 | F101 and F34, scenarios 0 to 3, x 1, x 2, x 3: 5+0, NOORD 5+1, PROP 5+1 | SFM1, X2M, X3MA, X3MB |
| RF3 | F101 and F34, scenario 0, x 3, up to 20 ordinary days and 5 probing days | LONG5, LONG10, LONGP |

RF1's cases have no microgrids and RF2's and RF3's have, so their numbers are not put side by side. F397 and F95 (x 1, x 3) stay as supporting evidence with their full tables.

**RF2 is complete already.** The matched comparison, eight cases at each load (mean of the two feeders, MAST accuracy, %):

| load | PROP 5+0 | NOORD 5+1 | PROP 5+1 | PROP less NOORD | without the best case | better / worse / equal |
|---|---:|---:|---:|---:|---:|---|
| x 1 | 37.5 | 36.5 | 39.9 | +3.4 | +1.9 | 4 / 0 / 4 |
| x 2 | 45.8 | 53.0 | 58.5 | +5.5 | +3.8 | 5 / 2 / 1 |
| x 3 | 64.1 | 75.5 | 82.9 | +7.5 | +2.7 | 5 / 1 / 2 |

To be said beside it: the load scale also changes the size of the microgrids and the hour's cap, so it is demand and flexibility together. At x 1 every day end has searches stopped at a limit (5 to 26 a day end). The cases share network, customers and draws across the loads.

**RF3.** NOORD is the control for the orders. PROP on ordinary days stands apart, because it has the same readings as NOORD and shows what the search alone can change (two of eight pairs on F34 end 11.5 points apart).

## Step 3. Figures and the cost table

| # | Figure | Content | Data |
|---|---|---|---|
| 1 | F34 trees | truth, 8+0, NOORD 5+3, PROP 5+3, PROP 5+5; every customer at the same place in all panels; D, F, G marked; misplaced customers and false lines marked | LONGP, LONG5 |
| 2 | accuracy against days | F101 and F34 side by side; ordinary, NOORD, PROP; chains after 5 and after 10 days | LONG |
| 3 | support of D, F, G | against passive and probing days, NOORD and PROP; open and filled marks for "found"; the title says support needs the truth and is no certificate; no line drawn at 4.6 | LONG |
| 4 | load scale | x 1, x 2, x 3: eight single cases and the two feeders' means | SFM1, X2M, X3M |
| 5 | F101 trees | the existing figure in the same style, with fact 2 in its text | case study |

PROP 5+5 has one false line and G is not found; the figure shows both.

Table: day by day for F101 and F34, summed CNY settled, summed kWh delivered, MAST accuracy, lines found, false lines (F34 after five days: 5,372 CNY, 96.7%).

One style file (`style.py`): one colour for each method in all figures, checked for colour-blind readers and for print; one set of names and line letters. Every figure: vector PDF, PNG at 300 dpi, its script, and the plotted numbers as CSV. The customer lists of single trees stay on this PC with a checksum in the repository, as for the case study.

## Step 4. Checks, then push

- every number in tables and figures is read from the archive by a script and equals the published reports; a difference stops the work and is explained;
- `rebuild.py check` (11 checks), `case_study/run.sh check` (25), the certificate and reader tests, `check_ends.py`;
- one command makes everything again in a temporary folder and compares;
- each figure looked at in its final size, in colour and in grey;
- commit and push: scripts, figures, tables, CSV, checksums. No run files, no local paths, no manuscript change.

Files another session is editing (`cleanup/`, `CODE_GUIDE.md`, `PROPOSED_METHOD.md`) are read, not changed.

## Order

P0 steps 1 to 4, then P1's preparation and launch, then figures 2 to 4, the cost table and RF3 again with P1's runs, then Q4 with BMK8286 when it has passed.
