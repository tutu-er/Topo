# Paper tables from the frozen method (phase D, started 2026-12-09)

The user, 2026-12-09: "Start the paper tables from X240's results". Every row is the frozen method, X240 at
`freeze-20261206` (92f038f), on the data with a power factor per meter and hour (0.90-0.99). The rows are phase H's
(server `~/runs/H`, copied here), stage 1's for seed 81 at 6 + 0 and 5 + 1 (`../phaseG/`), and E7's (here, `e7_*`).
MAST accuracy is the accuracy: the share of meters kept in the maximum agreement subtree with the true network.

The LaTeX is `paper/tables_frozen.tex` (Table I `tab:identification`, Table II `tab:probing`). It only formats the
printed files below; no number in it is computed anew, except the median of the nine builders and the mean CNY a day
(the probing rows' `splits.1.days[-1].cost`, the field `ladder_accuracy.py` prints, here unrounded). It is not yet
`\input` in `paper/procedure.tex`, whose section IV still holds the earlier development evidence.

## Where each number comes from

Run from `topology_study` with `python -B experiments/node_miqp/diagnostics/...`; `H` = `experiments/node_miqp/phaseH`.

| table | rows | command | printed file |
|---|---|---|---|
| I, development seeds 81-83 | `d_8d_s81`, `d_8d_s82`, `d_8d_s83` | `arm_compare.py ROWS --builders` | `paper_e1_dev_8d.txt` |
| I, development seeds 84-86 (E11) | `e11_8d` | `arm_compare.py ROWS --builders` | `paper_e11_8d.txt` |
| I, confirmation seeds 91-92 (E7) | `e7_A_8d`, `e7_M_8d` | as read on 2026-12-07 | `e7_8d_arms.txt` |
| I, the 96 development cases pooled (for the text) | the four files above | `arm_compare.py ROWS --builders` | `paper_e1_dev96_8d.txt` |
| I, wrong certificates | every certified tree | `wrong_cert_check.py` (on the server) | `d_wrong.log` (81-83), `s4_wrong.log` (84-86), `e7_wrong.log` |
| II, x = 4, 6, 7 | `x<x>_s81-83` with `--passive d_<x+1>d_s81-83` | `ladder_accuracy.py ROWS --passive RUNS --days <x+1> --day` | `paper_e4_x4.txt`, `paper_e4_x6.txt`, `paper_e4_x7.txt` |
| II, x = 5 | `../phaseG/g1_x5_s81`, `x5_s82`, `x5_s83` with `--passive ../phaseG/g1_6d_s81 d_6d_s82 d_6d_s83` | the same, `--days 6` | `paper_e4_x5.txt` |
| II, E11 at x = 5 | `e11_x5_s84-86` with `--passive e11_6d` | the same, `--days 6` | `paper_e11_x5.txt` (and `paper_e11_6d.txt`, `arm_compare.py e11_6d --builders`) |
| II, E7 at x = 5 | `e7_*_x5` with `--passive e7_*_6d` | as read on 2026-12-07 | `e7_ladder.txt` |
| III, development seeds 81-86 | the rows of Tables I-II: `d_8d_s81-83`, `e11_8d`; `../phaseG/g1_6d_s81`, `d_6d_s82-83`, `e11_6d`; `../phaseG/g1_x5_s81`, `x5_s82-83`, `e11_x5_s84-86` (start and end) | `error_census.py H/dev_error_census.jsonl 2 ROWS`, then `--summary` | `dev_error_census.txt` (rows `dev_error_census.jsonl`, log `.log`) |
| III, confirmation (E7) | `e7_*_8d`, `e7_*_6d`, `e7_*_x5` | the same, 2026-12-07 | `e7_error_census.txt` |

## Table I: identification from 8 passive days (8 + 0)

| evaluations | set | MAST accuracy: X240 / SB / best builder per case (chosen with the truth) / median of the 9 builders | X240's cabinet lines found / certified | X240 vs SB per case (better / worse / equal) | wrong certificates |
|---|---|---|---|---|---|
| development, seeds 81-83 (48) | A | 99.8% / 59.8% / 19.4% / 13.5% | 30 / 18 of 30 | 36 / 0 / 12, p = 1.5e-11 (both sets) | 0 |
| | M | 97.2% / 55.1% / 16.9% / 13.4% | 26 / 9 of 30 | | 0 |
| development, seeds 84-86 (48, E11) | A | 98.2% / 56.0% / 17.7% / 13.1% | 25 / 21 of 30 | 36 / 0 / 12, p = 1.5e-11 | 0 |
| | M | 96.9% / 56.9% / 16.1% / 13.3% | 22 / 12 of 30 | | **1** |
| confirmation, seeds 91-92 (24, E7) | A | 99.0% / 57.4% / 15.9% / 13.7% | 8 / 6 of 10 | 18 / 0 / 6, p = 3.8e-6 | 0 |
| | M | 98.5% / 59.8% / 15.3% / 13.2% | 18 / 7 of 20 | | 0 |

Pooled over the 96 development cases: X240 98.0%, SB 56.9%; X240 better on 72, worse on 0, equal on 24 (p = 2.1e-22);
cabinet lines found 103 of 120, certified 60.

## Table II: one probing day (x + 1) against one more passive day ((x + 1) + 0)

MAST accuracy: the start (x + 0, Algorithm 1 on the x days) -> (x + 1) + 0 -> x + 1; then x + 1 against (x + 1) + 0
case by case.

| set | seeds, rung | start | (x + 1) + 0 | x + 1 | better / worse / equal | p | cabinet lines certified | CNY a day |
|---|---|---:|---:|---:|---|---:|---|---:|
| A | 81-83, x = 4 | 93.2% | 96.1% | 98.2% | 5 / 1 / 18 | 0.109 | 8 -> 10 of 30 | 708 |
| A | 81-83, x = 5 | 96.1% | 98.9% | 99.3% | 2 / 0 / 22 | 0.25 | 10 -> 15 | 545 |
| A | 81-83, x = 6 | 98.9% | 99.4% | 99.9% | 2 / 0 / 22 | 0.25 | 14 -> 17 | 489 |
| A | 81-83, x = 7 | 99.4% | 99.8% | 99.9% | 1 / 0 / 23 | 0.5 | 18 -> 21 | 418 |
| A | 84-86, x = 5 | 96.6% | 97.5% | 97.8% | 4 / 1 / 19 | 0.188 | 15 -> 16 | 663 |
| A | 91-92, x = 5 (E7) | 98.6% | 98.8% | 99.0% | 1 / 0 / 7 | 0.5 | 5 -> 6 of 10 | 718 |
| M | 81-83, x = 4 | 87.1% | 92.5% | 99.0% | 21 / 0 / 3 | 4.8e-7 | 2 -> 7 of 30 | 685 |
| M | 81-83, x = 5 | 92.5% | 96.4% | 99.5% | 18 / 0 / 6 | 3.8e-6 | 4 -> 12 | 618 |
| M | 81-83, x = 6 | 96.7% | 98.1% | 100.0% | 13 / 0 / 11 | 1.2e-4 | 7 -> 17 | 539 |
| M | 81-83, x = 7 | 98.1% | 97.2% | 99.9% | 9 / 0 / 15 | 0.00195 | 9 -> 19 | 491 |
| M | 84-86, x = 5 | 89.8% | 94.8% | 98.4% | 15 / 0 / 9 | 3.0e-5 | 5 -> 11 | 588 |
| M | 91-92, x = 5 (E7) | 91.0% | 90.3% | 98.6% | 10 / 0 / 6 | 9.8e-4 | 0 -> 5 of 20 | 594 |

## Table III: where the remaining errors come from

The user, 2026-12-10: "Yes, add it" (a table of where the errors come from, after the question "what about the
search?"). `error_census.py` scores every tree of the frozen method that is not exactly right against the true tree,
on the data the tree was made from: dH = H(tree) - H(true tree). Each tree's meters lost (MAST deletions) go to one
cause, trees in brackets:

- **data**: dH <= 0, the data prefer the tree found (no search and no margin recovers the truth on these data);
- **margin**: 0 < dH < m, or the census's class "margin" (every missing true line that would pay alone was dropped
  by the decided step or prune, each below m). 40 development meters (9 trees) and 2 E7 meters (1 tree) with dH >= m
  are margin by this second rule;
- **search**: dH >= m otherwise: the true tree is better by m or more and the search did not reach it. An upper bound:
  E7's search check found trees whose truth is better only through several lines below m each, which the decided
  step drops again (M0_1 s91 6 + 0, +9.8 from four 3-home lines, is the decided truth itself).

| set | trees | with an error | meters lost | data | margin | search |
|---|---|---:|---:|---:|---:|---:|
| development 81-86 | 8 + 0 | 34 of 96 | 119 (2.0%) | 30 (18) | 39 (14) | 50 (2) |
| | 6 + 0 | 51 of 96 | 187 (3.1%) | 76 (25) | 60 (20) | 51 (6) |
| | 5 days, start | 72 of 96 | 375 (6.3%) | 123 (31) | 86 (25) | 166 (16) |
| | 5 + 1, end | 26 of 96 | 75 (1.3%) | 32 (17) | 8 (5) | 35 (4) |
| confirmation 91-92 (E7) | 8 + 0 | 12 of 24 | 20 (1.3%) | 11 (6) | 9 (6) | 0 (0) |
| | 6 + 0 | 17 of 24 | 103 (6.9%) | 16 (6) | 34 (7) | 53 (4) |
| | 5 days, start | 17 of 24 | 97 (6.5%) | 65 (11) | 12 (2) | 20 (4) |
| | 5 + 1, end | 10 of 24 | 19 (1.3%) | 9 (4) | 10 (6) | 0 (0) |

The shares of meters lost agree with Tables I and II (for example the development 8 + 0, 98.0% MAST accuracy). The E7
paragraph in EXPERIMENTS.md splits by dH alone (8 + 0: 11 / 7 / 2); here M0_1 s91's 2 meters (dH +4.7, its line
dropped by the decided step) are margin.

## What to know when reading them

- **Table III: never the model, mostly not the search.** In every one of the 239 trees with an error (183
  development, 56 E7), the true tree scores better on the same readings without the meters' noise, and no error is
  the model's or the meter gains'. At 8 + 0 and after the probing day, E7 has no search failure. On the development
  seeds the search fails in 2 trees at 8 + 0 (50 meters) and 4 after the probing day (35 meters), all in the
  side-by-side cabinet layouts (A2p, M2p). Both 8 + 0 trees hold one compromise line across both cabinets, the trap
  that one-line moves cannot leave (M2p_1 s81 and A2p_1 s84: a 51- and a 53-meter line for the true 22 and 31). After
  the probing day, A2p_1 s84 keeps its 53-meter line (it holds it in all four of its trees, 22 meters each: its day
  did not break the trap); the other three end with near misses of the cabinet lines (A2p_1 s83 and M2p_0 s86: an 18-
  and a 19-meter line for the true 22, 7 and 4 meters; A2p_1 s85: 23 and 30 for 22 and 31, 2 meters). So the earlier
  finding (no search failure after one probing day, `search_analysis.md`, from the local branch audit on seeds 81-83)
  does not hold on these rows, A2p_1 s83 included. The search's share grows with fewer days (166 of 375 development meters in the 5-day starts).

- **A wrong certificate on a development seed (new).** E11's 8 + 0 tree of M2p_1 seed 86 certifies a false 21-meter
  cabinet line, meters 16-23, 29-31, 45-48, 58-60 and 71-73 (node decided, gaps 9.05 and 4.88; `s4_wrong.log`). It is
  the frozen method's only wrong certificate in any row so far: 0 in the 576 trees of seeds 81-83 (`d_wrong.log`, stage
  1's `../phaseG/wrong_cert.log`), 0 in E7's 96 (prediction 3 holds), 1 in E11's 192. It was found on reading the
  stage-4 log for these tables. Investigated in `wrong_cert_s86.md`: one meter (28, a single home on the cabinet
  bus) placed in the side-by-side cabinet line by the meter noise, by 4.88 against m = 4.6, about 3 sd out on
  redrawn noise. Decided (the user, 2026-12-10: "Report as measured"): report the certificate as a margin rule, as
  measured: 1 wrong of 332 development certificates, 0 of 31 on E7, the rate only, without showing the case (the
  user, 2026-12-10). It cannot say "no wrong certificate".
- **On the M set the probing day is never worse.** At every rung x + 1 beats (x + 1) + 0 on 9 to 21 cases with none
  worse, on development and confirmation seeds alike. On the A set the passive days already reach 96-100%, so the day
  changes 1 to 6 cases. It is worse on two: A2p_1 s83 at 4 + 1 (65 meters against 5 + 0's 67) and A2p_1 s86 at
  5 + 1 (73 against 74). The registered A-set rule (worse on no more cases than better) holds at
  every rung.
- **M, x = 7: 8 + 0 is below its 7-day start** (97.2% against 98.1%). M2p_1 s81's 8 + 0 tree keeps 46 of 74, the
  known search failure (the side-by-side cabinet trap; phase I).
- **A start and an x + 0 tree on the same hours can differ.** The x = 6 start of the M set (96.7%) and the x = 5 rung's
  6 + 0 (96.4%) are Algorithm 1 on the same 144 hours, run separately (the starts in phase H; seed 81's 6 + 0 in stage
  1). They differ through run-to-run variation (the time-limited solves; CF1).

## Not in these tables yet

E2 (the ablations ran on the 0.95 data before the second freeze: a labelled sensitivity unless rerun), E3 and N1 (the
node MIQP's solve times), E4b reduced (`e4b_w_none`, `e4b_attach0`, `e4b_flat`), E5 (`e5_day/`), E10 (days 3-4 and
noise), E12 (the typical day), E13 (`e13_x4`-`e13_x7`), E14 (value, share, price, 6 + 2 and 5 + 3) and F1 (`f1_*`).
Their rows are in the server mirror (`runs_mirror/runs_final.tgz`, `runs/H/`).
