# Case studies of the paper: structure and plan (updated 2026-11-29)

One main case set carries the paper's results. A few supporting tests explain the mechanism and its limits.

## How "the best results" are chosen

Development uses **one seed (81) only**, run again and again until its results are ideal (the user, 2026-11-29). Every
choice is made on it, by the best results there:
- the root-line resistance r;
- the load scale;
- the solver limits;
- Algorithm 2's settings.

Seed 81 with the development pool gives 8 feeders, each drawn whole (its own children, cables, customers and days):
- layout (a): 1 control and 3 nested pairs, one at each of r = 2, 2.5 and 3 milliohm;
- layout (c): the same.

That is 18 root lines. Each is a paired comparison of the methods on the same data. The choices are then frozen and
the predictions written down. The main experiment then runs once on fresh seeds and on customers from other
transformers, and every row is reported. Selection happens before the confirmation, never after it, so the
confirmation can be trusted.

## Motivation: short root lines

> Near the transformer, a feeder often has short cable sections in series, each carrying many of its customers (in
> the 33 real EU LV feeders, 88 lines each feed more than half of the meters, about 2.7 per feeder). Being short,
> they are missed by distance-based tree builders. Because each feeds many children, missing one attaches all of
> those children, and every meter below them, to the wrong node.

Measured so far (meters whose whole path to the transformer is right):
- N11 cabinets: basic 72%, proposed 100%.
- Meters behind a root line in the same cabinets: basic 63%, proposed 100%.
- N8: basic 61%, proposed 67%.

## A. The main case set (`ptid/runs/main_cases.py --loads edp --layouts a,c`)

Two layouts, chosen by the user (`figures/main_case_structure.png`):

| layout | structure | meters | root lines per feeder |
| --- | --- | ---: | ---: |
| (a) | one cabinet with 12 children; a nested pair of short root lines feeding 80% and 50% of them | about 40 | 2 |
| (c) | two cabinets on their own cables from the transformer, 10 children each; a nested pair in each cabinet | about 70 | 4 |

Common to both:

| part | design |
| --- | --- |
| children | 15% single homes; 55% laterals of 3-4 homes; 30% laterals with a 3-home sub-lateral and 1-2 more homes; laterals 0.03-0.05 ohm, services 0.015-0.025 ohm |
| root lines | short cables near the transformer (r from the development scan, between 1.5 and 3 milliohm, about 12-25 m of cable); controls: the same layouts without root lines |
| feeders | every feeder drawn whole: its own children, root-line children, cables, customers and days |
| loads | real smart-meter data: each home is one EDP customer (Non-Synthetic European LV Test System, 20 days of hourly readings). Homes only (single-phase, hourly peak at most 6 kW), times 3 for houses, capped at a 14.5 kW fuse; Q at power factor 0.95. Customers come from the 11 transformers outside Stage M: development pool of 996 homes (6 transformers), confirmation pool of 651 (5 others) |
| data | 8 days of hourly readings from an AC power flow at quarter hours, with meter errors (voltage 0.05%, P and Q 0.3% gain and 0.5% noise) |
| truth | known by construction, including each cabinet's group in (c). Root lines count when their true evidence is positive |
| per seed | 8 feeders: 2 layouts, by 1 control and 3 feeders with a nested pair (r = 2, 2.5, 3 milliohm). That gives 18 root lines |

## B. Methods

| name | what |
| --- | --- |
| builders | the nine starting trees: NJ, RNJ, RG, volt_m and the others |
| basic | Algorithm 1 without the node MIQP (junctions over 9 children not searched) |
| proposed | Algorithm 1 with the node MIQP at junctions over 9 children: warm start from a quick incumbent, extended-BIC price (gamma 0.5), line swap, 60 s per solve |
| proposed + probing | Algorithm 2 at equal data: 8 + 0 against 7 + 1 and 6 + 2 (probing days replace passive days); QP refit of every candidate topology at every hourly gate; Algorithm 1 again at the end of each day |

## C. Metrics

- grouping F1;
- meters with the right path to the transformer (all, and behind root lines);
- root lines found and certified. Certified means the node flip test plus the one-meter check;
- wrong decided lines;
- false root lines in controls;
- probing cost (CNY), hours and homes ordered.

## D. Experiments

| | role | content | cases | status |
| --- | --- | --- | --- | --- |
| **E1** | **main** | the identification ladder: builders, basic, proposed, proposed + probing. Table 1, accuracy (F1, right path, missed and extra lines, wrong decisions). Table 2, root lines by layout (found, certified, right path behind them). Figure 1, certified root lines and right path against probing days at equal data, with cost | confirmation: 4 fresh seeds (91-94), confirmation pool; 32 feeders, 72 root lines, 8 controls | after development |
| E2 | illustration | one feeder of layout (c) traced: the builders miss the root lines, basic hangs their children on the cabinets, proposed finds and certifies them; one probing day settles an open line | from E1 | after E1 |
| E3 | exactness and scale | node MIQP against enumeration on the cabinets of (a) and (c) (true children, 10 to 12 children, and wider ones up to 20 for scale): same best union and runner-up; time against width | main design | to run (N1 already: 54 of 54 on node_study junctions) |
| E4 | certificate reliability | certified lines right across evidence levels; wrong without the flip test | N2, 240 junctions | done: 0 wrong against 30 |
| E5 | second layout family | does the gain repeat on other feeders? | N8, 80 feeders; N9 ladder | done: 57 against 47 root lines, p = 0.041 |
| E6 | robustness | meters twice as noisy; 6 passive days; loads scaled by 2 instead of 3 | layouts (a) and (c), 1-2 seeds each | after E1 |
| E7 | realistic feeders | the real EDP feeders as they are (no junction over 9 children): no loss against the builders | real feeders | partly done (RESULTS.md); optional |

E1 predictions (written into `main_cases.py` before the confirmation run):
1. Proposed finds more root lines than basic (paired sign test, p < 0.05) and than every builder's tree.
2. At equal data, probing certifies more root lines than 8 + 0 (paired, p < 0.05).
3. No wrong decided line in any arm; no false root line in the controls.
4. Proposed has the best F1 and the most meters with the right path.
5. The gain over basic appears in each layout.

## E. Order in the paper

1. Setup: the main case set (with the structure figure), methods, metrics.
2. E1: Tables 1-2, Figure 1.
3. E2: how it works on one feeder.
4. E3: exactness and scale.
5. E4 and E5: reliability and a second layout family.
6. E6: robustness. Limits: the feeders' arrangement is constructed (with real loads and real cable classes); real
   EU LV junctions are narrow (E7).

## F. Work left, in order

1. Development scan of (a) and (c) with real loads over r = 1.5-3 milliohm. At 1.5 milliohm the root lines are
   nearly invisible (true evidence 0.4 to 9), so r = 2, 2.5 and 3 milliohm.
2. Seed 81 only, repeated until ideal: basic and proposed, then the probing ladder (the right-path count is in both
   summaries). Choose the remaining settings by the best seed-81 results.
3. Freeze Algorithm 2 (with N10's results on N8's feeders).
4. Register the E1 predictions; run seeds 91-94 once (about 2 days on this PC).
5. E3 and E6, then E2's traces.
6. Write the section.
