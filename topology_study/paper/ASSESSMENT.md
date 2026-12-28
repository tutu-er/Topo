# Assessment before any confirmation: claims, weaknesses, readiness

Written 2026-12-25 (UTC), after the last registered development experiment. Development evidence only: seeds 81-86, seven selected real feeders,
no freeze, seeds 93-94 and the seven reserved feeders untouched. Updated the same day with the greedy search (P4.3). Every number is in the paper (v34) or in the note named beside it.

## 1. In short

All authorised development experiments are finished (the last queue alone: 2560 jobs, 1406 job-hours). The evidence supports the core of the paper: on synthetic feeders with precise meters PROP finds the hidden cabinets that every compared
method misses, and on feeders with microgrids one day of targeted orders adds accuracy that an ordinary day or untargeted orders do not. It does not support a claim about real networks in general, nor that probing helps there.

**Recommendation: go to an independent confirmation, but first settle the three open points in section 4.** None of them needs computing.

## 2. The claims

| # | Claim | Evidence | Strength |
|---|---|---|---|
| 1 | Algorithm 1 finds an LV feeder and its hidden cabinets from eight days of meter data | 99.1% of the meters, 109 of 120 cabinet lines; best baseline 57.0% and none; better in 86 of 96 cases, worse in none. Four other layouts: 99.4%, 80 of 84 | strong on synthetic feeders with the stated meter precision |
| 2 | Searching all unions at a wide node is what finds the cabinets | without this search -41 and -43 points and no cabinet line, at 8 and 6 days | strong for the search. That it is exact adds little: +1.1 points [0.2, 2.5] over a greedy search of the same unions, by the fixed rule an improvement, but uneven (19 runs better, 11 worse, p = 0.20) |
| 3 | The Re-selection is needed | without it and the width price -8.6 and -6.7 points, 47 cases worse and 3 better at 8 days | strong; the price alone (p = 0.30), swaps and votes are not shown to raise accuracy |
| 4 | One day of orders adds more than one more day of data | +1.6 points [0.9, 2.3] over the same day without orders; microgrids +2.95 [1.8, 4.2]; other layouts +1.1 [0.2, 2.5] | good with microgrids; not shown on the main cases with homes (+0.2 [-0.03, 0.6]); on the other layouts one case makes more than half of it |
| 5 | Choosing the orders by the open questions matters, at equal spending | microgrids: +1.1 over random customers, +0.9 over the largest power change, +0.8 over random hours | good with microgrids, not shown with homes |
| 6 | The gain comes mainly from the identification, less from the data | 42 to 44 points over SB on the data of every rule; PROP's data add 1.4 to 3.8 points to RG, RNJ, SB and PROP | strong |
| 7 | A probing day is feasible and its cost is moderate | about 550 CNY, no limit violated; the same accuracy at a quarter of the value of evidence for 18% less | good inside the simulation; prices, offers and participation are assumed |
| 8 | A certificate is rarely wrong | 1 false of 57 after PROP's day, 1 of 61 after eight days, 0 of 33 on the real feeders, at most 2 of 38 on the other layouts (five-day start; corrected 2026-12-28, before: 2 of 45); about half of the lines are certified | fair: a local test without an error probability |
| 9 | More days repair more noise | 1.5 times the noise: 93.1% after 8 days, 99.1% after 18 | good on 32 cases, one noise level |
| 10 | It works on real feeders | 70.9 / 77.8 / 82.5% at 8 / 12 / 16 days, SB 44.5 / 45.5 / 47.5% | limited: works from 16 days by the fixed rule; better than SB on six of seven feeders (p = 0.12) |
| 11 | Several probing days help on real feeders | after three: 76.2%, against 70.9% after eight passive days, +5.3 points [-0.7, 11.1], and 72.3% without orders, +3.9 [-0.5, 7.9] | **not shown** by the fixed rule; the gain lies on two of seven feeders |

## 3. Weaknesses, most important first

1. **Real feeders.** PROP keeps 71% after eight days, where the synthetic feeders give 99%. It needs 16 days for 80%, two feeders stay below 60%, and on one feeder SB is better. The data are a cause that no search removes: every wrong tree of the tests fits the readings
   better than the truth. Whether longer searches would find better-scoring and more accurate trees is not known. One probing day gives nothing there. Three give about 5 points, not significant, for 2684 CNY; four more ordinary days give about the same. The test data are also milder than reality: a linear power flow and balanced loads,
   and three times the recorded demand, which makes the signal stronger.
2. **The exact search is worth little more than a greedy one.** Tested inside PROP on 2026-12-25 (288 runs; `experiments/node_miqp/remaining/READ_REMAINING.md`, P4.3). A greedy search of the same unions gives 98.6 / 96.5 / 94.4% at 8 / 6 / 5 days,
   PROP 99.1 / 98.0 / 95.7%, in a third of the time. By the fixed rule the exact search improves the accuracy (+1.1 points [0.2, 2.5] over the three lengths), but eight runs make most of it and a sign test does not show it. What can be claimed: the
   search of all unions is what matters; the exact search avoids a few large failures (up to 33 of 52 meters) and gives the bound that the certificate needs. The paper now says this; it must not present the MIQP itself as the source of the 41 points.
3. **Independence.** The method was designed on the cases it is tested on. This is what a confirmation repairs.
4. **Few networks.** Four main and four further synthetic layouts with 52 to 74 customers. Seeds change loads and meter errors, not the feeders. Eight layouts and seven selected real feeders do not support a statement about LV networks in general.
5. **Meter precision.** 91.7% and 76.4% at 1.5 and 2 times the voltage noise, 80.4% with cabinet cables of half the impedance (eight days).
6. **Baselines.** Park and Flynn are our reimplementations and do very poorly here (13.8% and 19.7%). They need one careful sentence each on what they were made for. SB is ours too.
7. **Probing is simulated.** Prices, offers, participation and delivery are assumptions. Orders are placed in almost every hour, and with microgrids two thirds of the money comes after the last change of leader.
8. **Exact in form, limited in time.** 58% of the hourly order problems stop at 20 s (loss found: 1.1% and 0.6% of their value). On long, noisy or real records many node MIQPs stop too, so there the result depends on the
   machine. A probing day with orders cannot be repeated exactly.

Outside the scope by decision: unbalanced phases, meshed operation, a topology that changes during the record.

## 4. Is it ready for confirmation?

**Almost.** The main effects (claims 1, 4 and 6) hold in every part of the development seeds, the measures agree (MAST, right paths, cabinet lines), and data, code and numbers can be traced (`PROVENANCE.md`). The confirmation should test only what section 2 calls strong or good. Claim 10 can be tested on the reserved real feeders, passive days only; claim 11 should not be a main test.

**What seeds 93-94 can show.** 32 cases, as large as any two of the six development seeds. We took each of the 15 pairs of development seeds as if it were the whole test:

| Comparison | Interval above 0 in | Range of the difference |
|---|---|---|
| PROP less SB, eight days | 15 of 15 pairs | +39.8 to +45.6 |
| PROP's day less the day without orders, all cases | 15 of 15 | +0.9 to +2.4 |
| the same, microgrids | 15 of 15 | +1.5 to +4.4 |
| the same, homes | 0 of 15 | -0.1 to +0.6 |
| PROP less random customers, microgrids | 15 of 15 | +0.5 to +1.5 |
| PROP less the largest power change, microgrids | 9 of 15 | +0.2 to +1.5 |
| PROP less random hours, microgrids | 9 of 15 | +0.2 to +1.5 |

This is an optimistic guide: the pairs overlap, the method was made on these seeds, and an interval over eight groups is too narrow. So claims 1 and 4 (all cases, microgrids) and the comparison with random customers can be main tests. The other two
rules should be secondary, or need more seeds.

**What must be settled before a freeze**

1. ~~The node MIQP against a greedy search of the same unions.~~ **Settled on 2026-12-25** (section 3, point 2). The wording of contribution 1 follows the rule fixed before the runs. In a confirmation the greedy version can stand beside PROP as a secondary
   baseline (32 cases at three lengths: about 15 job-hours); with 32 cases a difference of one point will hardly be shown.
2. **What exactly is frozen.** Proposed: the code of all these results (fbe496d) with its one-hour solver limits, plus the repaired step for the simple builders (`remaining/rhat_repair.py`). The repair changes nothing where the solver was right,
   but it is not yet part of the method's code. Also to be written down: when the run budget applies.
3. **The main tests and their order**, before any run. Proposed: (i) PROP less SB after eight days; (ii) PROP's day less the day without orders, all cases; (iii) the same with microgrids; (iv) PROP less random customers with microgrids. Each must have its
   interval above zero, in this order; the first that fails ends the list. Everything else is reported as secondary.
4. **The real feeders.** Use the seven reserved ones for the passive claim, or keep them. Proposed: use them, with the same rule as before (80% of the meters; better than SB on enough feeders).

Editing, no computing: the paper has 32 pages. For a submission, the main text should keep E1, E3, E4 and the real feeders, and the rest should move to the appendix. The user's order of figures puts the real feeders second; in the draft they
stand in E6.

**What a confirmation would hold** (planned, not started): 32 cases at 5, 6 and 8 days with every baseline, the probing day with and without orders, and the three matched rules, about 400 job-hours, 7 to 9 server hours, about 30 USD.
The seven reserved feeders would test the passive claim on real networks (8, 12 and 16 days; about 120 job-hours by the first seven).
