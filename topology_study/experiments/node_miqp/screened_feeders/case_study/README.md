# Two real-feeder case studies: F101 and F34, scenario 0, load x 3

**Selected illustrative cases, based on real feeder topologies and scaled historical load profiles.** Chosen by the user on 2026-12-28 (UTC), after the results were known. No run was made for this package: it organises and checks the stored runs of study X3M. Longer tests of the same two cases are in `../RESULTS_LONG.md` (2026-12-28); they are not part of this package. In short: on F101 one more ordinary day gives what the orders gave (92.3% at 7 days), on F34 the gain from the orders stays and grows (96.7% after five days with orders).

| | here |
|---|---|
| comparison table | [table.md](table.md), [table.tex](table.tex) |
| topology figure (F101) | [figures/f101_topology.pdf](figures/f101_topology.pdf), [.png](figures/f101_topology.png) |
| text, table and figure for a paper | [case_study.tex](case_study.tex) (the paper itself is not changed) |
| every setting, read from the code | [settings.json](settings.json) |
| code of this package | [case_study.py](case_study.py), [run.sh](run.sh); trees, certificates and solver counts are read by [../stored.py](../stored.py), as in every table of the study; the definition of a certificate count is [../../certificates/certificates.py](../../certificates/certificates.py) |
| SHA-256 of every file of the six runs; of every file made here | [runs.sha256](runs.sha256); [package.sha256](package.sha256) |

## Result

MAST accuracy, % (customers kept). 5+0: five passive days. NOORD 5+1: a sixth day without orders. PROP 5+1: the same sixth day with orders.

| feeder | PROP 5+0 | NOORD 5+1 | PROP 5+1 | gain of the orders, points |
|---|---:|---:|---:|---:|
| F101, 39 customers | 51.3 (20) | 51.3 (20) | 89.7 (35) | **+38.5** |
| F34, 61 customers | 59.0 (36) | 59.0 (36) | 73.8 (45) | **+14.8** |

- **F101: one line makes the difference.** Line A feeds 38 of the 39 customers and joins the two main branches. Without it only one branch counts. PROP finds it, the other two do not. PROP is not better everywhere: it leaves customers 33 and 38 of line D at the wrong
  junction, while NOORD has line D right. Customers 23 and 28 are at the wrong junction in all three.
- **F34: fuller groups, no further exact line.** All three find the same 4 of 7 lines. With orders PROP places 9 instead of 6 of the 11 customers of line F, and 7 of the 12 of line D, of which the others find nothing. The certificates are the same: lines A and B in all three trees, 2 correct and 0 wrong. With orders line C passes the test too, but it holds
  fewer than two lines of the found tree, so PROP does not certify it.

**Three statements about a line, kept apart here.** *Identified*: the found tree has the true line with exactly its customers. *Supported*: the true tree's score gets worse without the line, by the amount given. *Certified*: the method's own claim, made without the truth, for a junction
line of its *found* tree (one that holds two or more lines of that tree) that beats every tested alternative by the margin of 4.6. Only the last is a claim that a user of the method would see. Support above 4.6 is not a certificate, and an identified line may have little support.

## What these cases are not

- **Not typical.** At load x 3, scenario 0 has the largest gain on both feeders. All 12 pairs at this load gain +5.4 points on average (6 better, 1 worse, 5 equal), and +2.2 without F101_0. The other three scenarios of F101 and F34 gain +1.1 on average.
- **Not the recorded load.** The recorded loads of these feeders are small. At the recorded load the orders gave +1.2 points on four feeders, which is not shown to differ from zero.
- **Not a field measurement.** Networks and hourly load profiles are recorded. Resources, cables to the customers, meter errors, power factors and the variation within an hour are simulated.
- **Development evidence:** seed 81, development feeders. No independent confirmation.

## Model

**Data.** Non-Synthetic European Low Voltage Test System (Koirala, Suarez-Ramon, Mohamed, Arboleya, IJEPES 118 (2020) 105712; doi 10.17632/685vgp64sm.1, CC BY 4.0). F101 is its feeder 48_4, F34 its feeder 37_1. PV: PVGIS, Oviedo, 2019.

**Screening**, the same rule for every feeder, fixed before any run:

- A customer is kept if the recorded demand has a mean of at least 0.05 kW over the first 120 hours (1.2 kWh a day). F101: 39 of 50 kept, with 97.7% of the energy. F34: 61 of 78, 98.1%.
- The power of the others is taken out of the simulation, so nothing is unmetered.
- The network is derived again from the customers left: unloaded spurs go, series paths become one line, and lines below 0.5 milliohm are left out of the network and of the truth. F101 has 5 true lines, F34 has 7.

**Load and readings.** Recorded hourly demand x 3, with 4% variation between quarter-hours, cut at the main fuse (14.5 kW a phase; it acts on F34 only: 2 to 3 customers, 1.2% of the energy). Power factor 0.90 to 0.99. Balanced LinDistFlow. Hourly readings with noise
(voltage 0.05%, power 0.5%) and fixed gain errors (0.05%; 0.3%, 0.2% at the feeder head).

**M-Adaptive resources**, an assumption, not a survey:

| | setting |
|---|---|
| which customers | each with probability 0.6 (scenario 0: 25 of 39 on F101, 44 of 61 on F34) |
| scale | s = min(1, 3 E / 13.7655), E the recorded kWh a day over the first five days |
| PV; battery | s x (2 to 4) kWp; s x (3 to 6) kW for 4 hours |
| control | self-consumption, half charge at the start, unity power factor, contracted import 14.5 kW |
| orders | 4 sizes each way, at least 0.01 kW, 1.2 CNY/kWh up and 4.0 down, at most 12 customers an hour |
| cap of an hour | 25% of the mean gross demand of the five days: 11.0 kW on F101, 22.2 kW on F34 |

Scenario 0 is physical draw 0 (noise, cables, power factors) with resource configuration 0.

## Solver configuration

| part | setting |
|---|---|
| solver | Gurobi 13.0.0, one thread, relative gap 1e-4 |
| tree searches (start and end of the day) | arm `WGT` (PROP), penalty P2. A node problem has 3600 s until the run is 2 h old, 240 s until 3 h, then 60 s |
| end of the day | two searches, from new trees and from the final hourly Leader; the lower score is the result |
| search inside the day | arm `VAL0`, 240 s a node problem |
| hourly orders | 20 s, relative gap 1% |
| questions and certificates | 60 s a node problem |
| builders' R-hat | each answer checked against the solver's objective, solved again where it does not fit (`remaining/rhat_repair.py`) |

NOORD and PROP have the same start tree, demand, noise and end; only the orders differ.

## Limitations to keep with the results

1. **F101's gain rests on a small difference in score.** Line A is *identified* by PROP only. Its *support*, what the true tree's score gets worse by without it, is 1.1 with orders, 0.2 without and 0.3 after five days; the method's margin for a decision is 4.6. It is *certified* in
   no run. In the last searches the line was worth 1.08 to 1.18 with orders, more than the price of choosing it (0.55 at a node of three branches), and was kept. Without orders it was worth 0.32 to 0.63, each time less than its price then (0.55, or 1.15 at four branches), and was refused. Other
   noise could turn this.
2. **On F101, line A comes from the searches after the last hour, not from the hourly Leader.** The day's log names the Leader after each of the 24 hourly updates, but it stores no trees. On both days of F101 it names, every time, the tree that the questions were built from, and no questions
   were built again. By the rule of the code that tree is then still the start tree, and the stored final Leader is indeed the start tree: 20 of 39 customers, no line A. So in none of the 24 logged updates did a tree with line A lead. None of the day's 175 questions asked for line A as a new line either. The final
   Leader's score is 0.24 worse than NOORD's reported tree and 2.00 worse than PROP's. On the day without orders the day's own end, whose settings charge no price at a node of three branches, built a new tree: the reported one plus line A. It keeps 37 of 39 and its score is 0.14 *better* than the
   reported tree's. The last searches, with PROP's price, refuse the line. The reported result is their tree, as for every case. On F34 the final Leader is the reported tree without orders. With orders questions were built again at hours 2 and 15; which trees led in between is not stored. The final
   Leader keeps the same 45 customers as the result, with a score 7.2 worse ([table.md](table.md), "The trees of the sixth day").
3. **Two tree searches of NOORD on F101 stopped at their limit; whether this changed its result is not known.** They are 2 of its 47 problems, stopped at 240 s with gaps of 23 and 36 score units, both in the search from the Leader. The reported tree does not rest on them: the search from new trees had all
   its problems proved and ended at the same tree. But with more time the search from the Leader could have ended at another tree with a lower score, and that tree would then be the result. The other tree searches of the two cases have every problem proved. Problems with another purpose are counted
   apart. One of the question problems after each 5+0 search stopped at 60 s, which can change what the day asks; both days of a case begin with the same questions. One of the three certificate problems of F34's 5+0 stopped too; that can only withhold a certificate, because its bound must pass the margin.
4. **Proved problems are not a proved tree.** Each step is solved to optimality; the sequence of steps can still end at a tree that is not the best.
5. **The orders are good, not proved best.** All 24 hourly order problems of both PROP days stopped at 20 s (gap to the bound: median 271% on F101 and 2662% on F34, largest 5622% and 4946%).
6. **A new run may differ.** These 20 s are wall time, so another machine can find other orders. The stored runs are the reference; everything after them is exact.
7. **The readings favour the wrong groups that remain.** Every found tree scores better than the true tree (by 3 to 10). So the true tree is not the best-scoring one, and even a complete search would not end at it. Whether another tree, better in score, is closer to the truth is not known. Line G of F34 cannot be seen in the readings (its score is that of its own penalty).

## Reproduce

**From the stored runs** (about a minute, no search):

```bash
export CODE=<checkout of branch exp/edp_screened_20261226>  PIPE=<run archive>  CASES=<kept cases.json>  PY=<python with gurobipy 13.0.0>
bash run.sh check         # the default; writes nothing
bash run.sh accept        # only after a deliberate change of case_study.py
bash run.sh build FOLDER  # everything in a new folder
```

- `check` first compares every file of the six runs with the checksums that the server wrote. A file that is missing, changed or not on the list stops it. Then it makes the settings, cases, tables and figure in a temporary folder and compares each with this one, byte for byte.
- `accept` does the same, prints what differs, and replaces files only if every check of the new ones passes. It then writes `package.sha256`.
- The readings of each run are made again from the code, and the stored trees must get the stored scores: the Leader, the day's own end and the result, each with its own score.
- The two cases' trees and run files are per-case data. They are kept in the local run archive (`case_study_F101_F34`), not in this repository; their checksums are in `runs.sha256` and `package.sha256`.

**From the beginning** (about 14 hours of one core for both cases). Code: commit `eb22a6ac` of `exp/edp_screened_20261226`; data in `data/` of that checkout. With the `PYTHONPATH` of `run.sh`, `PTID_PENALTY=p2`, `PIPE_REPAIR=1`, `PIPE_COMMIT=eb22a6aceee341a31f6636486c6f219cc11bdff9`, one thread, and `PTID_ETA_HOURS` **not** set (the tools set it themselves):

```bash
C=main_edp_feeder_F101S3M_0_n39_s81        # F34: main_edp_feeder_F34S3M_0_n61_s81
mkdir -p start_F101S3M_0 noord_F101S3M_0 proposed_F101S3M_0
python -B ../x3m_job.py start start_F101S3M_0 $C
python -B ../x3m_job.py day noord_F101S3M_0 $C --kind noord --start start_F101S3M_0/start.jsonl
python -B ../x3m_job.py day proposed_F101S3M_0 $C --kind proposed --start start_F101S3M_0/start.jsonl
```

## The other results, kept for reference

| study | where |
|---|---|
| all 12 pairs at load x 3 (F101, F34, F95) | [PLAN_X3M.md](../PLAN_X3M.md), [RESULTS_X3M.md](../RESULTS_X3M.md), [RESULTS_X3M_AUDIT.md](../RESULTS_X3M_AUDIT.md) |
| 8 pairs at load x 2 (F101, F34) | [PLAN_X2M.md](../PLAN_X2M.md), [RESULTS_X2M.md](../RESULTS_X2M.md) |
| seven screened feeders at the recorded load | [PLAN_SF.md](../PLAN_SF.md), [REPORT_SF.md](../REPORT_SF.md) and its `RESULTS_*` files |
| the first real-feeder test and its diagnosis | [../../real_feeders/](../../real_feeders/) |

## Corrected on 2026-12-28 after two code reviews

No run was made again, and no accuracy, table 1 or figure changed. All numbers come from the stored runs.

| | before | now |
|---|---|---|
| limitation 2: the "leading tree of the last hour" of NOORD on F101 | 37 of 39 customers, with line A, score 0.14 better than the result. This was the tree of the day's own end (`logged`), not the Leader | the final hourly Leader (`L0`): 20 of 39, no line A, score 0.24 worse. The other tree is reported under its own name |
| price that refused line A | "here 0.55" | 0.55 at three branches, 1.15 at four |
| wrong certificates of the 5+0 trees | only false lines of more than half the customers were tested | every false junction line; the count stays 0 |
| correct certificates | in some tables of X3M, X2M and LONG "correct less wrong", which takes the wrong ones off twice. No number was changed by it, because none is wrong | correct and wrong apart |
| stopped problems of a 5+0 search | tree searches and question problems together: 1 of 29 (F101), 1 of 55 (F34) | tree searches 0 of 24 and 0 of 47; questions 1 of 5 and 1 of 8 |
| median gap of the hourly orders | the upper of the two middle values in `cases.json`: 287%, 2732% | 271%, 2662% |
| correct certificates (second review) | every true junction line of the *true* tree that is found and passes the test: F34 with orders 3 (A, B, C) | only junction lines of the *found* tree, for correct and wrong alike: 2 (A, B). F101 and the other two trees of F34 keep their numbers |
| limitation 2: the hourly history of the Leader (second review) | "the hourly Leader never had line A" | what the log holds: names, no trees; now a table in [table.md](table.md) |
| limitations 3 and 7: solver time (second review) | the two stopped problems "did not decide the result"; "more solver time would not repair" the wrong groups | the reported tree does not rest on them, but a better one is not excluded; the true tree is not the best-scoring one |
| `run.sh` | wrote over the package, then checked; 14 run files had checksums, and a file without one passed | makes everything in a temporary folder and compares first; all files of the six runs have one |
