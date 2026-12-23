# Plan: PROP under more noise, other cabinet cables and other layouts

Written 2026-12-23 (UTC), before any run. **Status: approved by the user on 2026-12-23 ("Run all 96 cases"); launched 03:30 UTC
with seeds 81-86, runner at 537655f3. The text below is as approved. Result: `READ_ROBUSTNESS.md`.**

Development evidence only. PROP, its code and its settings stay as they are. No probing day, no freeze, no tag, no
seeds 93-94, no real feeder. This is row 2 and the first part of row 4 of `paper/MISSING_EXPERIMENTS.md`.

## 1. Questions

1. How much of PROP's accuracy after eight passive days is lost when the voltage readings are noisier, or when the cabinet
   cables have a lower or higher impedance?
2. Is PROP still better than SB, the strongest baseline, under these conditions?
3. Does PROP itself (3600 s limits) reach on four other layouts what its 240 s version reached?

## 2. Conditions

| Name | What changes in the simulated data | Cases |
|---|---|---|
| normal | nothing; the stored rows of PROP and SB (`d8_E2P_s8186.jsonl` 3bd92a65, `d8_SBP2_s8186.jsonl` acc3b02c) | 96 |
| noise15 | the hourly noise of every voltage reading times 1.5 (0.05% to 0.075%) | 96 |
| noise20 | the same, times 2 (0.10%, 0.23 V at 230 V) | 96 |
| cable05 | true resistance and reactance of the cabinet cables times 0.5 (2.5 to 1.25 milliohm) | 72 |
| cable20 | the same, times 2 (5 milliohm) | 72 |
| other | normal data on the layouts A2s, A1b, A2s3, A2p2 (homes); PROP only | 48 |

- The cases are the 96 development cases (eight layouts, seeds 81-86, two draws). Each condition uses the same loads and the
  same noise draws as the normal one, so every comparison is paired.
- N0 and M0 have no cabinet cable, so the cable conditions leave them unchanged; they are not run and not counted there.
- PROP is given no cable data in any condition. It estimates all impedances. The cable conditions therefore test a weaker or
  stronger signal, **not** wrong input data.
- Only the voltage noise is scaled. The noise of P and Q has no visible effect here: through the true cables it moves
  a voltage drop by less than 1% of what the voltage noise does (standard deviations 1e-5 against 1e-3; four cases checked).
  The fixed gain errors of the meters stay as they are.
- Arms: PROP (main_cases arm WGT) and SB. The best of the nine builders, chosen per case with the truth, is read from the
  same rows. The tuned RNJ and RG are not run: they are below SB at the normal condition.

**Two changes from the outline given to the user on 2026-12-23.** (a) Noise times 1.5 and 2 instead of 2 and 4. At 4 times
an earlier version (X240, seed 81) kept 35% of the meters and SB 31%, and more than half of its node MIQPs stopped: the
answer is known and the runs are the most expensive ones. (b) All 96 cases instead of 32 (section 7 says why).

## 3. The run budget

PROP allows 3600 s for each node MIQP. At the normal condition few need it. With twice the noise the earlier version
stopped 283 of 1113 node MIQPs at 240 s on seed 81, up to 97 in one case, so a run with 3600 s each could take
days. Every run here has this budget, by the age of the run:

- until 2 h: 3600 s per node MIQP (PROP unchanged);
- from 2 h to 3 h: 240 s;
- after 3 h: 60 s.

Nothing else changes. The longest of PROP's 96 runs at the normal condition took 1.5 h, so there the budget changes nothing
and the stored rows are valid as they are. A run whose limits were shortened is marked, and their number is reported with
each result. If they are more than a quarter of a condition's runs, the condition is labelled "PROP with a run budget".

## 4. Stages and checks

Code: `diagnostics/robustness.py`, started by `P3/robustness.sh`; the method's code is the clean checkout at fbe496d
(`~/Topo_P1M`, read only). Rows: `~/runs/ROB`. The stored rows go in reduced as `base.jsonl` (md5 bb8bfa3b).

1. Preflight: md5 of the inputs, commit, Gurobi 13.0.0, seeds, disk, an empty box.
2. **Seed 81 first**: its 112 runs, and four repeats at the normal condition (A1_0 and M1_0, both arms).
3. Gate, when all short runs of seed 81 are in (repeats, SB, cable20): no failure; the repeats return the stored trees; every row
   has the intended noise, cables, days, penalty and commit. Accuracy is not looked at. In every run the powers must
   equal the normal ones and the voltage noise must be the normal draws, scaled.
4. If the gate passes, seeds 82-86 and the other layouts follow while the long runs of seed 81 finish. The same checks go on;
   any problem stops new runs.
5. No new run starts 12 h after the launch. A condition that is then incomplete is reported on its finished cases, without a
   reading.
6. The false cabinet lines of PROP's trees are certified in the same way as its found lines, here and for the normal rows.

A failed run is repeated once by restarting the script; if it fails again it counts as zero meters and is named.

## 5. Measures

MAST accuracy first (pooled over the cases, A and M separately and together), then exact paths, paths behind cabinets, F1,
cabinet lines found, false lines. Then certificates (true and false). Differences are paired by case; intervals are 95%
bootstrap intervals over the 24 groups of equal seed and size (18 for the cable conditions and for the other layouts), with
two-sided sign tests over the groups, as in the paper.

For every tree that is not exact: does the true tree have a lower H than the tree found? If yes, the search missed it; if no, the
data prefer a wrong tree. Solver check: MIQPs proved and stopped, and how many stopped with a gap above m = 4.6.

## 6. Reading rules, fixed now

For each of noise15, noise20, cable05, cable20, for A, M and A + M (A + M decides the paper's sentence):

- **holds**: MAST at least 80%, and the lower end of the interval of the loss is not below -2 points;
- **degrades**: MAST at least 80%, but not "holds";
- **fails**: MAST below 80%.
- **better than SB**: the interval of PROP minus SB lies above zero, more groups are better than worse, and p < 0.05 over the groups.
- **certificates stay reliable**: no false certified cabinet line, or one that is at most 5% of all certified lines.

For the other layouts: "holds" if the lower end of PROP's own interval is at least 97%, "fails" below 80%, else "degrades". Also
reported: on how many cases the tree equals the 240 s version's.

What follows for the paper: "robust" is written only for conditions that hold. For the others the text gives the loss in points
and says whether PROP is still better than SB. A condition that fails goes into the limitations. The PROP row replaces the 240 s row for
the other layouts whatever it shows. No result here changes the method; a change would need the user's decision.

## 7. Expected results and cost

Earlier version X240, seed 81, 16 cases (older data for the noise rows; not evidence for PROP), MAST A / M:

| | normal | noise x2 | noise x4 | cables x0.5 | cables x2 |
|---|---|---|---|---|---|
| X240 | 99.8 / 94.3 | 85.8 / 66.0 | 40.1 / 30.5 | 82.1 / 77.3 | 99.8 / 98.5 |
| SB | 64.4 / 59.4 | 50.7 / 44.7 | 34.2 / 27.8 | 53.8 / 53.1 | 71.9 / 68.7 |

Prediction: cable20 and the other layouts hold; noise20 fails or nearly fails; cable05 is close to 80%; noise15 lies between normal and
noise20; PROP stays better than SB in every condition.

Cost, simulated from the solve times of these earlier runs under the budget (60 workers, 3.44 USD an hour; the range is for unproved
MIQPs that need 900 s, or never finish):

| Cases | Runs | Job-h | Server hours | USD |
|---|---|---|---|---|
| seeds 81-82 | 276 | 146-190 | 5.6-6.4 | 20-23 |
| seeds 81-83 | 388 | 212-277 | 5.6-6.4 | 20-23 |
| **seeds 81-86 (planned)** | 724 | 409-539 | 7.1-9.6 | 25-34 |

The time of a small run is set by its longest cases (74 meters at noise20, about 5 h each), while most of the server would idle. All 96
cases keep it busy (about 95%), give the 24 groups of the paper's other tables, and cost 5 to 11 USD more. PROP's
search differs from X240's, so the estimate can be wrong by half.

## 8. What this cannot show

- One change at a time, eight passive days only. Nothing about probing days under noise.
- Voltage noise that is independent from hour to hour. No drift, no missing or wrongly timed readings, no meter outside its class.
- Balanced, radial feeders of the same simulator. Unbalance and real feeders are not covered.
- The four other layouts have homes only.
