# Plan: PROP on real feeders with their own loads

Written 2026-12-23 (UTC), before any PROP run on these cases. **Status: approved by the user on 2026-12-23
("Yes, run it"); launched 13:37 UTC, runner at 096a4976. The text below is as approved.**

Development evidence only. PROP, its code and its settings stay as they are. No probing day in this part, no freeze, no tag,
no seeds 93-94. The seven reserved feeders are not read. This is the passive part of P1.4, row 3 of
`paper/MISSING_EXPERIMENTS.md`.

## 1. Questions

1. How accurate is PROP on real feeder layouts with their own customers after 8, 12 and 16 passive days?
2. Is it better there than SB and the other baselines?
3. Where it is wrong: do the data prefer a wrong tree, or did the search miss the true one?

## 2. Cases

| | Feeders | Meters | Loads | Cases |
|---|---|---|---|---|
| main | F397, F34, F95, F83, F36, F100, F101 of the Non-Synthetic European LV Test System | 49-78 | each customer's own hourly profile | 14 (two draws each) |
| apart | FIEEE, the IEEE European LV Test Feeder | 55 | drawn from the pool, as it has no hourly data here | 2 |

- Real: the layout, cable types and lengths, the customers and their hourly profiles.
- Assumed, as in E15 (the user, 2026-12-06): loads times 3 and capped at the fuse, service cables of 15-25 milliohm, power
  factors 0.90-0.99, the study's meter errors, and **every load balanced over three phases**. Lines below 1 milliohm are not
  counted as lines.
- Lengths 8, 12 and 16 days, nested: a case keeps its start, and the shorter records are the first days of the longer. The
  start day is drawn so that 16 days fit in the 20 days of data. All seeds are 81.
- FIEEE has 50 nested lines, many of them a few metres long. An earlier version did badly there. It is shown apart and has no reading.

**Changes to P1.4 as it was listed.** (a) 12 and 16 days are added and 5 and 6 days left out. The earlier version X240 kept 67%,
77% and 82% of the meters at 8, 12 and 16 days, so the open question is how many days a real feeder needs. (b) The
probing day is moved to a second part (section 8), to be decided after this one.

**The seven feeders are not a random sample.** They were chosen in December because they have cabinet lines and 49-78 customers.
X240 has run on them, and its errors were studied. PROP was not tuned on them. Two draws of one feeder share most of their days,
so the evidence is seven feeders, not fourteen cases.

## 3. Arms

- **PROP** (main_cases arm WGT), with the run budget of the robustness test: 3600 s for a node MIQP until the run is 2 h old, 240 s
  until 3 h, then 60 s. Nothing else changes. Each row counts the solves it shortened. On these feeders many runs will reach 2 h, so
  the result will very probably carry the label "PROP with a run budget" (section 7).
- **SB**, the strongest baseline.
- **RG and RNJ** with the paper's 8-day tolerances (0.32 and 0.40, tuned on seeds 81-83 of the main cases), also at 12 and 16 days.
  *Corrected 2026-12-23 14:36 UTC, before any RNJ result of this test was read:* the runs were launched with 0.24 for RNJ, the choice of the
  first tolerance grid; the paper and the registered file (`P1tune/builder_tol_P1.json`) have 0.40, from the extended grid. Only RNJ's
  trees use this value. They are computed again on the same data (`real_feeders.py tuned`, seconds a case); RG must come out as stored.
- **Best of nine builders**, chosen for each case with the truth.

X240's stored trees are printed beside them as history. They used another penalty and other limits and are not in the comparison.

## 4. Checks

Code: `diagnostics/real_feeders.py`, started by `P3/real_feeders.sh`; the method is the clean checkout at fbe496d. Rows: `~/runs/RF`.

1. Preflight: md5 of the inputs, commit, Gurobi 13.0.0, the two data sets, disk, 110 GB of free memory, an empty box. All 48 data
   sets are rebuilt and must equal the ones prepared on the PC.
2. Gate: two main cases (A1_0 and M1_0, seed 81) must return PROP's stored trees. If not, the script ends its own runs.
3. Every row: start, days, penalty, commit and three-phase loads as intended. Any problem stops new runs. Accuracy is not looked at.
4. No new run starts 12 h after the launch. A failed run is repeated once; if it fails again it counts as zero meters and is named.

Done on the PC on 2026-12-23:
- The 42 cases of the seven feeders equal the stored E15 records, field by field. No earlier record exists for FIEEE at these starts.
- The reader gives 67.3%, 76.9% and 81.9% for X240's stored trees, the values recorded in December.
- The runner's logic was tested with a fake solver: a wrong gate tree ends the script; a failed run stops new ones and is
  repeated after a restart; 98 of 98 runs finish.
- The linear power flow of these cases differs from the exact one by at most 3e-5 (rms, between meters) against a meter noise of 5e-4.
  A separate test with the exact flow is not needed.
- Real solves: see section 7.

## 5. Measures

As in the paper: MAST accuracy first, then exact paths, paths behind junctions, F1, junction lines found, false lines, then
certificates (true and false). Differences are paired by case. Intervals are 95% bootstrap intervals over the seven feeders, with
two-sided sign tests over the feeders.

Certificates are counted for lines that hold at least two other lines of the tree, true and false alike, since only such false
lines are tested. On these feeders a true junction line can hold fewer; the certified ones of any kind are printed beside, outside the rule.

For every tree that is not exact: does the true tree have a lower H? If yes, the search missed it; if no, the data prefer a wrong
tree. For every true line: its evidence (how much H rises when the line is taken out of the true tree), and whether it was found.
The true lines with positive evidence, as a tree, show roughly what the data allow. Solver check: MIQPs proved and stopped, and
runs with shortened limits.

## 6. Reading rules, fixed now

On the 14 cases of the seven feeders:

- **works at 8 days**: MAST at least 80% at 8 days;
- **works from 12 (or 16) days**: below 80% at 8 days, at least 80% at 12 (or 16);
- **does not reach 80% in 16 days**: otherwise.
- **better than SB** at a length: the interval of PROP minus SB lies above zero, more feeders are better than worse, and p < 0.05 over
  the feeders. With seven feeders this needs six better and none worse.
- **certificates stay reliable**: no false certified line, or at most 5% of all certified lines.

What follows for the paper: Section E6 gets the numbers whatever they are. "Works on real feeder layouts" is written only with the
length that reached 80%, with the words "seven selected feeders, balanced loads". FIEEE is reported as a difficult case. No result
here changes the method; a change would need the user's decision.

## 7. Expected results and cost

Earlier version X240 on the same 14 cases (history, not evidence for PROP), MAST at 8 / 12 / 16 days: X240 67.3 / 76.9 / 81.9%, SB
44.5 / 46.1 / 48.8%, best builder 15.4 / 15.6 / 14.6%.

What the data of these cases show after 8 days, computed on the PC with the truth and without a search (the true lines with
positive evidence, as a tree; two draws):

| | F397 | F34 | F95 | F83 | F36 | F100 | F101 | pooled |
|---|---|---|---|---|---|---|---|---|
| true lines, of them with positive evidence | 3: 3, 3 | 7: 7, 6 | 7: 4, 4 | 2: 2, 2 | 5: 3, 3 | 5: 4, 4 | 5: 5, 5 | |
| meters such a tree keeps | 68, 68 of 68 | 78, 62 of 78 | 24, 24 of 74 | 51, 51 of 51 | 30, 30 of 52 | 48, 48 of 49 | 50, 50 of 50 | 682 of 844 (80.8%) |

So about 80% is a rough guide to what eight days allow, and F95 and F36 are the hard ones. Their five lines without evidence are the
five of 1.04 to 1.13 milliohm; every other line of the two has 2.4 milliohm or more. On F36 these lines stay without evidence at 12 and 16
days too, so more days of this kind will probably not show them.

Prediction: PROP keeps 65 to 80% at 8 days and passes 80% at 12 or 16; it is better than SB at every length; F36 stays below 60% at
every length and F95 is the weakest at 8 days; on FIEEE the best builder keeps more meters than PROP.

Cost, simulated from the logged node MIQPs of X240 on the 42 cases (240 s limit; 512 of 1316 stopped there) under PROP's run budget.
The range is for stopped MIQPs that need 900 s, or never finish:

| Runs | Job-h | Longest run |
|---|---|---|
| PROP, seven feeders (42) | 95-120 | 3.4-3.6 h |
| PROP, FIEEE (6) and the gate (2) | up to 20 | up to 3.6 h |
| SB with RG and RNJ (48) | about 10 | 0.3 h |
| together (98) | 105-150 | |

With 50 workers all PROP runs start at once, so the server time is that of the longest run: about 4 to 5.5 h with start, checks and
copying, 14 to 19 USD at 3.44 USD an hour. PROP's search differs from X240's, so the estimate can be wrong; the longest run of the
robustness test under the same budget took 4.3 h. Memory: building the models of all PROP runs at once needs about 72 GB, the largest one
4.4 GB; the server has 123 GB.

With at least 28 of 42 runs older than 2 h in this simulation, the label "PROP with a run budget" is almost certain.

Real solves through the runner on the PC (2026-12-23), FIEEE, draw 0, 8 days, both without a failure:

| | Time | Meters kept (55) | True lines found (50) | False lines | Node MIQPs stopped |
|---|---|---|---|---|---|
| PROP | 14 min | 29 (52.7%) | 24 | 0 | 0 of 9 |
| SB | 14 min | 16 (29.1%) | 13 | 1 | 0 of 2 |
| best builder | | 37 (67.3%) | 24 | 29 | |

This is one case of the feeder without a reading, seen after the rules and predictions above were written; they were not changed. The true
tree has a higher H than PROP's (5556 against 5426), so there the data prefer the wrong tree. FIEEE's PROP runs are thus
probably short, and the total nearer the lower end. No PROP result exists yet on the seven feeders.

## 8. Second part, not prepared: one probing day

6 + 0 against 5 + 1, and the same day without orders (NOORD), on the 14 cases. With X240 the probing day gained 1.0 point over one more
passive day on these feeders. The questions of the day were small changes of the start tree, and the missing lines were not among them. If
PROP's passive trees miss few visible lines, a probing day has little left to find.

A chain (start, day, day end) took 3 h on the easiest feeder with 240 s limits, so 6 to 12 h are likely on the large ones, about 20 to 40
USD. The scripts exist for the 240 s version only and would need PROP's limits and the run budget. I would decide after part one.
