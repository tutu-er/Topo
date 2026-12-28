# PROP on real feeders, passive part: result (2026-12-23)

**18 of the 98 runs were repeated on 2026-12-24 after a solver fault; the current means are 70.9 / 77.8 / 82.5% (PROP) and 44.5 / 45.5 / 47.5% (SB), and no verdict changes. See "A solver fault" below.**

Plan, cases, measures and reading rules, fixed before the run: `PLAN_REAL_FEEDERS.md`. Run on the server from 13:37 to 17:20 UTC on
2026-12-23: 98 of 98 runs, none failed, 121 job-hours, the longest 3.7 h. Development evidence; PROP was not changed.

**Verdict by the fixed rules.** On the seven real feeders PROP **works from 16 days**: it keeps 69.3%, 77.8% and 82.5% of the meters after 8, 12
and 16 days (the rule asks for 80%). It is 25 to 34 points above SB on average, but **"better than SB" is not shown by the rule**: it is better on
six feeders and worse on one (F36), p = 0.12 over the feeders. No certified line is false. All of this is "PROP with a run budget" (35 of 42 runs).

## The registered readings

Seven feeders, two draws each (14 cases, 844 meters). MAST accuracy in %, intervals over the seven feeders.

| Days | PROP | SB | RG | RNJ | best of nine (chosen with the truth) | PROP less SB, points | feeders better / worse |
|---|---|---|---|---|---|---|---|
| 8 | **69.3** (51.9-88.2) | 44.5 | 19.3 | 27.7 | 15.4 | +24.8 (10.1 to 40.5) | 6 / 1 |
| 12 | **77.8** (60.9-94.0) | 46.1 | 18.6 | 26.9 | 15.6 | +31.8 (15.7 to 47.8) | 6 / 1 |
| 16 | **82.5** (69.1-95.1) | 48.8 | 17.9 | 30.2 | 14.6 | +33.6 (18.4 to 46.5) | 6 / 1 |

Sixteen days are better than eight: +13.2 points (4.0 to 21.3), no case worse. Against RG, RNJ and the best builder PROP is better on all seven
feeders at every length. The earlier version X240 kept 67.3, 76.9 and 81.9% on the same data (history).

| Days | Exact path | Behind junctions | F1 | Junction lines | False lines | Exact trees | Certified: true / false | Minutes a run | MIQPs stopped |
|---|---|---|---|---|---|---|---|---|---|
| 8 | 40.5% | 39.4% | 0.658 | 24/30 | 15 | 3 of 14 | 6 / 0 | 163 | 167 of 547 |
| 12 | 54.0% | 56.7% | 0.719 | 26/30 | 15 | 4 of 14 | 11 / 0 | 156 | 141 of 582 |
| 16 | 53.8% | 55.7% | 0.692 | 27/30 | 17 | 4 of 14 | 13 / 0 | 151 | 106 of 506 |

## By feeder

Meters kept at 8 / 12 / 16 days, both draws together.

| Feeder | Meters (two draws) | PROP | SB | What limits PROP |
|---|---|---|---|---|
| F83 | 102 | 102 / 102 / 102 | 68 / 68 / 68 | nothing: exact at every length |
| F101 | 100 | 97 / 100 / 100 | 42 / 38 / 43 | exact from 12 days |
| F100 | 98 | 87 / 96 / 94 | 36 / 37 / 38 | lines of 15 and 16 meters, each with one wrong meter |
| F397 | 136 | 110 / 126 / 128 | 67 / 69 / 84 | two lines with 1 to 11 meters misplaced; the noise draw decides |
| F34 | 156 | 83 / 118 / 127 | 52 / 69 / 64 | three lines of 13, 17 and 17 meters |
| F95 | 148 | 48 / 62 / 86 | 42 / 46 / 46 | three lines with little or no evidence |
| F36 | 104 | 58 / 53 / 59 | 69 / 62 / 69 | two lines of about 1.1 milliohm, no evidence at any length |

At 16 days five feeders are above 80% and F95 and F36 stay at 57-58%.

## Why accuracy is lost

**The readings prefer a wrong tree.** In none of the 31 wrong trees does the true tree score better (H), and neither does the tree of the true lines that the
data show. So even a complete search would not end at the true tree. Whether a longer search would have found a still better-scoring tree, and
whether that one would be more accurate, is not known (wording corrected 2026-12-28).
Of 1635 node MIQPs, 414 were stopped at their limit, and 35 of 42 runs had shortened limits.

**Not the meters' fixed errors.** This check was added after the results were seen (`real_feeders.py why`). The two trees, PROP's and the true
one, are scored again on other versions of the same readings. The fixed gain errors move the difference by less than 1 score unit on the seven feeders.

**The data.** The same check separates two cases, with PROP's own margin m = 4.6 as the limit:

| Days | Wrong trees | Too little information: even error-free readings favour the truth by less than m | The random noise of this record: error-free readings favour the truth by more than m |
|---|---|---|---|
| 8 | 11 | 6 | 5 |
| 12 | 10 | 6 | 4 |
| 16 | 10 | 3 | 7 |

- In meters: of 844, PROP loses 186 / 139 / 65 to the first cause after 8 / 12 / 16 days and 73 / 48 / 83 to the second. More days bring information; the
  close variants stay.
- In the second group ten other noise draws favour the truth over PROP's tree in 8 to 10 of 10 draws. So PROP's tree is one of many close variants
  that happens to fit this record's noise. With another noise draw another variant could win.
- Of the lines with evidence above m in the data, 42 of 57 are found at 16 days. Most of the other 15 are not lost as lines: a variant with some other
  meters takes their place. At 16 days 10 of the 17 false lines differ from a missing true line by one or two meters and 14 by at most five. This is why MAST
  stays high where exact paths are low.
- F36 is the clearest case of too little information: 16 days do not help.

**What this test cannot show.** The loads are balanced over the phases and the flow is linear, as PROP assumes. So it contains almost no model
mismatch. The flow of each phase is outside the scope of the method (the user, 2026-12-24), so no test of it follows.

## FIEEE, shown apart

| Days | PROP | SB | RG | RNJ | best of nine |
|---|---|---|---|---|---|
| 8 | 46.4 | 20.9 | 8.2 | 17.3 | 65.5 |
| 12 | 50.9 | 35.5 | 9.1 | 20.0 | 70.0 |
| 16 | 57.3 | 47.3 | 8.2 | 20.0 | 76.4 |

The feeder has 50 nested lines, many of a few metres. PROP leaves out most lines that the data do not show and adds almost none that are false (1, 2, 1). A
builder that joins everything keeps more meters, but with 63, 50 and 34 false lines, and it is chosen with the truth. PROP's MIQPs were all proved, so
no time limit is behind this; it is the line price and the missing information. (Proved node problems do not prove the whole tree.)

## Predictions

Right: 65-80% at 8 days; above 80% at 12 or 16; F36 below 60% everywhere; F95 weakest at 8 days; the best builder ahead on FIEEE. Wrong: "better
than SB at every length", because F36 goes the other way at every length.

## What follows

- The paper may say: on seven selected real feeders with balanced loads, PROP keeps 82% of the meters after 16 days, and 69% after 8. It may
  not say that PROP is better than SB there without the count of feeders.
- The probing day on these feeders goes ahead (`remaining/PLAN_REMAINING.md`, P1.1): most feeders pass 80%, and the cost is 240 job-h.
- Real feeders need more days than the synthetic layouts (99.1% after 8 days): some of their lines are near 1 milliohm and carry few meters.

## A solver fault found after this reading

On nine of the 42 data sets (F34 at every length, F95 at 8 days, F83 draw 1 at 12 days) the solver gave the simple builders a wrong input without saying so
(`NOTE_RHAT.md`). RNJ, RG and the best builder there, and the first trees of SB and PROP, rest on it. The scores, the certificates and the causes above
do not. The numbers above are those of the runs as made on 2026-12-23.

**Repeated on 2026-12-24 (the user: "Repair and repeat").** The 18 touched runs (group RFR, PROP and SB, 34 job-h) ran again with the repaired step; the same data, settings and commit. The other 80 rows are unchanged.
These are the numbers that count, and the paper has them.

| Days | PROP before | PROP now | SB before | SB now | PROP less SB now | feeders better / worse |
|---|---|---|---|---|---|---|
| 8 | 69.3 | **70.9** (55.0-88.3) | 44.5 | 44.5 | +26.3 (12.6 to 40.5) | 6 / 1 |
| 12 | 77.8 | **77.8** (60.9-94.0) | 46.1 | 45.5 | +32.3 (16.2 to 48.2) | 6 / 1 |
| 16 | 82.5 | **82.5** (69.1-95.1) | 48.8 | 47.5 | +35.0 (19.0 to 47.9) | 6 / 1 |

- **Every registered word is the same**: PROP works from 16 days; "better than SB" is not shown by the rule (p = 0.12 over the feeders); no certified line is false (9, 11 and 13 true ones).
- PROP's tree changed in three of its nine repeated runs, all at 8 days: F34 draw 1 (41 to 44 of 78 meters), F95 draw 0 (24 to 34 of 74) and F95 draw 1 (24 and 24, another tree with a score 4.6 units worse). SB's tree changed in six of
  nine: from 21 to 14, 37 to 32 and 32 to 24 meters at worst, 32 to 39 at best. F83 stays exact.
- So PROP hardly depends on this input: in six runs a better set of candidates led to the same tree. Three trees changed, and one of them for the worse; PROP's run budget counts wall time, so not all of this must come from the repair.
- The causes were computed again for the repeated runs (one unchanged run as a control: equal to the last digit). The counts of the table above are the same: 15 trees with too little information, 16 with random noise. In
  meters at 8 days 176 and 70 (before 186 and 73).
- Prediction: right (PROP's means move by less than 2 points, SB's by less than 3, no word changes, F83 exact).
- Rows: `runs_mirror/RF_repaired` (kept off the public branch); the old ones stay in `runs_mirror/RF`.

## Checks

- 98 of 98 rows with the planned data, settings and commit; both gate runs returned PROP's stored trees; md5 of the rows equal on both machines (767444ba).
- MAST was counted again by separate code: equal in all twelve sets of trees (PROP and SB, three lengths, both parts).
- Every false junction line was tested for a certificate: none is certified.
- RNJ's trees were computed again with the registered tolerance (0.40) before any was read; RG's came out as stored in all 48 cases.
- Rows: `runs_mirror/RF` (kept off the public branch).
