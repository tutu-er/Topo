# Plan: what limits PROP on real feeders (RF0 to RF4)

Registered 2026-12-25 (UTC), before any result of this programme was computed. Asked for by the user on 2026-12-25 ("Revised real-feeder experimental
programme"). Development evidence only. PROP, its settings and its code (fbe496d) do not change. No paper work, no freeze or tag, no confirmation, no greedy
comparison, no synthetic reruns; seeds 93-94 and the seven reserved feeders are not touched.

**Question.** Where PROP is wrong on a real feeder: do the measurements say too little, does the score prefer a wrong tree, or did the search miss a better one?

**Already known when this was written** (`P3/READ_REAL_FEEDERS.md`): MAST 70.9 / 77.8 / 82.5% at 8 / 12 / 16 days; in none of the 31 wrong trees does the *whole* true tree score better;
15 trees with too little information, 16 lost to the random noise of the record. New here: single errors instead of whole trees, 0.5 milliohm, 20 days, oracles.

## 1. Settings, and what differs from the test of 2026-12-23

| | Test of 2026-12-23 (RF) | This programme |
|---|---|---|
| feeders | F83, F101, F100, F397, F34, F95, F36; FIEEE apart | the same |
| lines dropped from the network and from the truth | below 1.0 milliohm per conductor | below **0.5 milliohm**; the old rule kept as a reference where a feeder changes |
| days | 8, 12, 16, from a start day drawn per case | 8, 12, 16 and **20**, all from the first hour of the record (nested) |
| draws | 2 per feeder (service cables, power factors, quarter-hour variation, PCC voltage) | the same 2 |
| loads x 3 with the fuse cap, balanced three-phase loads, linear power flow, meter errors (0.05% voltage, 0.5% power, fixed gains) | | the same |
| PROP | arm WGT, penalty P2, one hour per node MIQP; run budget (3600 s until the run is 2 h old, 240 s until 3 h, then 60 s) | the same |
| builders' input | repaired where the solver was wrong (`remaining/rhat_repair.py`) | the same, on in every run |
| baselines | SB; RNJ and RG with the paper's tolerances; best of nine builders | the same |

No lower bound on fitted impedances is added. The record has 481 hourly values: 20 days and one hour, so 20 days have **one** window. The two draws are two simulations on the same
load record. They also share the random meter errors (the stream depends on seed, number of meters and hour, not on the draw), so from a common start they are nearly the same experiment. The feeder is the unit: seven, not fourteen.

An old row is used again only where start, days, network and the md5 or fingerprint of the readings are equal.

## 2. RF0 and RF1: audit and construction

- The network is derived a second time by separate code from the raw tables (customers below every cable, cables in series joined) and compared with the case code at both thresholds.
- Per line: customers, r, x, load statistics, correlation with parent and sibling lines, voltage effect and its size against the noise, and the evidence D_C (section 3).
- The 20-day interface: the spare day after the passive days is dropped only where the record has none. Pass: all 48 old cases keep their fingerprints; the first 8, 12 and 16 days of the 20-day case equal
  the shorter cases to the last bit; no value after the last passive hour is read.
- RF1 passes if only the expected feeders change, truth and simulated network use the same lines, and every case that the threshold does not change keeps its data and truth exactly.

## 3. RF3: how an error is explained

H = RSS/2 + beta |T|, RSS in units of the noise variance; every tree is fitted anew on the same readings. The noise variance, gamma and beta are the run's own and stay fixed when the readings are varied.

- **Equal** means |dH| <= 0.01.
- **An error event** is a group of missing true lines and false lines that belong together: lines that cross, or a missing line and the false line most like it (at least half of their joint meters shared).
  A tree with some events corrected is always a valid tree, so every combination can be scored.
- **Search.** Among all combinations of corrected events (of PROP's tree), the one with the lowest H. If it is lower than PROP's H by more than 0.01, PROP missed a better and more correct tree; the events corrected there are *search* events.
- The other events are explained with the rest of the tree true. S = [RSS(with the error) - RSS(truth)] / 2 on readings **without any meter error**: the separation that the loads offer.

| Cause | Rule |
|---|---|
| limited excitation | S < 3.0. Two free coefficients lower RSS/2 by more than 3.0 in 5% of cases by chance alone |
| structural price | the error has fewer lines than the truth, S >= 3.0, but S is below the price saved: even perfect readings would lose the line |
| random noise | perfect readings and readings with the fixed gain errors prefer the truth; the readings of the run do not |
| fixed meter errors | perfect readings prefer the truth, readings with the fixed gain errors do not |
| model mismatch | the error fits perfect readings better than the truth by more than 0.5 |

  An event that has *more* lines than the truth is never "limited excitation" (added before any event was computed): perfect readings refuse it by the price
  alone, so it is random noise, or fixed meter errors, by the rules of those rows.

  Sensitivity: the limit 3.0 also at 1.0 and at m = 4.6. Every event also gets the share of 20 new noise draws in which the truth wins, and the same at half the noise.
- **Each missing line**: D_C (rise of RSS/2 when it is deleted from the truth), beta, the nearest line of PROP's tree, and the customers wrongly in or out. Two questions are kept apart: does the line exist (a line with at least half of the
  joint meters is there), and who belongs to it.
- **Search and solver**: from the stored logs: was the line in the pool, generated, refused by the width price or the Re-selection, removed later; stopped MIQPs with their gap in H. "Locally proved" is said only where every MIQP of the last pass was proved; it never means a global optimum.
- The width price belongs to the search, not to H. It is reported apart.

## 4. RF4: oracles (diagnosis only, never a method or a bound on what is possible)

| | Given | Computed |
|---|---|---|
| O1 | every true line is put into the pool with all lines that the run used | the run's own selection step (tree MIQP), (a) with the price beta only, (b) with the width price on lines that are new to PROP's tree |
| O2 | all other true lines | per true line: deletion, and the best replacement found by adding, removing and exchanging branches of its node, repeated until nothing improves |
| O3 | the true lines' structure, not their customers | customers assigned by single moves and exchanges until nothing improves, from the true assignment and from five starts with a fifth of the customers moved at random; the lowest RSS counts |
| O4 | O2 and O3 | on readings without any meter error |

O2 to O4 run at 8, 12, 16 and 20 days from the first hour. O3 is a local search: it can only show that the score prefers another assignment, never that none exists.

## 5. RF2: runs

Seven feeders, two draws, 8 / 12 / 16 / 20 days, PROP and SB; F36 also with the old threshold; FIEEE apart at 20 days only if time allows. Measures as in `P3/PLAN_REAL_FEEDERS.md`, plus: precision and recall of lines,
junction and end lines apart, impedances of the matched lines. Reading rules, fixed now:

- **works at x days**: MAST at least 80%. **More days help**: the interval of 20 less 8 days over the seven feeders is above 0.
- **The threshold matters on F36**: reported as measured (one feeder, no test).
- Old and new 8 / 12 / 16-day values may differ because the days differ; the comparison across lengths uses the common start only.

**Setup, fixed 2026-12-25 before any run** (`rf2_job.py`):

- Draw 1 has its own random meter noise (stream 9101) at every length and for every method. From a common start the two draws would otherwise share it and be nearly one experiment. The fixed gain errors stay equal, so the
  draws are repeated simulations with the same meters on the same loads.
- Runs: 7 feeders x 2 draws x 4 lengths x {PROP, SB}, F36 also at 1.0 milliohm, FIEEE apart (it runs in minutes). 18 stored runs (F83, F95, F101, draw 0, 8 / 12 / 16 days) have equal data and network and are used as they
  are. Left: 126 jobs (63 PROP), about 166 job-hours, the longest 3.4 h, at most 6.6 GB each; about 4 to 6 hours of the server.
- Settings as on 2026-12-23: arm WGT at fbe496d, the run budget of `robustness.py` (3600 s for a node MIQP until the run is 2 h old, 240 s until 3 h, then 60 s), the repaired R-hat. RNJ and RG with their fixed tolerances and the
  best of nine builders come with the SB runs.
- After the runs: `rf3_events.py`, `rf3_table.py` and oracle O1 on the new rows with the same rules; O2 to O4 on the same data.

## 6. The answer

Lines, customers and feeders per cause, overlaps allowed. Three numbers for the customers that PROP loses:
(1) **recoverable by a better search with this score**: MAST of the best combination above, and of O1a, less PROP's; (2) **by another score**: customers in events of *structural price*; (3) **only by better or
more data**: limited excitation, random noise, fixed meter errors.

## 7. Predictions (the author's, before any computation)

Only F36 changes at 0.5 milliohm. PROP reaches 82 to 88% at 20 days; F36 stays below 65%. Search events are at most 10% of the events and worth less than 3 points of MAST; most customers are lost to limited
excitation and random noise, about equally at 8 days, more to noise at 20. O1a adds less than 3 points. With the structure given (O3) over 90% of the customers are placed right at 8 days.
