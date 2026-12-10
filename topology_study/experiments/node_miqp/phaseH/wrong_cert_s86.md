# The wrong certificate in E11: M2p_1, seed 86, 8 + 0 (2026-12-09)

The user, 2026-12-09: "Yes, investigate it" (the wrong certificate found while building the paper tables,
`PAPER_TABLES.md`). Development seed 86; the frozen method, X240 at `freeze-20261206`, as run. Offline: the method,
the rows and every registered result are unchanged. H is the method's score (half-BIC; lower is preferred); m = 4.6.

## Short answer

- **The tree is right except for one meter.** It keeps 73 of 74 meters (MAST accuracy 98.6%). Meter 28 is a single
  home connected straight to the true 22-meter cabinet line. The tree hangs it in the other cabinet line instead (31
  -> 32 meters), so the 22-meter line appears as 21 meters, and that 21-meter line is the one certified.
- **The certificate did what it states, on misleading data.** Its one-meter check tried the move of meter 28 back
  into the line, which is the true tree, and found it 4.88 worse in H, above m. Its node test gap was 9.05. No rival
  was missed: the truth was the cheapest move the check saw. Both gaps are reproduced on this PC to the hundredth,
  from readings identical to the run's.
- **The noise, not the model or the search, put meter 28 in the wrong place.** On the run's readings the truth scores
  4.88 worse than the delivered tree. On the same readings without the meter noise (gains kept), the truth wins by
  353 020; on ideal meters by 1 820 161 (`error_census.py`: class "data: noise"). On the case's first 6 days the truth
  still scored 0.57 better than this tree (the 6 + 0 run's own tree holds the same false line, uncertified); days 7
  and 8 moved the gap 5.4 toward the wrong tree.
- **It is a tail event of the noise.** With the meter noise drawn again (same case, loads and meter gains), the
  delivered placement beat the truth in 2 of 40 draws, never by m. The best wrong place for meter 28 beat the truth
  in 7 of 30, never by m (largest 3.52). The run's 4.88 lies 3.0-3.2 standard deviations above the redraw mean: a
  normal fit puts P(>= m) at about 0.1-0.2% per case for this meter.
- **It is the frozen method's only wrong certificate:** 1 of 332 certificates on the development rows (seeds 81-86:
  331 true cabinet lines certified), 0 of 31 on E7's confirmation rows. The first freeze had one of the same kind
  (phase B, 0.95 data: M2p_0 s81's 5 + 1 end tree certified the true 22-meter cabinet line plus meter 70, least
  one-meter gap 4.75; EXPERIMENTS.md, phase B). Both are one meter across a cabinet line of the side-by-side layout,
  certified by a gap just over m.

## The case

| | the truth | the delivered tree (8 + 0) |
|---|---|---|
| cabinet line A | 22 meters: the laterals of meters 16-23, 29-31, 45-48, 58-60 and 71-73, and the single home 28 | 21 meters: the same without 28, **certified** (node gap 9.05, one-meter gap 4.88) |
| cabinet line B | 31 meters, among them the single home 61 | 32 meters: the same with 28 (node gap 1.44, one-meter gap 1.44: not certified) |

- Every other meter is on its true path. Only meter 28's placement is weak.
- Meter 28's best move from the delivered tree is to the root (1.44 worse); into its true line, 4.88 worse. So the
  data place it "not in line A" by more than m and "in line B" by less than m: line A is certified without it, line
  B is not certified with it.
- The certificate is a margin test on the data: every one-line change at the line's node and every one-meter move
  across its boundary must cost at least m. Here the move that restores the truth cost 4.88.

## Why meter 28

- Meter 28 is one of the two single homes connected straight to a cabinet line in the A2p and M2p layouts (28 on the
  22-meter line, 61 on the 31-meter line). Their cabinet cables are 0.003 ohm, and the two cabinets stand side by
  side, so the voltage that tells the two cabinets apart is small. A single home on the cabinet bus carries little
  evidence of its own about which cabinet it hangs on.
- Across the frozen method's trees for A2p and M2p (seeds 81-86 and E7), meter 28's path is wrong in 41 of 84 passive
  trees (x + 0 at 5-8 days), 42 of 66 rung starts and 18 of 66 probing-day ends; meter 61's in 33, 31 and 7. (These
  counts include trees where the whole cabinet line is wrong, the side-by-side trap.) In E7's error census
  (`e7_error_census.txt`), meter 28, alone or with meter 61, is the whole error of eight seed-91 trees, each holding
  the same false 21-meter line, never certified. Six are "data: noise" (the truth worse by 0.1 to 2.5): A2p_0 6 + 0
  and its 5-day start; A2p_1 6 + 0, 8 + 0 and its start; M2p_0 8 + 0. The two A2p 5 + 1 day ends are "search" (the
  truth better by 0.6 and 1.8, not reached). A ninth, M2p_0's 5-day start, swaps 28 and 61 between the two cabinets
  ("data: noise", false lines of 22 and 30 meters, not certified). Meter 61 is phase I's tie on M2p_1 s81.
- So meter 28 is often misplaced, and almost always below the margin. Its misplacement was certified once, when the
  noise favoured the wrong cabinet by more than m.

## How rare: the noise drawn again

Same case, loads, power flow and meter gains; only the meter noise drawn afresh (each hour its own new stream,
`w86_noise.py`, `w86_max.py`). Two measures, in H (positive = the wrong placement scores better than the truth):

- **G**: H(truth) - H(delivered tree), the delivered placement (28 in line B) against the truth. The one-meter check
  passes the false line when G >= m and no other move is cheaper.
- **best lead**: from the true tree, meter 28 moved to its best other place (any line or the root), H(truth) -
  H(moved). This counts the selection: the data may favour any of the meter's wrong places, not only the delivered
  one.

| measure | data | draws | mean | sd | > 0 | >= m | the run's value | its place |
|---|---|---:|---:|---:|---:|---:|---:|---|
| G | 8 days | 40 | -3.78 | 2.67 | 2 | 0 | +4.88 | 3.2 sd above the mean |
| G | 6 days | 10 | -2.14 | 2.81 | 2 | 0 | -0.57 | 0.6 sd above |
| best lead, meter 28 | 8 days | 30 | -1.71 | 2.21 | 7 | 0 | +4.88 | 3.0 sd above |
| best lead, meter 61 (its twin on line B) | 8 days | 30 | -5.54 | 3.02 | 0 | 0 | -11.37 | 1.9 sd below |

- Meter 28's best wrong place in the 30 draws: the root 17 times, line B 11, a 3-meter lateral 2. On the run's own
  readings, line B.
- A normal fit to the draws puts P(>= m) at 0.08% (G) and 0.2% (best lead) per case for meter 28, and 0.04% for meter
  61. No draw reached m, so the counts alone only bound it: below 7.5% (G) and 10% (best lead) at 95% (rule of three).
  These figures describe this one case's noise, not the whole study's rate. The study's rate is the row count above:
  1 of 332.
- In about a quarter of the draws (7 of 30) a wrong place for meter 28 scores better than the truth, so a
  misplacement is common. It is decided by more than m only in the tail, which is what the certificate's margin is
  for.
- The 6-day redraws were stopped after 10 draws, enough to show the 6-day value sits inside the redraw spread.

## The probing day did not resolve it either

On the same case's 5 + 1 day (`e11_x5_s86`), the start already holds meter 28 in a wrong place. Every hour
holds three open questions on meter 28 (`m28b.py`; `open` = H(rival) - H(leader)): one toward the truth (MAST + 1,
the move into its true line), one away from it, one neutral. From hour 4 the rival toward the truth scored better
than the leader, by up to 3.3 in H (hour 11), and the neutral move of 28 by up to 3.6; but the leader changes only
when a rival is better by m, so neither took the lead. By weight x expected gain the question toward the truth ranked
2nd to 9th of the hour's 7-22 questions with an expected gain, never first. The day rebuilt its questions in hours 1 and 4 only and drove meter 28 in
no hour. Its end tree keeps the misplacement, not certified.

## What it means

- **For the paper:** the certificate is a margin rule on noisy data, not a guarantee. Report it as measured: 1 wrong
  certificate of 332 on the development rows, 0 of 31 on the confirmation, and this case as the failure mode (a single
  home on a cabinet bus behind a low-impedance cabinet cable, misplaced by noise by just over m). Prediction 3 (E7)
  stands as registered.
- **What a larger margin would cost:** the load's place is decided at m + ln 50 because it is chosen among about 50
  places; meter 28's place is chosen the same way, among the tree's lines. At m + ln 50 (8.51) for the one-meter check,
  this certificate would not have been issued, but 218 of the 331 true cabinet lines certified on the development rows
  (66%) have a one-meter gap between m and 8.51 and would lose theirs (`w86_gaps.py`). That trades 218 true
  certificates for one wrong one; the choice is the user's.
- **Decision (the user, 2026-12-10 02:20 UTC: "Report as measured").** The certificate stays as frozen; the paper
  reports it as a margin rule with the measured rate (Table I's footnote b and section IV's "Limits"), the rate only:
  the case is not shown (the user, 2026-12-10).
- **Nothing is adopted.** A change to the certificate would be a new version (development seeds first; a new freeze
  only by the user's decision). A cheaper option that changes no decision: report, beside each certified line, the
  one-meter gap of its weakest meter, so a reader sees which placements rest on little more than m.

## Files

Scratch scripts (this PC's scratchpad, not committed): `w86_look.py` (the tree against the truth), `w86_noise.py` (the
gap on the run's readings, without noise and on redrawn noise; `--certify` reruns the certificate), `w86_max.py` (the
best wrong place of meters 28 and 61 on redrawn noise), `w86_count.py`, `w86_certcount.py`, `w86_gaps.py` (counts
from the rows), `m28b.py` (the probing day's questions). The census row: `error_census.py` on the seed-86 row alone.
