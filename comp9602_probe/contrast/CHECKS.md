# What was checked

The numerical job uses the same 19 inputs from Topo `65a72617` as
the earlier binary control. The programs record package versions,
the simulated history and replay seeds, feasibility margins, action
rows, LP checks, control results and a separate timing file. The main
recorded run took 76.96 s with one BLAS thread, including history fits,
physical checks and AC replays. It excludes the older controls, cycle
extension, document builds and subsequent rechecks.

## Pricing and executable trials

For each row, control indices and two untouched reporting indices are
distinct. A repeated row uses fresh readings and has a separate loss index.
The full uniform design has 660 pulses and 2,970 transfers available
at 12 laterals. The four-part menu record in `proofs.json.gz` uses
zero-based lateral numbers. Trial numbers in the AC table are one-based.

| Check | Result |
| --- | --- |
| Full LP reference, with and without the strengthening | 24 solves on 3–7 laterals. All 21 feasible costs agree within 4.3e-14 yuan. The other 3 also agree on infeasibility. |
| All four-lateral multisets up to 4 trials | No feasible design violates the single-coverage argument. Best price 14.4. |
| No missing trials, at least 11 actuators | 44 pulses. Exactly 44 lateral pairs seen once, 22 seen twice. All 4,083 signatures distinct. |
| One erasure, 39 trials | 12 pulses, 27 transfers. Every deletion leaves 4,083 signatures for each of the two access patterns. |
| Split plans | Explicit deletion checks at 48, 49 and 66 slots for both access patterns. The splitting identity covers intermediate limits. |
| Bad schedules | Matching the optimal price leaves 4,080 distinct signatures at 39 slots and 4,082 at 48 in the counterexample, even before erasures. |
| 384 yuan, 48 slots | At most 328/165 hits in the basic fractional problem. An integer schedule costing 376.8 achieves one hit. Erasing one trial can leave zero. |
| Time-abundant cycle | Every map and every loss index passed on 4–12 laterals, 455,732 noiseless checks. The proof uses connectivity of a path after a single deletion. |

All 44-pulse error calculations use integer squared distances. For
the one-loss schedules the positive and negative coordinates are stored
separately and the union of their XORs counts Hamming mismatches.
The certificate counts rivals *for each fixed deletion*. Assigning a
different deletion to each comparison would overstate the bound.
The package stores exact rational upper bounds obtained using the
outward-rounded normal CDF code in `multi/reliability_check.py`.
The sufficient sample counts differ by decoder. Only 7,017 are needed
for the stated one-loss union bound on the short schedule. The simple
66-pulse path decoder's separate condition first holds at 8,709.
A necessary one-coordinate test requires at least 2,083. The gap is
not a claim of infeasibility at intermediate rates.

## Fitting and physical screens

Every checked history point uses the original trunk, fixed laterals
and terminal coefficients jointly. The internal branch penalty and
all box constraints stay in force. At the minimum resistance, set
the new reactance to zero and refit the other lines by bounded least
squares. After QR compression check the actual residual on every original
coordinate and independently rebuild selected witnesses via `fit_tree`.
Recorded score margins are in the original half-residual-plus-penalty
units. The common gate checks whether a specific witness is feasible.
It does not estimate a confidence probability for that witness.

| Family, seed, line in milliohms | Eligible laterals | Floor points checked | Smallest margin | Correct AC at 1,800 | Correct AC at 7,200 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Six homes 21, 0 | 2 | 4 | 16.63 | 916 | 1,000 |
| Six homes 21, 6 | 2 | 4 | 16.58 | 999 | 1,000 |
| N6 67, 0 | 12 | 301 | 42.63 | 255 | 991 |
| N6 67, 4 | 12 | 4,083 | 16.25 | 998 | 1,000 |
| N6 66, 0 | 11 | 301 | 50.64 | 237 | 990 |
| N6 66, 4 | 11 | 301 | 30.02 | 996 | 1,000 |
| N6 61, 4 | 7 | 301 | 38.57 | Infeasible | Infeasible |

The lower bound for one loss needs flat, 66 pairs and 12 single
exclusions. Add 220 triples for the no-loss cut. The additional two
witnesses in 301 test the failed cyclic design. Freezing the old lines
instead of refitting them misses all 12 single exclusions on every
N6 history in the table. All 4,083 possible codes enter the upper
guarantee irrespective of which additional maps might be eliminated.

Source, every terminal, headroom and transformer were screened at the
same fixed noon point over a superset of all historical parameter sets.
The smallest linear voltage margin exceeds 0.0111 pu. The design tests
the signed response at all maps and directly checks nuisance cancellation
on every action. AC validation uses exact simulated operating points,
permanent meter gains and 1,000 independent measurement paths per cell.
No label is used to choose the lost position. All six simulated parameter
vectors passed their own history gate. There are no abstentions in this
new decision rule. These fixed histories are illustrative.

## Retained controls

The local reproduction archive also contains the earlier `baseline/pair`
record. Its two-action scalar game brackets 0.25 and the coincident
response game brackets 0. Six two-tree designs compare the restricted
LP and worst-case constrained least-squares subproblem with an
independent finite convex reference. The original gap tolerance is
1e-6. In the 48-trial, 172.8-yuan two-meter setting the two minima for
the robust plans give about 7.48315 units of accumulated KL. The point
plan's worst value vanishes on the AB history. Of 2,000 AC paths,
the robust design was correct on 1,769 with 231 abstentions, the point
design on 770 with 1,230 abstentions. Neither gave a wrong declaration.
The earlier one- and two-meter decision-margin ratios are regenerated
by `joint.policy`. Their different readout contract is described in
the final Chinese note.
