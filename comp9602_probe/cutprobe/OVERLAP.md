# Robust subset identification with one overlap budget

## Scope fixed before the numerical cross-check

This is a mathematical design game. A distinguished player has a private
round. In the common round its squared amplitude is at most q. The other
n=m-1 players have n-1 further contrast directions. The total squared
effort is one. All real simultaneous amplitudes are allowed. This game
replaces the main fixed-reservation question in DEVICE.md. Neither that
earlier study nor the earlier path experiment is rerun as this game.

The labels are all proper subsets of m players, including the empty
label. The mean has one scalar nuisance offset times the net probe,
and one scalar contrast times the probe on the chosen subset. Each
label can refit both parameters across an entire sequence. The signal
floor is one. The abstract game uses a free nuisance and a contrast
in [1,4]. Check separately that the physical box and the existing
historical fits contain the specific witnesses used by the proof.

* Check the equivalence by a uniform bound for all joint stimuli and
  an explicit realization of every positive feasible cone value.
  No inference of physical feasibility from a cone solver status.
  Quantify the loss if the private round is removed, with q unchanged.
* Use the scalar bisection with exact rational signs and stop at a
  scaled bracket width m(U-L) <= 1e-10. Compare with the two cones
  entered directly in CVXPY and Clarabel to 1e-7 absolute agreement.
  Report endpoint formulas separately from interior iterations.
* Mathematical settings: m = 2, 3, 4, 8, 16, 64 and m q = 0, .01,
  .10, .25, .50, .75, .90, .99, 1, 1.25. Check the centered Gram
  matrix against the complete-graph target. No label enumeration is
  needed for the scalar solve or the realization with orthogonal rows.
* Physical illustrations use the locked Topo cases in DEVICE.md and
  PROTOCOL.md. The calendars are hypothetical. Six homes have A alone,
  A with C, then C. Ten have home 3 alone, all four, then 1,2,4 in the
  last eight rounds. Give the three late pairs two rounds apiece and
  leave two rounds idle. Keep the 3 kW scale, 100% and 60% noon limits,
  one-sign budget, historical filters and extra 4 milliohm line.
  Do not assume any feeder measurement of device connection times.
* Compare the best net-zero design, an equalized budget rule (x and y
  both 1/m when possible, shift any deficit in the two-player case
  to y), and the optimal asymmetric design. Evaluate all against the
  same adversaries and constraints. Include the solo/transfer mix from
  the outline. For the no-private comparison
  keep only the net-zero construction. Use exact dyadic commands to
  re-evaluate all pairs and all cuts. Independently solve the original
  box-constrained least squares for every pair. Also check the common
  singleton witnesses and actuator, linear and nonlinear limits.
* Retain a small secondary paired AC replay on the two calendars, all
  labels, 2,000 draws per label, 1,800 readings per sign and meter,
  using the same 0.05% and 0.025% relative meter errors and seeds
  (20261217,31,m,mask) as the previous report. Score the least-squares
  decoder with a free trunk and a bounded contrast. A tie is undecided.
  Do not select the loss, design or noise level from the replay.
  Report worst squared distance separately from average errors.
* Archive the input lock, source hashes, settings, tables, commands,
  independent checks and bracket histories. Compare repeat runs excluding
  recorded timing. Keep failed run directories separate.

## Further analytic checks after the pilot

The weighted comparison at t=1/sqrt(n) bounds every design in which
the distinguished player is never opposed by a larger aggregate change.
In particular the bound applies if every joint round is balanced.
After the pilot I added a stronger ten-home comparison that attains
this line, using a private probe, a balanced joint probe, one aggregate
round for the others and six late transfers. In six homes the earlier
mixed policy already solves the balanced-joint problem with the available
peak limit. This comparison uses no fitted noise parameters and retains
the same draws. The proof and all controllers are frozen before the
archived repeat.

The development run exposed two edge cases. The balance of a row must
be exact for a free shift. Quantize the elementary amplitude first and
then form its integer multiples. Also, use the zero endpoint for an
extremely small positive q if the rational bracket still ends at
1/sqrt(n). Regression tests cover both. The first pilot archive could
not be verified because a float scale changed the encoding of q. Store
the input cap as a fraction throughout. Exclude both pilot directories
from the reported run.

## A stronger equal-effort comparison

The first split keeps the late contrast scale fixed. Equal column energies
do not force that choice. After deriving the bound from the common shift
1/m, add the best equal-column design without changing any other setting.
For e=1/m, take s >= 0 solving s^2+(n-1)sqrt(q)s=n e, c=s sqrt(q).
The optimal equal-column score for q <= e is e-(e-c)/m. Check its
attainment in the canonical game and in the ten-home calendar. The six-home
cap 2q < e at A prevents equal use of the full budget. For this comparison
check the positive root by an independent polynomial sign and compare with a
lifted singleton relaxation. Archive the added row for each noise level.
The remaining plans and draws are unchanged.
