# Device-limited revision of the COMP9602 report

The earlier path and ring comparison, its frozen protocol and the follow-up
checks in REVIEW.md remain separate. This revision asks when the equipment
limits alone force both types of action. The primary comparison has no
path restriction. These are simulated settings chosen after the earlier
analysis and small design-only checks, before the new AC comparison.

* Keep the locked Topo revision, history, 192 hourly samples, customer
  roles, score gate, electrical bases, safety screens, forecast, simulator,
  4 mOhm line floor and independent meter errors in PROTOCOL.md.
  Verify historical witnesses and all electrical corners for the new menu.
* Assume a common controller allows all individual actions and unordered
  pairs. Reserve one equal-duration pair of windows per action, including
  idle slots. Keep the budget of 9 squared kW counting one sign. Under
  the no-export rule, at the forecast a device can reduce at most a
  fraction eta of its mean noon demand. Intersect this limit with both
  directions of the 3 kW device allowance. No field contract is inferred.
  Only the impedance sets are adversarial in the design.
* Six homes use eta=1. Ten homes vary eta from 0.50 to 1 in steps of
  0.05. Show eta=0.50, 0.60 and 1 as low, intermediate and high capacity.
  Reusing fixed windows is a separate policy change. Check only whether an
  equal transfer design can be implemented in those windows by splitting.
  A failed split does not prove infeasibility of other free schedules.
* Solve the finite cut program and verify both bounds to absolute gap
  1e-7 on normalized squared distance. Directly refit all candidate pairs
  at each reported plan. Cross-check the design with the bounded
  all-pairs minimax program, without the cut formula. Count inner
  iterations, no universal speed ranking.
* Compare with equal spending per action up to each cap, all transfers
  equally up to the weakest pair, equal spending among solos up to cap,
  and point-fit maximin with the same constraints. If the sum of caps
  is below the budget, do not inflate a solution. The equal transfer
  policy may leave budget unused. When equally good maximizers exist,
  use exact uniform transfers above the threshold and all caps when they
  fit together. Keep a conic candidate for the intermediate regime.
* Repeat the original AC replay at 0.05% relative random noise using the
  new menu for these cases. Report a separate half-noise sensitivity.
  Fix one noon forecast, true extra resistance 4 mOhm when present,
  2,000 draws per map, 1,800 independent readings per channel and sign,
  matching the standard draws across all compared plans for a given size.
  Gains, scores, plan and historical noise stay fixed. Report mean
  frequencies including undecided trials and explain their distinction
  from the minimum distance. Keep the seven-action observation from the
  earlier comparison explicitly labeled as a different menu.
* The scoped entry points are limited.py, device_study.py and paper.py.
  Output the data to a fresh directory. See README.md for exact commands.
