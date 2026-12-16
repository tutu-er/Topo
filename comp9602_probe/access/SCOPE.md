# Scope of the access study

Use the same 192-hour six-home and N6 flat histories, candidate lists,
prices, independent Gaussian precision and screened menus as the
[short course study](../joint/CHECKS.md). Preserve those sources and
controls. The new question is how much a particular reporting right
is worth. The unit is a paired remote meter reading, separate from
the number of independent samples averaged within each window.
The extra availability constraints are constructed scenarios.

1. Compare the new LP iteration and the earlier certified solution on
   both feeders at (3.6 CNY, two readings) and (8 CNY, one reading).
   Compare the optimized midpoint plan, retuning it at fixed fractions,
   retuning the distance design, and optimizing both controls. Check
   margin feasibility on the original labels. Timing is descriptive.
2. On N6 at (8,1), limit total readings at the first one or two
   non-actuating laterals outside the proposal (zero-based 4 and 5).
   Use caps of 0, 1, 2, 4, 8 and 16 in 48 trials. Analyze the zero
   limit, the positive continuous plans and actual whole trials separately.
   To compare different caps, use the normalized product
   (cap / 48) times K. Compare with the two limiting problems.
3. Prove or disprove the structural visibility statements on all
   actuator sets with three to six laterals. Check N6 aliases against
   fitted impedances at the chosen floor under the same score cap.
   A membership outside the fitted list is a diagnostic, not an
   additional label in the 14-tree optimization.
4. Use one LP with accumulated tangents per round, nominal gap target
   1e-6, at most 70 rounds and 30 seconds per LP solver call. On
   status 4 retry the identical LP by interior point. Reconstruct each
   final interval from primal and dual witnesses with a separate
   rational checker. Require relative width <= 3e-6. Record any
   unresolved status, numerical issue, inconsistent bound or deviation.
   Keep source hashes, input checks, tolerances, software, elapsed
   times and all positive designs (four unrestricted and ten
   capped scenarios, each with two decision rules, 28 solves total).

This is an explanatory follow-up on known examples. Exploratory
calculations compared quantile cuts, whole-row cuts and separate
tail tangents. The first two required more rounds. With very few
restricted readings a trial with only one initial tangent reached
the 35-round pilot cap in several cases, and HiGHS returned unknown
on one midpoint LP. Initializing several valid tangents and sharing
each available distance before checking the tails reduced iteration
counts. A numerical failure at the four-reading cap prompted the
same-LP retry. No timing or bound from that pilot is used
as final evidence. No additional large benchmark or AC scan is planned.
