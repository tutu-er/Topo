# Design question and evaluation protocol

Choose all signed power profiles and decision thresholds before observing
the experiment. Minimize the largest sum of pairwise Gaussian tail bounds
across the plausible maps. The same power matrix must serve all pairs.
The result certifies the specified error bound. It need not minimize the
exact probability of a wrong map.

## Primary comparison

Use the six-home Topo example, seed 21. Allow flat, AB, AC and BC.
Control the first homes on A and C. Read the source and a separate home
on B and C. The C reader is a sibling of the C actuator. Each coordinate
of a profile is a paired +u and -u test at a repeatable noon operating
point. Commands are continuous within 3 kW. Sum their squared amplitudes
over the two actuators and two coordinates, counting each sign pair once.
The budget is 9 kW squared. Reversing the sign costs the same squared
effort, so including both signs would double all budgets. The earlier
asymmetric per-kWh tariffs and discrete purchase count are retired.

Compare orthogonal versus freely correlated profiles and midpoint
versus separately allocated margins. All four methods optimize the
division of energy. Every method has the same meters, actions, power
budget and readings. Use 1,800 independent readings per meter per
window (one reading every two seconds for an hour). Vary the reading
count to assess sensitivity. The case and settings were explored in
development. They are a worked example, not a held-out survey.

## Checks

Use the original 192-hour screen on the two calibration histories,
without and with the 6 milliohm line. Include 4 to 16 milliohms for
the disputed resistance, 0 to 8 for its reactance, and 0 to 60 and
0 to 30 respectively for existing branches. Check feasible corners
of the response projection for trunk and C lateral resistances in
[4,36] milliohms, before seeking a lower bound for the historical
problem. Test the decision rules over the larger engineering box.

Keep actual assignments out of the design. Check linear safety over
the box at every terminal and the signed command envelope. Validate
the four assignments on separate AC simulations using common noise
streams across methods. The probability bound and fixed-feeder AC
frequencies answer different questions.

Test one larger panel with no special schedule. Retain the fully
balanced and zero-line ambiguities. Cross-check the model against
a separately written conic formulation. Use upper and lower bounds
for the original convex objective. Measure iterations of the outer
loop and keep all reported runs, including incomplete results.
