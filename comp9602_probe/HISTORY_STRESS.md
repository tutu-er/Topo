# Outside-lateral excitation | follow-up protocol, 2026-12-16

In the first complete grid the independent reference upper bounds nearly
coincided with the geometric lower bound. This leaves a specific question.
Can old meter data make the cheap equal mixture suboptimal even with both
connections feasible? Check this separately, without changing the grid.

Use the first six-terminal pair (seed 21, absent and 6 milliohm variants)
with a synthetic passive history. Hold all four A/B loads at 1.5 kW,
all reactive loads at 0.45 kvar and the source at 1.02 pu. Both C terminals
have coincident high/low demand (17 or 1 kW each) as a deliberate stress
case. Draw one Bernoulli(1/2) state per hour from [20261216,81,21] and
hold it for four quarter hours. Compare the first 192 hours against all
3,072 hours of that same history. This isolates learning about the old
trunk from historical excitation of the disputed segment. It represents
a controlled simulation, not a claim about typical homes.

Keep both candidate supports, the 4 milliohm target, the broad tolerance
rule and all other design settings. Use B and B,C at 3.6 CNY per pair
with 60 readings per window. Report the attainable interval of the
difference of trunk coefficients, the optimal mix, the equal mix and
the point policy. Use identical AC noise draws across lengths and the
same seed-21 simulations as the main study. Retain both histories and both
line cases even if the hypotheses separate in advance, a gate fails,
or the proposed effect fails to appear. Keep this exploratory comparison
separate from the original sample.
