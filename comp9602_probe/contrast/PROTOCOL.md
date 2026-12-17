# Separating an unknown group of laterals

This is a course example on synthetic histories. It changes two assumptions
in the earlier [reserve study](../reserve/README.md). No lateral is known
to be in or out of the group, and there is no retransmission. A trial buys
a command and one contrast between two untouched laterals. The choice of
trials precedes all new observations. One whole record can disappear.
The gateway knows which one disappeared. For the statistical claim the
missing index must be independent of the noise values, conditional on the
true feeder and plan. All estimators and schedules are non-adaptive except
that the decision rule drops the missing coordinate.

## Objective

Identify the flat connection or any single group of two through d-1
laterals, with at least 95% probability for each admissible map, parameter
and missing index under the specified Gaussian observation model. Minimize
the yuan paid for probes subject to at most N paired trials. The readings
have a fixed availability assumption. Their collection is not separately
priced. A three-kW increase costs 3.6. A transfer increases one demand by
three kW and decreases another by three kW for 15.6. Both have two fresh
untouched reporters. The primary limit is N=48. Include 39, 49 and 66
slots to test the predicted marginal value of time. Use the original
8-yuan average budget (384 at 48 slots) as a separate feasibility check.

The tractable necessary condition is two distinguishing trials for every
pair. Prove the continuous optimum of this design problem using the flat
versus pair and flat versus all-but-one tests. For equal access a symmetric
allocation attains both bounds for every d >= 4. An integer design with
the same price and a separately checked error bound certifies the original
probability requirement in the specified cases. The tutorial also checks
the corresponding robust squared-distance LP before losses. Dropping
fractional weights is not the same physical operation as losing a trial.

## Added comparison after the first design checks

Measure the premium by also optimizing for reliable delivery (zero
losses) under exactly the same menu, sample size and time limit. The
original fractional one-hit optimum overstates what whole trials can
achieve. Add 3P+5T >= 2 binom(d,2) using the fact that one experiment
cannot be the only witness to two different lateral pairs. Construct an
independent 44-pulse design by decomposing the edges of the complete
graph into 22 three-edge paths. This comparison was added during design.
Count squared distances one and two separately for its risk bound. The
AC check remains focused on the original one-loss, 48-slot design.
Explicitly verify one-hit LPs with and without this cut. To admit the
new lower-bound witnesses, include the three-lateral alternatives in
the history check. This requires 299 core fits including flat for d=12.
The 79 needed for the two-hit price are a subset. Also verify the two
maps in the counterexample. Check all 4,083 floor witnesses once on
N6-67 with the line, for which a pilot checked the full family.

## Development checks

The 12-lateral schedules were found by exploring cyclic orbits of triples
and quadruples that cover the 66 lateral pairs twice, then testing all
codes. To make one lateral passive, exchange two actuator labels on
records with the same reporter pair, and interchange the two pairs of
some transfers. Retain a failed cyclic design as a matched cost control.
These are constructed examples. The verification needs only four seeds
and a two-record change, with no optimization search or randomization.
Check ternary codes after every deletion. Solve independent ungrouped
LPs on d=3,...,7 with HiGHS dual simplex, tolerance 1e-9, acceptance
1e-7 on objective and feasibility/duality checks. The direct LPs use
both the binary mismatch and squared separation coefficients.

For the risk check use 7,200 independent readings per meter in each of
the baseline and perturbed windows, equivalent to 2 Hz in one hour.
This is a model assumption chosen after examining separation and tail
bounds. The Gaussian approximation treats the individual errors on
squared per-unit voltage as independent with standard deviation
2(1.02)^2(0.0005). Also check 1,800 readings, below the one-coordinate
binary requirement. Compute the probability bound with integer Hamming
counts and outward-rounded normal tails. Report a sufficient count and
a separate necessary condition. Neither is inferred from AC simulations.

## Application and replay

Reuse the locked Topo input code, the common broad history gate, 192
hours and the same fixed noon forecast as the binary study. Try the
six-home seed 21, N6 seeds 67 (12 actuators) and 66 (11 actuators),
each with and without the line. Keep N6 seed 61 (seven actuators) as
a blind-pair example. Selection is by hardware coverage after inspecting
the existing data. No blind generalization or frequency estimate across
feeders is intended. Require compatible 4 milliohm, zero reactance
witnesses at least for the populations used by the cost lower bound.
Check all terminals, devices and transformer using the original
conservative linear envelope. Do not infer feasibility on AC from it.

For each executable main plan simulate fresh independent magnitude noise
around fixed AC voltages, including each meter's persistent gain. Check
the metering contract with a loss chosen in advance from the codebook
(maximum number of one-coordinate rivals for flat, first index on a tie).
Use the nearest floor codeword and count all 1,000 decisions per case
and sampling rate. No truth labels enter selection or decoding. Keep
failed history checks, aliases, unsafe actions and missed model coverage
visible. The original two-tree comparison with the exchange algorithm
and independent reference remains a separate control.

From `comp9602_probe` the design checks alone run with

    python -m pytest -q tests/test_contrast_model.py
    python -c "from contrast.proof import verify; print(len(verify()['small']))"
