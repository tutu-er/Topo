# PROP: the adopted method

> Copy of the text on branch `exp/prop_consolidated_20270101`, where the code and the standalone that it names are. `ptid/` and `standalone/` on this branch are of November and December 2026: they run nothing any more.

PROP finds which lines a low-voltage feeder has, from hourly smart-meter readings. This text describes the production code,
`ptid/prop` on branch `exp/prop_consolidated_20270101`, and nothing else. [CODE_GUIDE.md](CODE_GUIDE.md) is the map of the
code; `standalone/algorithms.tex` states both algorithms line by line. The texts of earlier freezes are kept as
`PROPOSED_METHOD_2026-12-04.md` and `PROPOSED_METHOD_2026-12-16.md`. PROP is not frozen; every result so far is development evidence.

**In one paragraph.** Every home or microgrid has a meter with hourly P, Q and V; one more meter sits at the transformer. A
tree is a set of lines, each known by the customers it feeds. A tree is scored by a penalised fit of a linear voltage-drop
model, and Algorithm 1 searches for the tree with the lowest score. Where ordinary days leave a question open, Algorithm 2 uses
a probing day: each hour the operator buys small changes of consumption, chosen so that they separate the leading tree from its
close rivals. At the end of the day, DUAL runs Algorithm 1's search from two starts and keeps the lower score.

## 1. Model and score

Lines are sets C of customers, no two of which cross. With V_0 the transformer's voltage and y = V_0^2 - V_i^2,

    y_i,t = sum over the lines C that feed i of 2 (r_C P_C,t + x_C Q_C,t) + offset_i + noise,     0 <= r, x <= 1 pu,

where P_C, Q_C are the sums of C's customers. Each meter has an offset. The error of V_0 is common to all meters, so a share
gamma of their mean is taken out of each reading. The noise variance comes from the saturated model, in which every pair of
meters has its own shared r and x, so it does not depend on the tree. The score is

    H(T) = RSS(T) / (2 sigma^2) + beta |T|,     beta = 1/2 ln[ N (1 + (N - 1) eta) ],     N = hours x meters,

eta being the ratio of the two eigenvalues of the scatter of (P, Q): r and x together count as two parameters only as far as Q
varies apart from P. eta is measured on the ordinary days and stays fixed on a probing day. A difference of H is a log-likelihood
ratio, and m = 4.6 (a ratio of about 100) is the margin of every decision.

When the transformer carries at least 1% more (or less) than the meters read, the difference is modelled as one more leaf
(`standalone/UNMETERED_LOAD.md`). None of the 96 evaluated cases has such a load.

## 2. Algorithm 1

1. **Pool.** Nine simple builders give nine trees. The pool is every line that at least 3 of them hold.
2. **First tree.** Local search over the pool from each start, then the tree MIQP (the best tree over the pool, 3600 s).
3. **The search loop,** at most 8 passes, until a pass changes nothing:
   - *Line generation.* The line that lowers H most is added, up to 10 times. At a node with up to 9 children every union of
     children is tried; at a wider one the node MIQP finds the best (3600 s).
   - *Re-selection.* The tree MIQP over the old and the new lines (60 s). Each new line pays the node price
     1/2 ln(2^c - c - 2), c >= 3 being its node's children when it was found: the best of many candidates fits noise. The
     result is kept only if its score with these prices is lower than the old tree's.
   - *Swaps.* Each line may be replaced by the best other union of its node, at most 3 sweeps.
   - *Polish.* Single customers move to another line while that lowers H by more than 0.001.

Nothing follows the loop: no line is removed afterwards for a small gain.

## 3. Algorithm 2: one probing day

Each hour h = 0 ... 23:

1. **Scores.** Every tree of the day is refitted on all readings so far.
2. **Leader.** Another tree becomes the leader only when its H is lower by m. The questions are then built again from it
   and the evidence sums start again. The old leader is then at least m behind, so it is no question; it can become one again
   when the questions are built another time.
3. **Questions.** The rivals are the trees one edit from the working tree: a line away, one child bigger or smaller, a customer
   over its boundary, the best other line of a junction's node, a new line over 2 to 4 single customers, the best new line of a
   node with 5 or more children. A rival within its target of the leader is an open question. The target is m.
   Rivals outside it when the questions are built are not followed.
4. **Weights.** w_R = 2 / (1 + e^(g_R / 2)), g_R = H(R) - H(leader): twice the chance that the leader is wrong on R, as
   calibrated on the development days (the scores' own odds would be e^(-g_R)).
5. **kappa** (next section).
6. **Order.** Choose the offers u that maximise

       psi sum_R w_R [ E_R(u) - E_R(0) ] - cost(u),     psi = 20000 CNY / m,

   where E_R(u) = E[min(delta_R, Z)], Z ~ N(q_R/2, q_R): the evidence expected on question R, counted only up to what R still
   needs (delta_R = m - g_R). q_R(u) is the squared distance between the readings that the leader and R predict under u,
   measured against the noise and the uncertainty of both predictions. In a prediction a line's r + x tan(phi) counts at most 0.1 pu. The order MIQP stops within 1% of its bound
   or after 20 s (or when its 12 rounds of refined tangents are used up). The 20 s are part of the method (decided on
   2027-01-01); section 8 says what follows from them.
7. **Delivery.** The participants deliver what they can, and the meters read the hour.

Limits of an hour: one offer per customer; max(1, round(0.2 n)) kW in all for n customers (10 to 15 kW in the evaluated cases);
the voltage band 0.96 to 1.035 pu under the leader and every open rival; the transformer. There is no limit on customers or
money unless an operator sets one. The same limits hold for every method that PROP is compared with.

### What kappa does, exactly

kappa_R in (0, 1] says how much of the evidence predicted for question R the last hours really gave. Let r be the sum of the
hourly changes of R's gap since the leader last changed, over the hours in which R was open and an order was considered, and e
the sum of the predicted ones. The model is r ~ N(K e, 2 e) if
the leader is right and N(-K e, 2 e) if R is, with even odds and K ~ N(1, 1) on [0, 2]; kappa_R is K's posterior mean, at most 1.
Before any evidence kappa_R = 1.

It acts in one place only. For the order, the readings that R predicts (their constant part and the part linear in u) are moved
towards the leader's by sqrt(kappa_R). The predicted separation is a square, so the order sees kappa_R q_R(u) in place of
q_R(u). It is not a weight on the objective: because E_R is not linear in q, scaling q by kappa differs from scaling E_R by it.
It does not change

- a question's target, its gap, or whether it is open;
- the leader, or any score H;
- R's predicted voltage *levels* in the band constraint;
- the evidence sums: r and e always use the prediction without kappa.

kappa has no lower limit. With NOORD nothing is predicted, so every kappa stays 1.

## 4. DUAL: the end of every probing day

Algorithm 1's first tree is found again on all readings. The search loop of section 2 runs from it (giving T_N) and from the
day's leader (giving T_L). The result is T_L if H(T_L) < H(T_N) - 1e-9, else T_N. The 1e-9 only absorbs rounding. Scores are
compared at full precision; none of the margins above enters. Every method compared with PROP ends with this same code.

## 5. What is reported

- **MAST accuracy** (the accuracy): the share of customers kept when the fewest are removed so that the found and the true tree
  agree on the rest. Then the share of customers whose whole path is right, lines found, false lines, F1.
- **Certificates.** Eligible: every junction line of the reported tree, that is, every line that holds at least two others.
  Certified: every rival scores worse by m (no line there, any other line of its node, any one customer moved over its
  boundary). A certified line is correct or wrong by the truth. Certificates are reported after the accuracy; they never change
  the tree.
- **Money.** Committed: the price of the accepted offers. Settled: paid for the energy delivered. Comparisons use settled money.

## 6. The cases and the resources

- **A** (homes): 52 to 74 customers with recorded EDP load profiles. 40% of the homes take part, a quarter of them with a
  battery (3 kW, 6 kWh), the others with a deferrable load (2 kW, 2 kWh, at most a quarter of their consumption), which comes
  back with a half-life of an hour.
- **M** (microgrids): the same feeders; 60% of the customers have PV and a 4-hour battery behind their meter. A microgrid
  offers what its battery can hold for the hour on top of what it does anyway.
- **EDP-M** (real feeders): microgrids sized to each customer's own consumption. F101 and F34 at three times the load are
  supporting case studies.

A participant offers up to four sizes each way, k/4 of the most it can hold, with a price, and nothing below 0.01 kW. The
operator takes an offer or leaves it and never resizes one. Offers come from forecasts; the delivery follows the real load and
state of charge in quarter-hours.

## 7. The methods it is compared with

| Method | The day | Money |
| --- | --- | --- |
| NOORD | PROP's day without any order | none |
| RAND-H | random offers, in PROP's hours | what PROP settled, hour by hour |
| RAND-F | random offers, in as many hours drawn from the day | PROP's amounts, in random order |
| EXC | the most power that the money buys, in PROP's hours | what PROP settled, hour by hour |
| SB | no probing: the same score, the unions of nodes with up to 9 children only, and afterwards two removal steps (lines that chance explains, lines not decided at m) | none |

What a spending rule leaves unspent in an hour is carried to the next hour of its plan. NOORD, the three rules and PROP share
Algorithm 1, the offers, the limits and DUAL.

## 8. All settings

They are in one file, `ptid/prop/config.py`, in groups: Algorithm 1, Algorithm 2, the market and the homes' devices, decision
margins (statistical), solver limits (time and gaps) and numerical tolerances (rounding only). Every row stores them, and a row
with another, a missing or an unknown setting is refused. What defines a case is not in it: the feeders, profiles, cables,
fuses and microgrid sizes belong to the case's name (`resources/cases.py`).

A solver limit can decide a result, so each row also keeps how its solves ended. Two matter. An order may stop at 20 s, and then
it is the best order found by then, which depends on the computer's speed. On the 96 days at the adopted settings 1,399 of 2,238
orders stopped there. Runs that are compared therefore have to come from the same kind of computer under a similar load. The limit
stays at 20 s (decided on 2027-01-01): a limit in solver work would be another setting. A tree or node MIQP counts as proved at a relative gap of 1e-4, which is 0.4 to 0.7 H on the
evaluated cases.
