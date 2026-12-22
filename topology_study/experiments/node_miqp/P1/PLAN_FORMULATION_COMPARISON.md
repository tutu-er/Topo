# Two formulations of the hourly order problem under the same 20 s: registration (2026-12-22)

(Done 2026-12-22; result: `READ_FORMULATION_COMPARISON.md`. Sections 1-6 are the registration, sections 7-9 the later changes.)

Requested by the user on 2026-12-22 after the order quality check (`PLAN_ORDER_QUALITY.md`, `READ_ORDER_QUALITY.md`):
compare PROP's formulation with the one built for that check, on identical problems and settings. **Written before the
server run.** An offline computing experiment: PROP stays as it is, no probing day is run, nothing is
frozen or confirmed, development seeds 81-86 only (93-94 untouched). Prior knowledge: the order quality check, in which
the second formulation ran for up to 300 s from PROP's logged order and proved 72% (A) and 56% (M) of the stopped hours
within 20 s. The tests of the code on the PC solved six of the 2259 hours with both forms (M1_1 of seed 81, hour 3; A1_0
of seed 81, hours 0-2; A2s2_0 of seed 84, hours 17 and 22); in the first the square form's order was worth 3.5% more,
the other five are hours that PROP had proved. All six are solved again in the run.

## 1. The problem and the two formulations

One hour's problem (paper, eqs. 13-15): choose at most one offer per customer, x in {0,1}^N, v = P x in kW, to maximise
psi sum_R w_R [kappa(delta_R, q_R(v)) - kappa(delta_R, q_R(0))] - c'x, with q_R(v) = (d_R + A_R v)' W_R (d_R + A_R v),
within the budget, the power cap, the transformer, at most 12 customers, and the voltage band of the leader and every
rival when anything is bought. Both formulations have exactly these limits and this objective, the same bounds on kappa
(tangents where delta_R >= 1/2, the piecewise-linear bound of `kappa_upper` below 1/2) and the same rounds: solve, add
the tangent or breakpoint at the order found, solve again. They differ in how q_R is written.

- **Product form (PROP):** q_R = c_R + l_R'x + x'H_R x with H_R = P'A_R'W_R A_R P. The solver relaxes and branches on the
  products x_a x_b of offers.
- **Square form:** q_R = c_R + l_R'v + sum_j s_Rj^2 with s_Rj = b_Rj'v, from the eigenvectors of A_R'W_R A_R. The solver
  relaxes each square by its chord and branches on the range of s_Rj. Squares worth less than 0.01 CNY together per
  question are replaced by their largest value, so the bound stays valid.

## 2. What is equal

| | both formulations |
|---|---|
| problems | the 2259 rebuilt order problems of the order quality check (96 days; 1133 of A, 1126 of M), read from the same files |
| menu, limits, objective, weights, delta_R | from the same objects; the limits are compared on random orders (section 5) |
| start | PROP's own: the exact best order over six customers (`shortlist_exact`), computed once per problem; its time is reported apart |
| time | 20 s in total over all rounds, building the model and the square form's range computations included |
| settings | gap 1%, one thread, 40 tangents, at most 12 rounds, a cut where the bound is more than 1e-6 above kappa, Gurobi 13.0.0 defaults otherwise, the same solver seed |
| machine | the same server type as PROP's days, 60 workers; both solves of a problem run one after the other on the same worker, in random order |
| order returned | PROP's rule: the last incumbent or the start, whichever is worth more by the original objective |
| score | the original objective and limits (`order_value`), never the solver's own value |

PROP's side is the unmodified production function at fbe496d. The square form is `order_quality.second_run` (gap, rounds
and cut threshold set to PROP's). Nothing is tuned after seed 81.

**Best known** = the most valuable order of the order quality check and of this comparison. Most best-known orders were
found by the square form (with up to 300 s), so losses are also given against the smallest valid upper bound, which
favours neither. Differences between the two do not depend on the reference.

## 3. Measures

A and M apart, over all problems; then the hours PROP's MIQP had stopped and proved, seed 81 alone, and the 248 drawn
hours. Intervals: bootstrap over the 24 (seed, day count) groups, 10 000 draws.

1. **Solution quality:** pooled, mean and median loss against the best known; share of problems losing more than 1% and
   5%; share at the best known; pooled loss against the smallest valid bound.
2. **Which returns the better order:** counts of better, worse and equal (more than 0.01 CNY and 0.01% of the value), and
   by more than 1% and 5%; groups better against worse, with a sign test.
3. **Bounds and gaps:** each one's own bound; own gap (U - V)/U: median, 90th percentile, pooled; share proved within 1%.
4. **Computing:** time limit rate, wall time (mean, quartiles, total), problems solved by only one of the two, and the best
   value reached after 1, 2, 5, 10 and 20 s.
5. **Repeat:** the 248 drawn hours with two more solver seeds.

## 4. The reading, fixed now

For each set, over all its problems, **"square better"** if all of these hold, **"product better"** if all hold the other
way round, **"mixed"** otherwise:
- pooled value: the interval of the square form's gain excludes 0;
- no more problems that lose more than 5%;
- more problems better by 1% than worse by 1%, and more groups better than worse with p < 0.05 (sign test);
- time limit rate: the interval of the difference excludes 0.

The reading is about solving PROP's objective. It cannot say whether better orders give better trees: that needs new
probing days, which this experiment does not run.

What I will recommend: "square better" in both sets: ask the user whether to try it inside PROP, first on seed 81.
"Mixed" or "product better" in either set: keep PROP's formulation. Either way the change is the user's decision.

## 5. Checks before and during the run

(On the PC, before the run: 469 random orders without a disagreement and 50 reduced menus without a failure, on A1_1 and
M1_1 of seed 81.)

1. **Same limits:** on random orders near the limits, each model with its binaries fixed is feasible exactly where the
   order keeps the exact limits (every fourth hour of all 16 seed-81 days).
2. **Same optimum:** on 20 reduced menus per seed-81 day (full enumeration known), both return an order within 1% of the
   optimum without a start, and no bound lies below the optimum.
3. **Seed 81 first.** Its 377 problems are solved, then checked: every row present and no error; no bound below the best
   known order, no order above the smallest bound of the order quality check (0.02 CNY or 1e-5); no last incumbent past a
   limit by more than the 2e-6 used there; no solve longer than 40 s; and where PROP had proved an hour and its form
   proves it here too, an order of the logged value within 1%. **Any failure stops the run** and is reported. The
   comparison's outcome on seed 81 plays no part in going on.
4. Then seeds 82-86 and the repeats; the same checks on their rows are reported.

## 6. Cost and files

At most 31 job-hours (25 for the comparison, 6 for the repeats), about half an hour of the server. Code:
`diagnostics/order_formulations.py`, `P1/order_formulations.sh`; rows in `~/runs/OFM` on the server, local copy
`runs_mirror/OFM` (not public). Result note: `READ_FORMULATION_COMPARISON.md`.

## 7. Changes before any registered problem was solved (2026-12-22)

Sections 1-6 are the registration of 072f0c0c, unchanged. Its first start on the server **stopped itself in the
preflight**: on one of the 320 reduced menus of check 2 the square form was "solved to optimality" at 33.7 CNY while the
optimum is 91.8. No problem of the comparison was solved.

**What was found.** The formulation is right: with the binaries fixed at the optimum, the model accepts it at its true value.
The solver's branching on the squares discards that branch. Its variables were badly scaled (squares down to 1e-10, voltage
coefficients down to 1e-8, against a tolerance of 1e-6). Reduced menus with known optimum, no start:

| | real size | responses scaled up 5 or 20 times |
|---|---|---|
| product form (PROP) | 0 wrong bounds in about 2000 | 0 in about 1900 |
| square form as used in the order quality check | 1 in about 2400 | 0.3 to 1.1% |
| square form, variables rescaled | 0 in about 2300 | about 0.1% |

Other settings (NumericFocus 1-3, tighter tolerances, no presolve, no cuts, finite or wider ranges) did not remove the
last failures. The product form is not exposed: products of binaries are linearised, so the solver never branches on a
square.

**Consequence for the order quality check.** Its orders, and so its losses and its verdict, are not affected: every order is
scored with the original objective. Its bounds rest on the unscaled square form in most stopped hours, so "proved within
1%" needs a new proof. Nothing known contradicts them: no order from any solve lies above one.

**Changes**
1. The square form is `order_formulations.square_run`: the same formulation with every s_Rj divided by its largest value,
   every voltage row by its largest coefficient, rows left out that no order can break, and no second cut at the same q
   (the old code went on adding cuts at rounding level until the time limit).
2. Check 2 becomes: no wrong bound and no order more than 1% short in a finished solve, for either form, on 2560 new
   reduced menus of real size. 1280 amplified menus are reported beside it and do not stop the run.
3. Wrong bounds are a measured result. A bound below the best known order (0.02 CNY or 1e-5) counts as no proof for its
   form. In seed 81's checks one wrong bound of the product form, or more than 1% of the square form's, stops the run.
4. **Recheck of the order quality check:** after the comparison every one of its 2259 bounds is computed again with the
   rescaled form (from PROP's order, 0.1%, 300 s, another solver seed). The new U is the least bound of the product form
   or the larger of the square form's two, whichever is less; the new B is the best order of all solves. The registered
   measures are then given both as reported before and with the new B and U.
5. The product form's order may not lie above the bound PROP logged (this replaces the comparison with the old U).

At most 24 job-hours more (the recheck). Everything else stays as registered.

## 8. A limit for solver errors, before any registered problem was solved (2026-12-22)

The second start (c460117d) stopped itself in the preflight too: with "no failure" required, the rescaled square form
failed on 2 of the 2560 new menus of real size (once a bound 15% too low, once the solver called a feasible problem
infeasible) and on several of the 1280 amplified ones. The product form failed on none. Again no problem of the
comparison was solved.

A larger test followed (2730 menus of real size and 1780 amplified ones, six variants: also q and the evidence in units of
1/1000, and without dual reductions). At real size there was one failure in all, of a rescaled variant; among the
amplified menus every variant had one or two, **the product form one**. No variant is measurably better. A small rate of
solver errors remains in both forms, larger where squares are branched on: at real size 2 in about 9000 menus for the
rescaled square form, 0 in about 7000 for the product form.

**Changes**
1. The square form stays as in section 7. No further tuning.
2. Check 2 allows failures on at most 5 of 2560 new menus (0.2%) per form; both counts are reported.
3. A solve without any bound counts as a wrong bound: no proof, and the start is the order returned.
4. No conclusion rests on one square-form bound: see section 7, change 4.

## 9. A fault in the square form's code, and a second run of it (2026-12-22)

Written after seed 81's rows were read and while seeds 82-86 were running, before any of their rows was looked at.

The third start (8b32bdea) passed its preflight (2560 menus of real size: product form 0 failures, square form 3; the
square form failed on 3 of the 1280 amplified menus) and seed 81's checks (377 rows, no error, no wrong bound).

**The fault.** After each round PROP's `order_miqp` gives the order it found to the next round as its start. The square
form, taken from the order quality check, does not. When its second round met the time limit it could end with a worse
order than the first round had found: in 30 of seed 81's 377 problems it returned over 1% less than it had found, 18
times just the start. Section 2 says that both forms follow the same rules, so this is an error in the comparison and it
works against the square form. (The order quality check is not affected: there the best order of all rounds counts, and so
it does for the best known orders here.)

**What is done**
1. The registered run goes on unchanged to its end. The reading rule is applied to it and reported **as registered**.
2. Then the square form alone is solved again on all 2259 problems, and the drawn hours with solver seeds 1 and 2, with
   each round's order handed on (`order_formulations.py hand`, `P1/order_handed.sh`). Nothing else changes. The product
   form's rows are those of the registered run. Same machine and 60 workers, but the two forms no longer alternate.
3. The same rule is applied to this **corrected** run. Both results are given wherever one is given. The corrected one is
   not independent of seed 81: the fault was found there. It is therefore also given for seeds 82-86 alone.
4. The best known orders and least bounds come from all solves of both runs and are the same for both tables.
5. The recommendation of section 4 now needs the corrected run's verdict in both sets; if the registered run's differs, the
   report says so.

Cost: at most 15 job-hours, about 10 minutes of the server.
