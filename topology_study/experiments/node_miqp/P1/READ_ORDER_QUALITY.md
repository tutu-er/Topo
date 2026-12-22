# Order quality check: result (2026-12-22)

**Read the "Subsequent findings" at the end too:** the verdict stands, the shares "proved within 1%" are lower.

How far are PROP's hourly orders from the best orders they could have been? Plan, rules and the changes made before the
run: `PLAN_ORDER_QUALITY.md`. Run on the server from 06:18 to 08:22 UTC on 2026-12-22, about 91 job-hours of the 118
approved. Development seeds 81-86 only. No rule of PROP was changed.

**Verdict by the fixed rules: "in between" for both sets.** In total PROP loses little (1% or less of the drawn hours'
value), but too many single hours lose more than 5% for "near-best" (allowed: 10%).

## The registered reading: drawn hours in which PROP's MIQP stopped at 20 s

| | A: homes | M: microgrids | near-best needs |
|---|---|---|---|
| hours used | 94 of 96 | 128 of 128 | |
| pooled found loss (95% interval) | 0.9% (0.3 to 2.2) | 0.5% (0.2 to 0.9) | at most 2%, upper limit at most 5% |
| hours that lose more than 5% | 11.5% (2.6 to 20.7) | 15.8% (9.6 to 22.3) | at most 10% |
| mean loss, every hour equal | 2.0% | 2.3% | |
| median loss; largest | 0.1%; 24% | 0.1%; 28% | |
| median proved loss | 0.2% | 0.3% | at most 10% for the statement on proofs |
| best order proved within 1% | 98.9% | 95.7% | |
| **reading** | **in between** | **in between** | |

## The same measures on every stopped hour

| | A: homes | M: microgrids |
|---|---|---|
| hours used | 476 of 479 | 824 of 824 |
| pooled found loss (95% interval) | 1.1% (0.6 to 1.7) | 0.6% (0.3 to 1.0) |
| hours that lose more than 5% | 11.5% (5.4 to 17.9) | 14.8% (10.4 to 19.6) |
| mean loss, every hour equal | 2.4% | 2.7% |
| median loss; largest | 0.1%; 75% | 0.3%; 86% |
| no better order found | 43% | 35% |
| mean loss in score units (m = 4.6) | 0.003 | 0.015 |
| best order proved within 1% | 99.6% | 94.8% |

## What it says

- **The large gaps were loose bounds.** PROP's MIQP stopped with median gaps of 27% (A) and 72% (M). The second formulation
  proves nearly all of these hours within 1%, and most PROP orders are at or near the optimum.
- **The losses sit in some hours.** In A all 55 of them are on the two larger layouts (68 and 74 meters), and their better
  orders use 11 customers instead of 7 at almost the same cost. PROP's search starts from the best order over six
  customers and does not get far from it in 20 s. In M there are 122 such hours, on all layouts, most often on the larger
  ones, with 4.4 customers instead of 3.3.
- **The second formulation is faster.** It proved 72% (A) and 56% (M) of the stopped hours within 20 s, PROP's own limit.
  It started from PROP's logged order, so this is not yet a test of it inside PROP. Using it in PROP would change the
  method and is the user's decision.

## What it does not say

- Whether better orders would give better trees. Neither set reads "material", so the closed-loop test of section 8 of the
  plan is not triggered.
- Whether the objective itself is right. V, B and U are all values of PROP's own objective.
- The pooled loss is dominated by a few hours: 5% of the stopped hours hold 42% (A) and 62% (M) of the value.

## Checks

| Check | Result |
|---|---|
| Rebuild: hours that match the log | 2299 of 2304; all 96 days |
| Order problems used | 2259 of 2264. The five others miss the logged value by 0.02 to 0.05 CNY (tolerance 0.01) |
| Seed 81's gate | 2 of 64 drawn hours failed (3%, allowed 10%) |
| Controls: 959 hours PROP had proved | none beats the logged bound by more than rounding (0.0005 CNY); largest loss 1.0% |
| Rivals changed by a time limit and put back (plan, change 10) | 12, on 9 days; none lost |
| Best order above the valid bound, or below PROP's | none |
| Solves | the second formulation reached its 300 s limit in 154 of 2259 hours; 129 needed PROP's own MIQP for up to 600 s as well |

**One day was run twice.** M1_0 of seed 85 ended with a programming error in the rebuild: its questions are built twice
in hour 0, and the log holds the second build only. It is the only such day. The fix (a63812e0) leaves the first build as
it is; the day was run again after seed 81 had passed, and all its hours match the log.

Readout: `diagnostics/order_quality.py read`. The rows are local (md5: 2235 hour rows `08df7bef`, the repeated day 24 rows
`88e3c6b0`).

# Subsequent findings (2026-12-22, after the result above)

Everything above is the result as first reported and is left as it was. This part was added after the formulation
comparison (`PLAN_FORMULATION_COMPARISON.md`, sections 7 to 9; result: `READ_FORMULATION_COMPARISON.md`).

**1. Gurobi can return a wrong bound for the second formulation.** The formulation is valid, but on small menus with a
known optimum the solver sometimes discarded the best branch and called a worse order optimal. The bounds of this check
rest on that formulation in most stopped hours, so all 2259 were computed again: variables rescaled, another solver seed,
PROP's order as the start, 0.1%, 300 s. The upper bound of an hour is now the least bound of PROP's own formulation, or
the **larger** of the second formulation's two.
- One of the 2259 first bounds was wrong: M2s_1 of seed 83, hour 13, "optimal" at 320.9 CNY, while an order worth 325.9
  exists. One of the 2259 new bounds was wrong as well, in another problem (M2p_0 of seed 86, hour 3: 3843 against 3871).
  The rule above catches both.
- In 26 more hours the bound rises by over 1%, because the new solve met its time limit.
- A better order was found in 51 hours, by more than 1% in one.

**2. Improvement found against the gap that remains.** U is the upper bound, B the best order known, V PROP's order; sums
over the hours in which PROP's MIQP had stopped, in % of U.

| | hours | found by longer solves, (B - V)/U | still open, (U - B)/U | best order proved within 1% (as first reported) |
|---|---|---|---|---|
| sample, A | 94 | 0.94 (0.26 to 2.25) | 0.17 (0.10 to 0.30) | 94.2% (98.9%) |
| sample, M | 128 | 0.45 (0.19 to 0.85) | 1.68 (0.18 to 3.62) | 93.1% (95.7%) |
| all, A | 476 | 1.07 (0.63 to 1.66) | 0.25 (0.13 to 0.39) | 95.8% (99.6%) |
| all, M | 824 | 0.62 (0.34 to 1.02) | 1.32 (0.20 to 2.67) | 93.7% (94.8%) |

The first column is a loss that is certain. The second is not a loss: it is what the bounds cannot rule out. In M it is
the larger of the two, and five hours hold half of it (94% of it in the sample).

**3. The registered criteria, unchanged, on the new values: still "in between" for both sets.**

| | sample, A | sample, M | all, A | all, M |
|---|---|---|---|---|
| pooled found loss | 0.9% (0.3 to 2.3) | 0.5% (0.2 to 0.9) | 1.1% (0.6 to 1.7) | 0.6% (0.4 to 1.0) |
| hours that lose more than 5% | 11.5% (2.6 to 20.7) | 15.8% (9.6 to 22.3) | 11.5% (5.4 to 17.9) | 14.8% (10.4 to 19.6) |
| no better order found | 43% | 37% | 42% | 34% |

**4. What changes in the text above.** "The large gaps were loose bounds" holds. "The second formulation proves nearly all
of these hours within 1%" holds with the lower shares of point 2. "It proved 72% (A) and 56% (M) of the stopped hours
within 20 s" counted solver statuses of the unscaled form from PROP's logged order; the direct comparison replaces it.
The rechecked bounds took 28 job-hours.
