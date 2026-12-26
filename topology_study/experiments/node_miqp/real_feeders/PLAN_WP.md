# A width price from what noise can gain (WP): plan

Registered 2026-12-26, 02:20 UTC, before any accuracy of the new rule was computed (the user: "Yes, width price"). Development evidence only. It runs on the PC, on stored readings and stored runs. PROP (fbe496d) does not change; the new rule is a
separate function used by the test. No server, no paper work, no freeze or tag, seeds 93-94 and the reserved feeders untouched.

## Question

PROP charges every new line, on top of the line price beta, the width price w = 0.5 ln(2^c - c - 2), c = the number of branches of its node. On F34, F95 and F36 this price refuses lines that the readings show (REPORT_RF.md, REPORT_RF6.md).
On F83, F101, F100 and F397 it keeps out lines that only fit the noise. Can a price calculated from the feeder's own loads do both?

## Why the present price may be too high

The price is for choosing the best of about 2^c unions. If the unions were independent, noise alone would gain about ln(2^c) at best. But they are not: many share most of their load, so they fit the noise in nearly the same way. How much the best union gains from
noise can be calculated for a node: it depends on the tree, the node, the loads and the noise level, not on the truth.

## The rule

**G** = the largest drop of RSS/2 over all unions of the node's branches (2 to c - 1 of them), on readings made of the fitted tree and fresh noise. The tree's other impedances are fitted again.

**NOISE: w = max(0, q95(G) - beta).** So a line enters only if it gains more than noise alone gains in 95 of 100 cases at this node, and never for less than beta. The level of 95% is the usual one and is not tuned. 400 noise records per node.

- c and the tree are those of the scan that generated the line, as in PROP. Everything else of PROP stays the same.
- G is calculated by `wp_noise.py`: every union as a quadratic form; up to 17 branches all unions, above it the best of 20 single-branch ascents (on nodes of 12 to 17 branches
  equal to the enumeration in nearly all draws; `wp_noise.py test`). Above 25 branches 100 noise records instead of 400, to save time: the lines found there gain tens to thousands, so their price hardly matters.
- The fast calculation lets the impedances of the other lines go below zero, which the method's own fit does not. It therefore gives G a little too high: the rule is on the careful side.

Rules compared:

| name | w |
|---|---|
| NOW | PROP's: 0.5 ln(2^c - c - 2) |
| **NOISE** | max(0, q95(G) - beta), the candidate |
| NOISE99 | the same with q99: a stricter level, as a sensitivity |
| NONE | 0: the other end |

## Step 1: how large is G?

For the nodes of all stored PROP runs: q95(G) - beta beside the present w, against c. Seen before this plan: a trial on F36's true tree at 8 days (q95 of G: 7.8, 8.1, 7.1, 10.2 at nodes of 12, 13, 14, 17 branches; beta about 7).

## Step 2: replay of the stored runs

Line generation does not use the width price; only the Re-selection does. So with the same first tree, pass 1 generates the same lines under every rule. The stored logs hold these lines, their node widths and gains.

- **Runs**: the 56 real-feeder runs (seven feeders, two draws, 8 / 12 / 16 / 20 days) and the 96 synthetic development cases (seeds 81-86) at 8 and at 6 days.
- In every pass the Re-selection is solved again with each rule's prices. **Check**: with NOW it must give the stored tree.
- If a rule gives the stored selection in every pass, its run is the stored run.
- Synthetic cases: complete runs without the width price are stored too (arm W0T). Where a rule's selection leaves PROP's path but meets W0T's, the replay goes on there.
- **If a selection is new**, Algorithm 1 goes on from it with its own code and the rule's prices: swaps, polish, further passes. On the PC a node problem gets 20 seconds (PROP: up to an hour). To see what this limit costs, the same runs go on with NOW from the same pass, too.

## Measures

MAST accuracy first, then right path, F1, false lines, H. Feeder by feeder; the unit of the interval is the feeder (seven). Solver: node problems proved and stopped.

## Rule of reading, fixed now

**Worth complete runs (on the server, with the user's word)** if all three hold for NOISE less NOW:

1. real feeders: at least +2.0 points in the mean over the 56 runs (choosing between NOW and NONE with the truth gives +4.8);
2. none of F83, F101, F100, F397 loses more than 2.0 points in the mean of its eight runs;
3. synthetic cases: not below NOW by more than 0.2 points at 8 days and at 6 days.

**Not worth it** if the gain is below 1.0 point or if 2 or 3 fails. Otherwise **unclear**. The 95% interval over the seven feeders is reported beside it.

This is a test on runs that have been looked at many times. Even a pass is no adoption: that needs complete runs with noise records that nobody has seen.

## Predictions

- q95(G) - beta is below the present price at every node of 10 branches or more: about 0 to 1 at 12 branches, 2 to 4 at 17 to 25.
- NOISE changes the selection in 15 to 25 of the 56 real-feeder runs and in fewer than 15 of the 192 synthetic ones.
- Real feeders +2 to +4 points, most of it on F34 and F95. F397 loses 1 to 3 points. Synthetic cases within 0.3 points of NOW.
