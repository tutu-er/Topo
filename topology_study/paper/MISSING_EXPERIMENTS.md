# Missing experiments, ranked

What the revised paper still cannot claim, most important first. The rows marked done are finished; nothing else has been started. Job-hours (job-h) are
computed from PROP's stored times: x + 0 at 5, 6, 8 days 0.77, 0.40, 0.24 h a case; a probing day with its day end about
1.1 h (M 1.07, A 0.82; RAND up to 1.3). The usual server runs 56 jobs at once, so 56 job-h are about one hour, plus the
longest single job.

| Rank | Experiment | Closes | Runs | Job-h | Server hours |
|---|---|---|---|---|---|
| done | **Order MIQP quality** (2026-12-22) | PROP's orders lose 1.1% (A) and 0.6% (M) of the value of the stopped hours, but 12% and 15% of these hours lose more than 5%; reading "in between". Open: whether better orders give better trees | `experiments/node_miqp/P1/READ_ORDER_QUALITY.md` | 91 used | 2 used |
| done | **Two order formulations at 20 s** (2026-12-22) | the square form is better in M, "mixed" in A; by the registered rule PROP keeps its form. Wrong solver bounds: rare, square form only on problems of real size | `experiments/node_miqp/P1/READ_FORMULATION_COMPARISON.md` | about 60 used | 1.7 used |
| done | **More voltage noise, other cabinet cables, and other layouts with PROP** at 8 + 0 (2026-12-23) | PROP holds with cables x2 (99.1%) and on other layouts (99.4%), degrades at noise x1.5 (91.7%) and cables x0.5 (80.4%), fails at noise x2 (76.4%); better than SB everywhere | `experiments/node_miqp/P3/READ_ROBUSTNESS.md` | 432 used | 7.5 used |
| done | **Real feeders with their own loads (P1.4), passive part** (2026-12-23) | PROP keeps 71 / 78 / 82% of the meters of seven real feeders at 8 / 12 / 16 days, SB 45 / 46 / 48% (18 runs repeated after a solver fault); two feeders stay below 60%; loads balanced, so nothing on unbalance | `experiments/node_miqp/P3/READ_REAL_FEEDERS.md` | 121 used | 3.7 used |
| done | **One probing day on the real feeders** (6 + 0, 5 + 1, NOORD; 2026-12-24) | a gain from the orders is not shown: 70.6% against 71.0% without orders, -0.4 points [-1.6, 1.1]; the orders add little evidence to the missing lines | `experiments/node_miqp/remaining/READ_REMAINING.md`, P1.1 | about 260 used | - |
| done | **Two and three probing days on the real feeders** (5 + 2, 5 + 3 with and without orders, 7 + 0; 2026-12-25) | a gain is not shown by the rule: 76.2% after 5 + 3 against 70.9% at 8 + 0, +5.3 points [-0.7, 11.1], and 72.3% without orders, +3.9 [-0.5, 7.9]; it lies on two of seven feeders | `experiments/node_miqp/remaining/READ_REMAINING.md`, P1.1b | 242 used | 11.6 used |
| done | **More days under more noise** (2026-12-24) | at 1.5 times the noise 18 days give 99.1%, against 99.2% after 8 days at normal noise and 93.1% after 8 noisy days; the evidence grows as T / sigma^2 (ratio 0.99) | `experiments/node_miqp/remaining/READ_REMAINING.md` | see the queue | in the queue |
| done | **Probing day on the other layouts** (5 + 1; 2026-12-24) | the whole framework holds there: 99.6% with the orders, 98.5% without, +1.1 points [0.2, 2.5]; no wrong certificate on PROP's day | `experiments/node_miqp/remaining/READ_REMAINING.md` | 204 used | in the queue |
| done | **Value of evidence** psi x 1/4 and x 4 on the M set (2026-12-23) | accuracy is the same (99.6%) at a quarter and at four times the value; spending 18% less and 5% more; one false certificate at each, the same line | `experiments/node_miqp/remaining/READ_REMAINING.md` | 130 used | in the queue |
| done | **Votes and swaps ablated**, 8 + 0 and 6 + 0 (2026-12-24) | no loss of accuracy is shown without either; without the votes 148 of 192 first problems stop at the hour; without swaps 0 cases better, 4 worse at 8 + 0 | `experiments/node_miqp/remaining/READ_REMAINING.md` | 301 used | in the queue |
| done | **Transfer (P1.5)**: every method on the data each probing rule produced (2026-12-23) | the method makes the large gain (42 to 44 points over SB on every data set); PROP's data add 1.4 to 3.8 points to every method but the best builder | `experiments/node_miqp/remaining/READ_REMAINING.md` | 93 used | in the queue |
| done | **Unmetered load with PROP**, 8 + 0, 24 cases (2026-12-24) | found in all 24, placed right in 23, no accuracy lost; Appendix B | `experiments/node_miqp/remaining/READ_REMAINING.md` | 14 used | in the queue |
| done | **Greedy union search in place of the node MIQP** (a labelled baseline, inside PROP), 8, 6 and 5 + 0 (2026-12-25) | by the rule the exact search improves the accuracy, +1.1 points [0.2, 2.5] over the three lengths, 19 cases better and 11 worse (p = 0.20); uneven, mostly eight runs; the same tree in 257 of 288 | `experiments/node_miqp/remaining/READ_REMAINING.md`, P4.3 | 65 used | 1.7 used |
| last | **Independent confirmation**, seeds 93-94, after a freeze | every number is development evidence | 32 cases: 5, 6, 8 + 0; NOORD; PROP; eight baseline days | about 400 | 7 to 9 |

The rows of 2026-12-23 to 25 ran in one queue, which has ended:
`experiments/node_miqp/remaining/PLAN_REMAINING.md`.

No development experiment is open. What must be settled before a freeze is in `ASSESSMENT.md`. Confirmation comes last because any
later change of the method would void it. Phase imbalance is outside the scope of the method (balanced DistFlow; the user, 2026-12-24) and is not a missing experiment.
