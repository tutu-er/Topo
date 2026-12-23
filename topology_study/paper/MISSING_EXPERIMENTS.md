# Missing experiments, ranked

What the revised paper still cannot claim, most important first. The first two are done; nothing else has been started. Job-hours (job-h) are
computed from PROP's stored times: x + 0 at 5, 6, 8 days 0.77, 0.40, 0.24 h a case; a probing day with its day end about
1.1 h (M 1.07, A 0.82; RAND up to 1.3). The usual server runs 56 jobs at once, so 56 job-h are about one hour, plus the
longest single job.

| Rank | Experiment | Closes | Runs | Job-h | Server hours |
|---|---|---|---|---|---|
| done | **Order MIQP quality** (2026-12-22) | PROP's orders lose 1.1% (A) and 0.6% (M) of the value of the stopped hours, but 12% and 15% of these hours lose more than 5%; reading "in between". Open: whether better orders give better trees | `experiments/node_miqp/P1/READ_ORDER_QUALITY.md` | 91 used | 2 used |
| done | **Two order formulations at 20 s** (2026-12-22) | the square form is better in M, "mixed" in A; by the registered rule PROP keeps its form. Wrong solver bounds: rare, square form only on problems of real size | `experiments/node_miqp/P1/READ_FORMULATION_COMPARISON.md` | about 60 used | 1.7 used |
| 2 | **More voltage noise and other cabinet cables with PROP** at 8 + 0, with SB; planned 2026-12-23, waits for approval (`experiments/node_miqp/P3/PLAN_ROBUSTNESS.md`) | all robustness results are from earlier arms | noise x1.5 and x2, cables x0.5 and x2, 96 cases, 2 arms; with row 4 at 8 + 0 | 409 to 539 with row 4 at 8 + 0 | 7 to 10 |
| 3 | **Real feeders with their own loads (P1.4)**: 8 + 0, 6 + 0, 5 + 0, 5 + 1, NOORD, baselines | four synthetic layouts only; no realistic network | 16 cases | about 60 | 1 to 2 |
| 4 | **Other layouts with PROP**, at 8 + 0 (in row 2's plan), then 5 + 1 | the panel used 240 s limits (arm WG) | 48 cases | about 90 for 5 + 1 | 2 |
| 5 | **Value of evidence** psi x 1/4 and x 4 on the M set | one operating point of cost against accuracy; 67% of the spend on M days with a leader change comes after the last change | 48 cases x 2 | about 105 | 2 to 3 |
| 6 | **Votes and swaps ablated**, 8 + 0 and 6 + 0 | both are measured only from pass logs or with earlier arms | 96 cases x 2 arms x 2 points | about 125 | 2 to 3 |
| 7 | **Transfer (P1.5)**: every passive method on the data each probing rule produced | whether the probing data or the method makes the gain | 96 cases x 4 data sets | about 90 | 2 |
| 8 | **Unmetered load with PROP** | Appendix B has no result for PROP | 24 cases, three load places, 8 + 0 | about 20 | < 1 |
| last | **Independent confirmation**, seeds 93-94, after a freeze | every number is development evidence | 32 cases: 5, 6, 8 + 0; NOORD; PROP; eight baseline days | about 400 | 7 to 9 |

Rows 2 to 4 decide what the paper may claim about robustness and networks, so they come before a freeze.
Rows 5 to 7 strengthen single paragraphs. Confirmation comes last because any change made after rows 1 to 6 would void it.
Costs in rows 3 and 7 follow the estimates in `experiments/node_miqp/INVENTORY.md`. Row 2 was first estimated at 60 job-h; with noise the node
MIQPs take far longer, so its cost was simulated again from stored solve times (2026-12-23). Model mismatch (unbalance) is not in row 2.
