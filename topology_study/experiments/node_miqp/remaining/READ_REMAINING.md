# Results of the remaining development experiments

Written group by group as the queue finishes them (`readout.py`, readings registered in PLAN_REMAINING.md). Development seeds 81-86 only.
Seed 81 is the small test of each experiment. The readings that count are those over all its cases.

## P2.1 Transfer: every method on every rule's data

**Seed 81 (16 cases, interim, 2026-12-23 16:15 UTC).** 160 jobs, no failure, digests equal. MAST (%), by method and data:

| Method | no orders | RAND-H (5) | RAND-F (2) | EXC | PROP |
|---|---|---|---|---|---|
| RNJ, tuned | 46.2 | 46.9 | 48.3 | 42.1 | 47.1 |
| RG, tuned | 36.0 | 39.5 | 38.1 | 36.1 | 40.1 |
| best of nine builders (chosen with the truth) | 16.6 | 16.8 | 16.7 | 16.5 | 16.8 |
| SB (first repetition) | 56.2 | 56.3 | 53.9 | 56.5 | 56.7 |
| Algorithm 1, one start | 98.1 | 99.0 | 98.9 | 99.3 | 99.2 |
| Day end with both starts | 98.4 | 99.2 | 99.3 | 99.3 | 99.8 |

- Method effect (both starts less SB, same data): 42 to 45 points on every rule's data, all intervals above 0.
- Data effect (PROP's data less no orders): +1.4 points [0.4, 2.3] for both starts, +1.1 [0.4, 1.7] for Algorithm 1, +4.0 [0.3, 8.6] for RG;
  not shown for RNJ, SB and the builders. With 16 cases in four groups the intervals are rough.
