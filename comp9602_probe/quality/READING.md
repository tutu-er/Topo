# Literature, lecture pages and the model

Numbering follows the five-page report. The comparisons below use the relevant sections of the full texts, including open manuscript versions. The links point to those versions, whose page numbers may differ from the journal editions. This is a focused comparison for the course problem. The derivations in the paper and the tutorial establish the results for this model.

## Power-network experiments

1. [Cavraro and Kekatos, Theorem 1](https://arxiv.org/pdf/1802.06027#page=6). Full leaf excitation with independent probing directions and complete voltage measurements gives a sufficient recovery result for a radial network. Here the target is one line. The disputed edge creates an all-ones response on a subset of laterals. Full rank is derived as a necessity for *minimum energy* under mixed quality in Section V-C. It is unnecessary for mere detection.
2. [Bhela, Kekatos and Veeramachaneni, Part II, pp. 2–4, Eqs. (6)–(12)](https://arxiv.org/pdf/1806.08836#page=3). Feasibility and state separation guide injection design for learning loads. The exercise here prices the squared amplitudes and allows arbitrary real columns. This permits exact signal recovery from a positive semidefinite matrix. Hardware restrictions are checked separately for the two AC examples.

## Model discrimination and sensor uncertainty

3. [Harman and Müller, manuscript pp. 7–8, 16](https://arxiv.org/pdf/1709.10320#page=8). Refitting the two competing mean models makes the discrimination criterion symmetric. The manuscript title differs from the journal title in the bibliography. Here both feeders refit the local gains but each must explain the complete trial matrix. Letting gains vary between trials would break the identification argument.
4. [Skanda and Lebiedz, pp. 11–13, Eqs. (36)–(40), Algorithm 1](https://arxiv.org/pdf/1101.3663#page=12). An exchange method adds adverse points for a nonlinear dynamic problem. This handles richer dynamics. A local solution of the adverse search can leave a global bound open. In the course problem two analytic fits give a global upper bound after permutation averaging.
5. [Cheong and Manchester, Algorithm 1 and the discussion of recovery](https://arxiv.org/pdf/1310.7262#page=6). The input discrimination problem uses a semidefinite relaxation and randomized signal recovery. In Section IV here the choice of trial count makes the Gram substitution exact. The private random number belongs to the final statistical decision.
6. [White et al., Sections 2.3 and 2.3.1, Eqs. (9)–(16)](https://arxiv.org/html/2604.14497v1#S2.SS3). Sensor placement is optimized under failures using covariance criteria and an average over scenarios. The authors discuss other risk measures and local minima caused by the penalty for fractional placements. The present problem keeps the sensors, chooses real inputs and quantifies what happens if precision information reaches the decision maker after probing.

## Decisions with incomplete distributional information

7. [Lanckriet et al., Theorem 2, p. 558](https://www.jmlr.org/papers/volume3/lanckriet02a/lanckriet02a.pdf#page=4). Moment information leads to a tractable problem for deterministic hyperplanes. In the course game an input moves two sets of means and the decision may be randomized.
8. [Nishiyama, Theorem 1, p. 2](https://arxiv.org/pdf/2212.05820#page=2). The sharp total variation bound motivates a common atom for a pair of scalar distributions. Section III lifts two-point laws to the whole record and gives a uniform upper bound for a clipped affine rule. For the blind test, the shared record can have different masses under two different precision patterns. Equation (16) uses both masses.
9. [Mazuelas, Romero and Grünwald, Section 2 and the deterministic risk comparison](https://www.jmlr.org/papers/volume24/22-0339/22-0339.pdf#page=4). Randomized rules can have a better worst-case guarantee. Section III derives the exact risk for this particular moment set. A separate issue is whether a single fixed score can be recalibrated after the precision report. The counterexample in Section VI-A uses the *same* precision pattern for both labels and admits any decision function of the score and flags.

## Course and symmetry

10. Chuan Wu, COMP9602 Optimization, Fall 2026. The following page references are PDF pages in the local lecture decks. The project brief, pp. 1–3, sets the reporting and evaluation criteria.

| PDF pages | Idea | Report application |
|---|---|---|
| Lecture 2, pp. 7, 21 | Semidefinite order and separating hyperplanes | The covariance bound and the closest-pair score in Section III |
| Lecture 3, pp. 9–10 | First-order convexity | The normal direction separates both sets of means |
| Lecture 6, pp. 17–19 | Semidefinite programming and eigenvalues | Gram design (8) and a separate block SDP for validation |
| Lecture 7, pp. 13–17 and Lecture 8, p. 7 | Weak duality and saddle points | Endpoint adversaries give an upper bound for every feasible input |
| Lecture 13, pp. 11–13 | Stopping on a primal and dual gap | Exact rational interval (13) and the convergence plot |
| Lecture 14, pp. 3–4, 7–8 | Supporting functions and optimality | The two slopes in (10)–(13) |
| Lecture 15, pp. 12–13 | Scalar bisection | The sign of the derivative locates the best correlation |

11. [Permenter and Parrilo, Introduction, p. 1](https://arxiv.org/pdf/1608.02090#page=1). Averaging over a symmetry group is one way of reducing a semidefinite program. It establishes that a symmetric optimum exists. Uniqueness here needs equality at every permutation of the adverse fit and a swap of two unequal precisions. This step explains why even a small quality contrast can change the exact rank.

## Data and contribution

12. Topo revision `65a72617c7cb2cd28b4e9846888ee585bdc62353`. The full project pins it in `prepare.py`. The experiment reuses the feeder generator in `cutprobe/feeder.py` and the fixed-tree history score in `probe/model.py`. [The exporter](../silent/source.py) generates the two QR files. [The replay](replay.py) exports voltage records from the nonlinear model and then performs a separate paired simulation. The quality caps and the half-budget setting are explicit modeling choices.

The course contribution is the joint design of a shared-line experiment and a rule that may change its reading weights after the probes are fixed. The calculations price three choices under the same conditional error limits. The detector can use the whole record with flags, one fixed score with flags, or the whole record without flags. The sharp equalities, the rank requirement and the count of linear summaries in the tutorial use this specific response and uncertainty set. The general tools above have their own sources.
