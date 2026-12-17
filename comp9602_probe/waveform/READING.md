# Prior work, project scope and course connections

The comparisons refer to the indicated passages of full texts, including
author preprints. They are not inferences from abstracts or titles. The
citation numbers match the English paper. This is a focused literature
check for a course project. It provides a basis for distinguishing the
formulation from these studies, without establishing priority over all
experimental design literature.

## Feeder probing and reconstruction

1. [Cavraro and Kekatos, Theorem 1 and discussion, manuscript p. 6](https://arxiv.org/pdf/1802.06027#page=6).
   Full row rank, leaf access and observation of the full voltage vector
   give a noiseless topology result. Our target is one omitted segment.
   The rank-one counterexample uses the two visible old resistances
   under a specific pattern of partial access.
2. [Bhela, Kekatos and Veeramachaneni, Part II, equations (6)–(12)](https://arxiv.org/pdf/1806.08836#page=3).
   Their safety screen and diversity optimization address learning
   unknown loads. Here the voltage screen covers the whole command
   envelope at one given forecast. Each profile is valued by how far
   apart fitted local wiring maps remain.
3. [Taheri, Kekatos and Cavraro, Sections II–III, (18) and (21)](https://arxiv.org/pdf/2004.02370#page=3).
   Mixed-integer fitting and a radiality restriction address recovery
   from probing data. In this project the operator lists candidate
   groups before collecting the new observations. No binary variables
   are required to produce the probing commands.

## Model discrimination and convex testing

4. [Harman and Müller, Sections 2.1–2.3, Proposition 2.1](https://pmc.ncbi.nlm.nih.gov/articles/PMC9328432/).
   Both competitors can change their nominal parameters. Their
   approximate squared discrimination criterion is concave in design
   weights. We also refit both sides. The Gram variable here retains
   signed cross-products and controls a family of simultaneous tests.
5. [Skanda and Lebiedz, (36) and Algorithm 1, pp. 11–13](https://arxiv.org/pdf/1101.3663#page=12).
   Their dynamic experimental design motivates exchanging adverse
   parameter realizations. The static linear setting here makes each
   refit a bounded least-squares problem, and supports globally valid
   lower bounds by LP prices.
6. [Cheong and Manchester, Sections IV–V and Algorithm 1](https://arxiv.org/pdf/1310.7262#page=6).
   Their input lift can drop a rank-one condition. They discuss
   rank reduction and sampling. With equal-precision independent
   static columns, an m by m Gram matrix has a feasible square root
   whenever T is at least m. This factorization would not settle a
   general dynamic input problem.
7. [Goldenshluger, Juditsky and Nemirovski, Gaussian case, Section 2.3.1](https://arxiv.org/pdf/1311.6765#page=5)
   and [Section 3.2, equation (29) and Proposition 3.3](https://arxiv.org/pdf/1311.6765#page=19).
   Closest convex mean sets, detector shifts, worst row sums and price
   balancing have precedents. They optimize exponential risk bounds
   for assembled tests with a Perron eigenvalue formula. Here each
   distance varies with the same physical power Gram matrix. The
   individual Gaussian tail is used for each side of a pair. The
   aggregate is still a union bound. Equations (9)–(12) link the
   price of one directional margin to the value of every power
   direction. Equation (18) rules out one side of the disk for a
   specified error target on the six-home example.

The project contribution is this combined local design and the
derivation of physically testable implications. The PSD cone, closest
points, normal tails, KKT equations and cutting planes are established
tools. The independent semidefinite cross-check is a validation device.

## Local evidence and course material

8. The [input manifest](../source_lock.json) pins Topo
   `65a72617c7cb2cd28b4e9846888ee585bdc62353`. The base circuit,
   simulator, forecast, noise convention, 3 kW headroom, score and
   engineering ranges are inherited. The repeated matched windows,
   quadratic effort budget, response projection check, profile and
   threshold co-design, tests and plots belong to the course experiment.
   The base case was used during development. Its frequencies are
   illustrative. Archived decisions about other feeders are not labels.
9. Chuan Wu, *COMP9602 Optimization*, HKU, Fall 2026. The following are
   PDF page numbers in the lecture files, not report section numbers.

| Lecture | Pages | Use in the project |
| --- | --- | --- |
| 2, convex sets | 7, 16, 22 | PSD cone, intersections and separating supports |
| 3, convex functions | 6, 20 | Epigraphs and operations preserving convexity |
| 4, convex programs | 6–11 | Convex constraints and global optimality |
| 7, duality I | 13–18 | A valid Lagrangian lower bound and LP duality |
| 8, duality II | 5–6 | Interpretation of a multiplier as a marginal value |
| 9, duality III | 6–11 | Complementary slackness and stationarity |
| 15, localization | 3–6 | Separating inequalities and the cutting-plane oracle |

The assignment brief (pp. 1–3) asks for a new problem, literature
comparison, modeling, algorithm design, correctness and performance,
and a numbered bibliography in at most five IEEE double-column pages.
The 5% line, four comparisons and electrical assumptions are choices
for the example. They are not marking criteria.
