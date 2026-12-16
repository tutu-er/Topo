# Reading record for joint action and decision design

The comparisons in the paper use passages in the full texts. The study
focuses on specific design choices. It cannot establish that nobody has
ever solved any equivalent mathematical problem.

* **Power systems.** The [binary reading record](../READING.md) links
  Cavraro and Kekatos, Theorem 1 and Section III-C, and Bhela et al.,
  equations (6)–(12). The former gives sufficient recovery conditions
  in a noiseless regime. The latter screens perturbations and spreads
  responses to learn loads. Our unknown is the membership of an
  additional shared path. Both actuation and reading rights are limited.
* **Model discrimination.** The same record links Harman and Müller,
  Sections 2.1–2.3 and Proposition 2.1, and Skanda and Lebiedz,
  equation (36) and Algorithm 1. These motivate symmetric minimum
  distance, common nuisance parameters and adding adverse scenarios.
  [The multiple-tree reading record](../multi/READING.md) identifies
  Nitinawarat, Atia and Veeravalli, Theorem 1, for the known-law
  asymptotic action-frequency comparison. These sources motivate the
  maximin control. The finite per-tree probability target gives the
  design freedom to split each physical separation asymmetrically.
* **Risk allocation.** Goldenshluger, Juditsky and Nemirovski,
  [Hypothesis testing by convex optimization](https://arxiv.org/pdf/1311.6765),
  Section 2.3.1 and Section 3.2, Proposition 3.3 and surrounding
  discussion on pp. 18–20, give Gaussian nearest points and shifts of
  pairwise detectors. Their construction uses an eigenvector to balance
  exponential bounds. Ono and Williams,
  [Iterative Risk Allocation](https://groups.csail.mit.edu/mers/papers/Ono-Williams_CDC08.pdf),
  Theorem 1 on PDF p. 3, split a joint chance constraint across events
  in predictive control. See also the
  [CDC proceedings record](https://doi.org/10.1109/CDC.2008.4739221).
  Here a separate risk limit applies to each retained tree. The two
  margins on every edge draw from the same distance budget. We design
  that budget through physical measurements and use Gaussian tails.
* **Testing lower bound.** The [multiple-tree record](../multi/READING.md)
  identifies the passages in Polyanskiy, Poor and Verdú on binary tests
  defined by individual declarations. Our common flat-tree witness and
  tangent lower bound are evaluated for the explicit six-home menu.
* **Local physical model.** The [simulator lock](../source_lock.json)
  and [original reading record](../READING.md) identify the Topo
  implementation and historical N6 proposals used here.

## Connections to the course

The local COMP9602 Fall 2026 slides were checked against the formulation.
Numbers below refer to the numbered slide PDFs and their PDF pages.

| Material | Use here |
|---|---|
| Lecture 3, pp. 26–27, lecture 6, pp. 7–8 | Perspective, convex epigraphs and the two rotated cones in the distance constraint |
| Lecture 7, pp. 5–7 and 16–17, lecture 8, p. 4 | Lagrangian, Slater condition and strong duality |
| Lecture 9, pp. 7–10 | Optimality conditions linking the two margins on each pair |
| Lecture 11, pp. 9–12 | Newton systems, a quadratic model and a step-size check |
| Lecture 15, pp. 3–7, lecture 16, pp. 6–9 | Cutting planes and primal decomposition |
| Boyd and Vandenberghe, [Convex Optimization](https://web.stanford.edu/~boyd/cvxbook/), §5.8.3, printed p. 263 | Farkas' lemma for the linearized improvement system, an extension of the lecture treatment |

The paper develops the scaled-exposure formulation, the loss identity,
the analytic curvature and the transfer crossover for the stated
feeder model. Farkas' lemma, convex perspectives, nearest-pair testing
and supporting planes are established tools. The new comparison is
about which measurements are worth buying once decision margins are
variables in the same optimization.
