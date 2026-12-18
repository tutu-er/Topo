# Reading guide for the priced subset game

Numbers match the [English paper](report/main.tex). Items 1–8 and 10–12
use the indicated definitions, theorems or algorithms in publicly
available full texts. The linked manuscripts can differ in pagination
from the journal versions. Item 9 is a local set of course slides and
item 13 is the pinned simulator. No abstract alone supports a technical
claim. Public full texts covered these questions without library login.

## Which problem is being modeled?

1. [Cavraro and Kekatos, Theorem 1, PDF p. 6](https://arxiv.org/pdf/1802.06027#page=6).
   Their topology identifiability conditions include sufficient rank
   and coverage of leaves under voltage observations. A single reporting
   branch gives a more limited observation model. Here the target is the
   subset sharing one segment upstream of that branch.
2. [Bhela, Kekatos and Veeramachaneni, Part II, (6)–(12), pp. 2–4](https://arxiv.org/pdf/1806.08836#page=3).
   Linearized voltage constraints allow screening feasible injections,
   and diverse responses help with load inference. The new mathematical
   game instead prices aggregate energy and allows arbitrary real rows.
3. [Dai and Milenkovic, Definition 1 and Theorem 1, pp. 3–5](https://arxiv.org/pdf/0806.2682#page=3).
   Weighted superimposed codes separate sums with bounded sparsity,
   integer weights and equal vector norms. The game uses continuous
   independently fitted weights. Its objective makes the vector norms
   decisions and asks when imposing equal norms leaves the cost unchanged.
4. [Harman and Müller, pp. 7–8, proof p. 16](https://arxiv.org/pdf/1709.10320#page=8).
   The symmetric criterion optimizes a distance between two separately
   fitted models. Concavity in a design measure is useful for a given
   model pair. The present family includes all proper subsets.
5. [Skanda and Lebiedz, (36)–(40) and Algorithm 1, pp. 11–13](https://arxiv.org/pdf/1101.3663#page=12).
   Adverse parameter points are added to finite problems for dynamic
   discrimination. Here a nested-label construction describes the
   entire unit-oscillation surface for sufficiently wide gains.
6. [Cheong and Manchester, Secs. V–VI, pp. 5–6](https://arxiv.org/pdf/1310.7262#page=5).
   An SDP relaxation permits randomized recovery of inputs under
   richer constraints. With a free number of rows, every admissible Gram
   matrix has a deterministic factorization at the same cost.

## Why the reduced SDP and update look familiar

7. [Ghosh, Boyd and Saberi, effective resistance and extensions, pp. 40–42 and 65](https://web.stanford.edu/~boyd/papers/pdf/eff_res.pdf#page=29).
   They study the sum of effective resistances and explicitly note that
   minimizing the maximum over pairs is convex and has an SDP formulation.
   In this project the link is proved from the fitted subsets, and optimal
   pairwise implementation follows even though general signals are allowed.
8. [Nikolov and Tang, extended paper, Lemma 67, (28), PDF p. 46](https://arxiv.org/pdf/2301.13850#page=46),
   [conference version](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ITCS.2024.85).
   Their ellipsoid functional has a dual expressed through the trace
   of a covariance square root. In price coordinates take the centrally
   symmetric set of signed contrasts. Symmetrizing any probability
   measure retains its second moment and removes its mean. Its covariance
   becomes `M` in the paper. The course cost is the square of that
   functional. Equation (6) derives the relevant lower bound directly.
9. Chuan Wu, *COMP9602 Optimization*, The University of Hong Kong,
   Fall 2026. The table below refers to the supplied PDF slides.
10. [Yu, Algorithm I, (2), p. 3 of the manuscript](https://arxiv.org/pdf/0905.2646#page=3).
    The multiplicative scheme weights each design point by its
    sensitivity. For trace of the matrix square root on the contrast
    space, the partial derivative is half the quadratic form in the
    inverse square root. Normalization gives exactly (7). The proof of
    (9) controls feasible cost through averaging and telescoping products.
11. [Denisov et al., Theorem 3.2, (5), PDF p. 6](https://papers.nips.cc/paper_files/paper/2022/file/271ec4d1a9ff5e6b81a6e21d38b1ba96-Paper-Conference.pdf#page=6).
    Their fixed-point map takes the diagonal of a square root. With
    contrast columns `A` and `D = diag(sqrt(w))`, the singular value
    decomposition of `AD` gives
    `sqrt(D A' A D) = D A' M^(-1/2) A D` on the support. Its normalized
    diagonal is the update in the report.
12. [Rush, Theorem 1, PDF p. 4](https://arxiv.org/pdf/2603.19465#page=4).
    The stated global convergence result assumes a positive definite
    input Gram matrix. Here that matrix has rank m−1 while the number
    of columns is m(m−1)/2. For m > 2 the theorem cannot be applied
    directly. The report proves a cost guarantee for the best saved design,
    without claiming convergence of the last probability vector.
13. Topo, simulator and fixed-tree fit, revision
    `65a72617c7cb2cd28b4e9846888ee585bdc62353`. See the
    [input lock](../source_lock.json), [extraction](../prepare.py) and
    [history witnesses](feeder.py). The history identifies the candidate
    laterals and supplies illustrative forecasts. The price of 16 is
    chosen for the exact calculation in the paper.

## Course map

| Lecture and PDF pages | Where applied |
| --- | --- |
| 2, pp. 7 and 21 | PSD cone and separation for the finite cone in (10) |
| 3, pp. 9–10 | First-order inequality at the nearest point of a box in (15) |
| 6, pp. 17–19 | Affine matrix inequalities, eigendecomposition, exact factor recovery |
| 7, pp. 13–14 and 8, p. 7 | Weak duality and the best response to a distribution on pairs |
| 9, pp. 3–6 and 10, pp. 12–13 | Active constraints and the PSD ordering in the lower certificate (16) |
| 13, pp. 11–13 | Primal and dual bounds as a stopping criterion |

## Contribution and scope

The course question combines separately fitted positive member gains,
a freely fitted common background, unconstrained real measurement rows
and individual energy prices. The key steps developed in the report are
the exact reduction from labels to ranges, a constructive graph realization,
a finite bound on the averaged design, the active-comparison test for
equal energies and the single-premium width transition. The optimal
probe and dual graphs together imply that resistances are ordered by
price. This gives the sharp transition in (11), explaining why optimizing
can need less uncertainty than evaluating every fixed graph. The Chinese
supplement eliminates the test multipliers with an edge-splitting argument
and shows that increasing the gain width cannot restore the optimality
of equal energy once it fails. The survey supports this distinction from the cited models.
It is a targeted comparison and cannot establish priority across all
possible formulations.

| Question | English | Chinese |
| --- | --- | --- |
| What is observed and what is chosen? | pp. 1–2, (1)–(2) | pp. 1–2 |
| When does the worst pair reduce to resistance? | p. 2, (3)–(4) | pp. 3–4 |
| What does the algorithm return and when does it stop? | pp. 2–3, (5)–(9) | pp. 5–7 |
| Why does half the width suffice for optimizing? | p. 3, (10)–(11) and p. 5 | pp. 12–13, 15 |
| When is equal energy optimal? | p. 3, (10), (12) | p. 8 and optional pp. 16–17 |
| Why do prices and width interact? | pp. 3–4, (13)–(14) | pp. 9–11 |
| What was independently verified? | pp. 4–5, (15)–(16) | pp. 13–15 |
