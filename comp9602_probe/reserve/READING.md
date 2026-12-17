# Reading guide for the recovery problem

The comparisons in the report use the full texts below, including
author manuscripts. Locators refer to the linked version. The
[bibliography](report/references.bib) cites the published articles.
This is a focused comparison. The papers establish precedents for
the ingredients and do not determine priority for every combination.

## What is being inferred?

* [Cavraro and Kekatos, Theorem 1, p. 6](https://arxiv.org/pdf/1802.06027#page=6)
  give a sufficient condition for noiseless identification with a
  full-row-rank perturbation matrix, probing at least all leaves and
  voltage observations throughout the network. Here one repeated
  injection tests membership in one line. Identifying which side of
  the line carries that injection is essential.
* [Bhela, Kekatos and Veeramachaneni, pp. 2–4, (6)–(12)](https://arxiv.org/pdf/1806.08836#page=2)
  design injections for learning loads, screen feasibility, and
  seek diverse voltage profiles. Their relaxation and rounding act
  on the choice of injections. Here the physical operating point is
  fixed and the gateway buys reporting volumes.
* [Zhu and Reinhardt, Fig. 1 and Section III](https://www.areinhardt.de/publications/2019/Zhu_SmartGridComm_2019.pdf)
  describe live smart-meter data and synchronization of buffered
  measurements after disconnection. The reliable recovery budget,
  cost ratio, and maximum number of erased records in this course
  project are assumptions introduced for the optimization.

## How is success measured?

* [Harman and Müller, Sections 2.1–2.3 and Proposition 2.1](https://onlinelibrary.wiley.com/doi/full/10.1002/bimj.201900074)
  let both models adjust their response parameters, giving a
  concave discrimination criterion. This motivates the two-tree
  control. A whole group of uncertain memberships has a different
  loss, since one incorrect bit invalidates the map.
* [Skanda and Lebiedz, (36) and Algorithm 1](https://arxiv.org/pdf/1101.3663#page=11)
  add unfavorable parameter scenarios in a nonlinear design problem.
  The two-tree control also separates adverse fits. In the present
  contract a physical cancellation plus feasible minimum-resistance
  witnesses remove the inner parameter search from the allocation.
* [Goldenshluger, Juditsky and Nemirovski, Section 2.3.1](https://arxiv.org/pdf/1311.6765)
  give the Gaussian closest-pair test for convex sets. For the
  present family, an equal prior on the minimum-resistance words
  gives a tight upper bound on worst-case whole-map success.
  Disjoint contrast records allow the midpoint classifier to attain it.

## What can be done after observations go missing?

* [Smucker, Jensen, Wu and Wang, pp. 251–260, (6) and Section 3.4.3](https://sites.ualberta.ca/~dwiens/home%20page/pubs/CSDA%20-%20Special%20Issue%20on%20Design.pdf#page=59)
  compare designs under random missing observations using a truncated
  expected determinant criterion and coordinate exchange. Here an
  erasure budget may hit a single stream and the destination of each
  recovery credit is decided after receipt acknowledgments.
* [Ben-Tal, Goryashko, Guslitzer and Nemirovski, Sections 2–3](https://www2.isye.gatech.edu/~nemirovs/Elana_art_rev.pdf)
  separate decisions made before and after uncertainty, discuss
  vertex reduction for fixed recourse in Theorem 2.2, and study affine
  policies. The erasure set here depends on the purchased volumes.
  The one-bit requirement first rules out short lists. The remaining
  losses then lie in a simplex whose relevant vertices are attainable.

The project-specific step is to derive the cost of a shared recovery
option at fixed whole-map accuracy, and to use the same marginal
price in a bound for indivisible record counts. The convexity rules,
prior argument, KKT conditions and bisection are established tools.

## Course material used

The page numbers below are PDF pages of Chuan Wu's local COMP9602
Optimization slides, HKU, Fall 2026.

| Lecture | Pages | Use in this project |
| --- | --- | --- |
| 3 | 17–26 | Composition rules for the one-bit risk |
| 4 | 6, 8–11 | Convex feasibility and partial minimization |
| 7 | 4–9, 16–17 | Dual bounds, strong duality and strict feasibility |
| 8 | 6 | Sensitivity and the price of unrecovered loss |
| 9 | 7–10 | Stationarity of the quota problem |
| 15 | 3–4, 12–13 | Bisection, interval contraction and stopping |
| 16 | 6–8 | Fix residual loss and optimize the meter quotas |

The [input lock](../source_lock.json) lists the simulated Topo
sources used for the feeder fits, constraints and replays.
The [earlier study](../joint/README.md) uses a different menu and
a union bound to allocate decision margins. The two fractions in
the Chinese guide are specific to that menu.
