# Related work and course map

Numbers match the [English paper](report/main.tex). The comparisons below
use the indicated parts of full texts. Some links are public author manuscripts,
so their pagination or title can differ from the published citation. The
full-text links are sufficient for these comparisons. No institutional login
was needed. This is a focused course survey, with no claim of field-wide priority.

## Separating candidate sums

1. [Dai and Milenkovic, Definition 1 and Theorem 1, pp. 3–5](https://arxiv.org/pdf/0806.2682#page=3).
   Weighted superimposed codes separate sparse integer combinations. Code
   rates and packing make the cost of large libraries explicit. The equal
   vector norms and bounded sparsity used there do not give the answer for
   all proper subsets, varying common gains and a fitted background.
2. [Goldenshluger, Juditsky and Nemirovski, Sec. 2.3.1, pp. 5–6](https://arxiv.org/pdf/1311.6765#page=6).
   For a Gaussian observation model, nearest points of two convex mean sets
   determine a test. This motivates separating entire fitted sets. The
   experiment designer in the present game also chooses the sets through
   the signals. The AC error counts use direct simulation.

## Optimizing the inputs

3. [Harman and Müller, symmetric model discrimination, pp. 7–8, proof p. 16](https://arxiv.org/pdf/1709.10320#page=8),
   [journal article](https://doi.org/10.1002/bimj.201900074).
   Fitting both models removes the need to designate either as correct.
   Their squared-distance criterion is concave in design measures for
   the specified nominal sets. It motivates independent parameter fits
   on the two sides here. The signed vectors now interact through their
   common span and their sum.
4. [Skanda and Lebiedz, (36) and Algorithm 1, pp. 11–13](https://arxiv.org/pdf/1101.3663#page=12).
   Iteratively adding adverse scenarios handles dynamic discrimination
   problems but requires repeated optimization over nuisance parameters.
   The static game admits an explicit family of singleton comparisons.
5. [Cheong and Manchester, Secs. V–VI, pp. 5–6](https://arxiv.org/pdf/1310.7262#page=5).
   Semidefinite lifting handles a large class of input constraints.
   A higher-rank relaxation can call for randomized recovery. The present
   construction exploits a specific projection constraint and verifies all
   subset pairs for the recovered signals.

## Probing a feeder

6. [Cavraro and Kekatos, Theorem 1 and discussion, p. 6](https://arxiv.org/pdf/1802.06027#page=6).
   Probing the leaves with sufficient rank and observing bus voltages gives
   an identifiability result for a tree. One fast reporting lateral lacks
   that observation pattern.
7. [Cavraro and Kekatos, Assumption 1 and Proposition 3, pp. 2–4](https://arxiv.org/pdf/1803.04506#page=4).
   Under partial observations, level sets can recover a reduced graph.
   In our examples a line bypassing the reporter may be invisible, so
   only membership on one segment upstream of that reporter is queried.
8. [Bhela, Kekatos and Veeramachaneni, Part II, (6)–(12), pp. 2–4](https://arxiv.org/pdf/1806.08836#page=3).
   The design screens feasible setpoints and promotes response diversity
   for learning loads. Feasibility screening is useful in the two
   illustrations, while the objective protects the closest fitted pair
   of candidate subsets.

## Convexity, graph reduction and inputs

9. Chuan Wu, *COMP9602 Optimization*, HKU, Fall 2026. Page numbers below
   refer to the local lecture PDFs. The comparisons with this report are
   applications of lecture concepts.
10. [Dörfler and Bullo, Schur complement, pp. 1–2, and Theorem 3.4, p. 15](https://arxiv.org/pdf/1102.2950#page=2).
    Eliminating an interior variable in a Laplacian network produces a
    Schur complement. Profiling the background in a general signal matrix
    gives a related quadratic form. Its off-diagonals need not be
    nonpositive. The proof constructs a complete graph lower bound and
    checks when the shift realizes it exactly.
11. Topo, revision `65a72617c7cb2cd28b4e9846888ee585bdc62353`.
    The [input lock](../source_lock.json) and [preparation](../prepare.py)
    pin the simulator and data. The overlap game, supporting bounds,
    signal construction and calendar comparisons were developed for this
    assignment. The access windows are hypothetical.

| Lecture PDF | Pages | Application |
| --- | --- | --- |
| 2, convex sets | 7, 16, 22 | Affine sections, cones and supporting halfspaces |
| 3, convex functions | 6, 20 | Concave lower envelopes of affine bounds and budget sensitivity |
| 4, convex programs | 6–11 | Affine objective over an intersection of second-order cones |
| 7, duality I | 13–18 | A valid upper bound from any nonnegative weighting of comparisons |
| 8, duality II | 5–6 | Choosing the weights that cancel a common denominator |
| 9, duality III | 6–11 | Matching an upper bound with a feasible construction |
| 15, localization | 3–6 | Halving a scalar interval with a monotone test |

## What is developed here

The projection budget is invariant to simultaneous orthogonal changes of
basis. The resulting normal form is a private component, a shared component
and orthogonal contrasts. Weighted singleton tests give a quadratic
nonnegative on a half-line. Splitting its condition between two rotated
cones and constructing a complete graph certify the same worst distance
for all labels. The contact parameter yields bisection and the exact cost
of balancing the shared round when the chord fits. A separate common-shift
argument solves the equal-energy restriction. The course contribution lies
in this formulation and proof. Least squares, projection, graph cuts,
convex cones and bisection are standard techniques.

| Printed pages | Where to check |
| --- | --- |
| English 1 | Question, related work, projection budget, fitted-label game (1)–(2) |
| English 2 | Change of basis, universal bound, two cones (5), construction and cut (6)–(7) |
| English 2–3 | Matching support (8), inverse map, convergence, strict imbalance and time limits |
| English 3–4 | Solver checks, two calendars, historical witnesses, measured performance and commands |
| English 4–5 | Equal-energy optimum (14), AC comparison, conclusion and references |
| Chinese 1–5 | Motivation, normal form, singleton inequalities, auxiliary variable counterexample and cut proof |
| Chinese 6–9 | Contact formulas, implementation, scheduling failures, equal-energy solution |
| Chinese 10–12 | Historical domains, controller amplitudes, two calendar checks and error counts |
