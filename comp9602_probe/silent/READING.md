# From the readings to the optimization problem

The numbers below follow the English report. I checked the relevant results in the full texts. For manuscripts, the links and PDF page numbers point to the accessible versions. The full-text copy of [11] has errors in its mathematical OCR. I used the statement in [12] to check the constant and the pattern of the free entries. No paywalled abstract is used to establish a theorem.

## What is being identified?

1. [Cavraro and Kekatos, Theorem 1](https://arxiv.org/pdf/1802.06027#page=6). Full-rank inputs at all leaves and complete voltage data give a sufficient recovery condition. The course problem tests a single edge between two specified candidates. The number of active devices and the number of trials are different here.
2. [Bhela, Kekatos and Veeramachaneni, Part II, pp. 2–4, Eqs. (6)–(12)](https://arxiv.org/pdf/1806.08836#page=3). Their feasibility and separation calculations inform the physical interpretation of probes. The course problem allows any signed real amplitude. Rotating or factoring the trial matrix could break per-device limits if they were imposed.

## Which model may the opponent refit?

3. [Harman and Müller, pp. 7–8 and 16](https://arxiv.org/pdf/1709.10320#page=8). Their symmetric criterion compares models after fitting both mean surfaces. The working-paper title differs from the journal record in the bibliography. Here both trees fit local slopes independently subject to boxes, each keeping one fit for the entire experiment.
4. [Skanda and Lebiedz, pp. 11–13, Eqs. (36)–(40), Algorithm 1](https://arxiv.org/pdf/1101.3663#page=12). An exchange algorithm adds adverse points for nonlinear dynamics. Local parameter searches can leave a global guarantee unresolved. In this example a feasible adversarial fit supplies an upper bound valid for every experiment.
5. [Cheong and Manchester, Algorithm 1 and the discussion of relaxation](https://arxiv.org/pdf/1310.7262#page=6). Semidefinite relaxation and randomized extraction address dynamic model discrimination. In this project the signals are recovered deterministically from matrix factors. Only the decision rule uses a private draw.

## What does the probability guarantee mean?

6. [Lanckriet et al., Theorem 2, p. 558](https://www.jmlr.org/papers/volume3/lanckriet02a/lanckriet02a.pdf#page=4). Moment constraints permit optimization of deterministic separating hyperplanes. Here the inputs determine the sets to separate, and randomized rules are admissible.
7. [Nishiyama, Theorem 1, p. 2](https://arxiv.org/pdf/2212.05820#page=2). The sharp total variation bound accounts for the shared probability mass at the midpoint. In the report the two mass functions are embedded in the full observation space along a nearest-pair direction. A quadratic majorant proves that the proposed ramp attains the bound for each class, including other possible means. Total variation alone does not verify that last step.
8. [Mazuelas, Romero and Grünwald, Section 2 and the bound comparing a deterministic decision with a randomized one](https://www.jmlr.org/papers/volume24/22-0339/22-0339.pdf#page=4). A comparison of risks motivates checking both rules. Equation (3) gives equality for this particular moment game. A factor of two in risk at a fixed gap gives a different factor in energy at a fixed risk.

## Why does a matrix program determine the number of trials?

9. [Recht, Fazel and Parrilo, Proposition 2.1 and the factor construction](https://arxiv.org/pdf/0706.4138#page=7). Spectral and nuclear norms are dual. Factoring the product of the signal and the detector is what makes the nuclear norm equal the least possible probe amplitude in this problem.
10. [Grover, Theorem 1](https://research.snu.edu.in/pdf/postprint-orthogonality-to-matrix-subspaces-and-a-distance-formula#page=2). Orthogonality to a matrix subspace admits a density-matrix witness whose rank is controlled by the largest singular value's multiplicity. Here the nuisance gains form a bounded box. The explicit construction works even when the top multiplicity grows.
11. [Davidson and Ordower, pp. 37–43, Lemma 1.1 and Theorem 1.2](https://www.academia.edu/176012251/Some_exact_distance_constants). The operator-norm completion problem compares the best completion with the strongest bound from fixed rectangular submatrices. The paper also studies ties of leading singular values. The admissible entries there are freely completed in prescribed positions.
12. [Davidson and Levene, PDF pp. 2 and 11, proof using a three-by-two compression](https://arxiv.org/pdf/math/0509182#page=11). This explicitly identifies the distance constant $\sqrt{9/8}$ of the pattern with free entries in positions $(1,1),(2,2)$ and credits [11]. Seeing the same number after squaring is a reason to distinguish the problems carefully. Equation (20) concerns a projected rank-one response with arbitrary finite diagonal bounds, a separate reference group and an energy ratio. It follows from rounding a fractional number of listeners and a cancellation of the linear terms. The value is sharp as the number of references grows.

**What this project adds.** The particular sequence of reductions connects conditional error, a common nuisance fit across trials, and minimum signal energy. The structural results are the common clipping level, two real columns with a constructive interval, and the uniform price of restricting the experiment to one column. No priority claim is made for the individual norm identities, distributional overlap bound, or constant in isolation.

## Course and input records

13. Chuan Wu, COMP9602 Optimization, Fall 2026. The following are PDF pages in the course slides. The course project brief, pp. 1–3, sets the modeling, literature, algorithm, experiment and submission requirements. The specific rank and energy bounds are proved in the project.

| PDF pages | Course idea | Where it is used |
|---|---|---|
| Lecture 2, 7 and 21 | Positive semidefinite cone and separating hyperplanes | Covariance order and separation of two sets of means |
| Lecture 3, 9–10 | First-order lower bounds | Projection on the least-norm point and cancellation of first-order terms in (20) |
| Lecture 6, 17–19 | Semidefinite programming and eigenvalue bounds | The block matrix after (9) and the independent norm programs |
| Lecture 7, 13–17 and Lecture 8, 7 | Weak duality, constraint qualifications and saddle points | Any fit bounds any design. The two-column construction closes that bound directly |
| Lecture 13, 11–13 | A dual gap as a stopping certificate | The project uses two witnesses, with its own width estimate in (16) |
| Lecture 14, 3–4 and 7–8 | Subgradients and optimality | Permutation averaging and the supporting slope in (11)–(12) |
| Lecture 15, 12–13 | Bisection in one dimension | Bisect the level, using convexity in the sum of the fitted gains |

14. Topo revision `65a72617c7cb2cd28b4e9846888ee585bdc62353`. `prepare.py` in the parent project checks the source lock. `cutprobe/feeder.py` supplies the simulated histories and `probe/model.py` supplies the fit score. `silent/source.py` extracts each pair of trees and recomputes the QR representation. The portable inputs in `data/` retain the constant residual energy and the parameter bounds for each tree. The archived design and decision results of other projects play no role here.
