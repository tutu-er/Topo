# Reading guide and course map

Numbers follow the final English report. The paper comparisons use the linked full texts. The preprints and published papers may have different page numbers. The courses and the Topo revision below were checked locally. Public manuscripts supplied the relevant full texts without a library sign-in.

## What is being identified?

1. [Cavraro and Kekatos, Theorem 1, PDF p. 6](https://arxiv.org/pdf/1802.06027#page=6). Probing with sufficient rank and coverage can identify network structure. That observation setting is more informative than a single reporting lateral. The hidden variable here is membership in one subset.
2. [Bhela, Kekatos and Veeramachaneni, Part II, equations (6)–(12), pp. 2–4](https://arxiv.org/pdf/1806.08836#page=3). Voltage constraints screen feasible injections and separation of responses supports load inference. The present model keeps the linear sensing motivation and permits any real signals. This removes engineering constraints and permits exact factor recovery.
3. [Dai and Milenkovic, Definition 1 and Theorem 1, pp. 3–5](https://arxiv.org/pdf/0806.2682#page=3). Superimposed codes separate sums of vectors with bounded integer weights. Equal lengths and sparsity are useful in that setting. Here gains are continuous and membership can be dense. Signal lengths determine the bills.

## Why fit both explanations?

4. [Harman and Müller, pp. 7–8 and proof on p. 16](https://arxiv.org/pdf/1709.10320#page=8). A symmetric discrimination criterion measures the distance after fitting both competing models. That offers a principled comparison for each pair. Repeating the comparison over all pairs of subsets grows exponentially.
5. [Skanda and Lebiedz, equations (36)–(40) and Algorithm 1, pp. 11–13](https://arxiv.org/pdf/1101.3663#page=12). Adding adverse parameter points lets the design address complex dynamics. In the report a nested pair of labels realizes every direction of unit oscillation. This structure permits an exact finite replacement in the stated gain range.

## Why compare every prefix with its own benchmark?

6. [Goel and Meyerson, sections 1–2, author manuscript](https://web.stanford.edu/~ashishg/papers/simultaneous.pdf). Their global balance criterion compares the largest costs at every prefix length. Approximate majorization is the established simultaneous optimization idea behind equation (4).
7. [Chakrabarty and Swamy, extended version, section 10, PDF p. 36](https://arxiv.org/pdf/1811.05022#page=36). Theorem GM restates the prefix criterion. The authors use it for combinatorial optimization. This paper gives a direct proof for symmetric monotone norms via sorted dual weights. The specific signal constraints permit a dimension-independent guarantee and exact elimination of the denominators by conic duality.

## Which parts of the matrix problem are standard?

8. [Ghosh, Boyd and Saberi, pp. 40–42 and 65](https://web.stanford.edu/~boyd/papers/pdf/eff_res.pdf#page=29). Effective resistance is an inverse quadratic form. The authors discuss a convex formulation for the largest resistance. Here this condition follows from robust subset separation. Pairwise signals with energy `g_ij` produce the Laplacian of the corresponding conductance graph.
9. [Nikolov and Tang, extended version, Lemma 67, equation (28), PDF p. 46](https://arxiv.org/pdf/2301.13850#page=46) and [conference version](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ITCS.2024.85). For a fixed positive weight vector, the least weighted trace here equals the square of an ellipsoid objective. Its dual takes the trace of a covariance square root. The contrast set is centrally symmetric. Splitting each pair weight equally across both signs removes the mean and preserves the second moment. This explains the connection with equation (14).
10. [Ghazi et al., Appendix A, Theorem A.3, PDF p. 25](https://arxiv.org/pdf/2212.11967#page=25). This theorem states the nuclear-norm dual characterization of the factorization norm γ₂ and credits earlier work. Let `B` have columns `b_e`. The peak benchmark is `γ₂(diag(√c) B)²`. Indeed `UᵀU ⪰ b_e b_eᵀ` says that `b_e = Uᵀv_e` for some `||v_e|| ≤ 1`. This is a factorization with its column bound fixed at one. Scaling the other factor's rows by `√c_i` gives the squared peak bill. Conversely such a factorization yields suitable columns and projection can enforce centering. This equivalence concerns the peak benchmark alone.
11. Chuan Wu, *COMP9602 Optimization*, The University of Hong Kong, Fall 2026. See the lecture map below. The full course project requirements were checked against the three-page project PDF.

## Which steps use known algorithms?

12. [Yu, Algorithm I and equation (2), PDF p. 3](https://arxiv.org/pdf/0905.2646#page=3). Sensitivity-based multiplicative reweighting is standard in design. For fixed player weights the derivative of the square-root trace with respect to a pair weight is half the corresponding inverse quadratic form. Normalization gives the pair update. The game also reweights player bills under a prefix constraint. The report proves a ratio bound for the best saved design by averaging and telescoping.
13. [de Leeuw, Hornik and Mair, full text, section 3.1](https://escholarship.org/content/qt6xc0172f/qt6xc0172f_noSplash_90a9ed5c9f71d9932de9997f66b8e558.pdf#page=9) and [journal entry](https://www.jstatsoft.org/article/view/v032i05). The generalized pool-adjacent-violators algorithm maximizes a separable concave objective under order restrictions. In the present log step a constant block is optimized by a ratio of two sums. Zero denominators merge to the left. The benchmark envelope makes these order restrictions sufficient.
14. Topo, fixed revision `65a72617c7cb2cd28b4e9846888ee585bdc62353`. In the full project, `prepare.py` checks the input hash list, `cutprobe.feeder.history` fixes the simulated histories and `cutprobe.range_study.feeders` reads the noon forecasts. [inputs.csv](inputs.csv) records the prices used in the study. Only those prices are imported by the optimization.

## Course connections

| Course slides, PDF pages | Application | English | Chinese |
| --- | --- | --- | --- |
| Lecture 2, pp. 7 and 21 | PSD cone and separation for two convex response sets | (1)–(3), Sec. VI-B | pp. 2–3, 15 |
| Lecture 3, pp. 9–10 | First-order optimality for log prices and the separating direction | (15)–(16), Sec. VI-B | pp. 9–11 |
| Lecture 6, pp. 17–19 | Affine matrix inequalities, epigraphs and factor recovery | (3)–(5) | pp. 3–5 |
| Lecture 7, pp. 13–14 and Lecture 8, p. 7 | Weak duality, strict feasibility and scaling benchmark witnesses | (6), (13)–(14) | pp. 5, 9 |
| Lecture 9, pp. 3–6 and Lecture 10, pp. 12–13 | Active constraints, stationarity and PSD inequalities | Sec. IV-D, Sec. VI | pp. 14–15 |
| Lecture 13, pp. 11–13 | Upper and lower bounds, tolerance and stopping | (16)–(17) | pp. 11, 13, 16 |

## Specific contribution

The course problem combines independently refitted subset gains and an unknown scoring norm. The key results developed here are the two-price construction and matching asymptotic lower bound, the exact condition for attaining every benchmark, the paired updates and their best-value guarantee, and the test for safely omitting ranks. The synthetic example separates the last test from simply assuming that peak and total suffice. These claims are proved for this game. The comparison covers the linked literature and does not establish publication priority.
