# What is established and what is specific to this exercise

The comparison in Section II uses selected passages of full texts. The locations below refer to the linked versions. The course report uses the journal citation when the corresponding article was identified. Numbering follows the English report. The experiment fixes inputs and readout weights before any variance increase is known. Calculations for known variances provide lower bounds and separate the effect of information from that of allocation. The search focused on feeder probing, symmetric model discrimination, robust sensor design, adjustable robust optimization, multiresponse c-optimal design and semidefinite symmetry reduction. This is a focused course comparison and leaves open the possibility of related formulations elsewhere.

## Relevant passages

1. [Cavraro and Kekatos, open manuscript, Theorem 1 and discussion on PDF p. 6](https://arxiv.org/pdf/1802.06027#page=6). The sufficient test uses leaf inputs and full voltage observation. The exercise isolates one possible edge using a reference and a subset of homes.
2. [Bhela, Kekatos and Veeramachaneni, open manuscript, pp. 2–4](https://arxiv.org/pdf/1806.08836#page=3). The feasibility screen and separation of candidate states address injection design for load inference. The examples use a priced quadratic budget without individual feasibility limits.
3. [Harman and Müller, open manuscript, pp. 7–8, Proposition 1](https://arxiv.org/pdf/1709.10320#page=8). Their symmetric criterion minimizes separation over parameters of both mean models. In this exercise any constant private gain must cancel. The published title differs from the manuscript title.
4. [Skanda and Lebiedz, open manuscript, pp. 11–13, Algorithm 1](https://arxiv.org/pdf/1101.3663#page=12). The finite restriction grows as adverse parameters are added. Their nonlinear optimization uses local solutions and discusses stationarity. A sorting oracle finds the worst variance assignment in the present model.
5. [Cheong and Manchester, preprint, p. 6, Algorithm 1](https://arxiv.org/pdf/1310.7262#page=6). A randomization procedure extracts inputs from a semidefinite relaxation. Here the allowed trial count makes recovery from the common Gram matrix exact.
6. [Sagnol, preprint v3, Theorem 3.3, Eqs. (8)–(10), pp. 9–10](https://arxiv.org/pdf/0912.5467#page=9) and [journal record](https://doi.org/10.1016/j.jspi.2010.11.031). The dual for a finite menu has a norm for each experiment. Here the menu starts as arbitrary real input matrices. Private gains impose rowwise orthogonality. The scalar bound and the signed or planar recovery use this additional structure.
7. [White et al., preprint v1, Section 2.3, Eqs. (9)–(16)](https://arxiv.org/html/2604.14497v1#S2.SS3). The worked robust placement model averages over failure scenarios. The authors also mention a maximum or conditional value at risk. In the present model all meters stay in place. Labels bound noise, and a mean versus maximum risk comparison uses the same information.
8. [Ben-Tal, Goryashko, Guslitzer and Nemirovski, published article, pp. 352–353, Example 1.1 and the adjustable robust counterpart](https://www2.isye.gatech.edu/~nemirovs/MP_Elana_2004.pdf#page=2), [DOI](https://doi.org/10.1007/s10107-003-0454-y). The timing of uncertainty determines which variables can adapt. Their general LP framework includes affine decision rules to manage complexity. Here one full Gram matrix is shared across assignments. Observing the ratings before choosing the experiment would constitute a different information set.
9. [Bertsimas and Sim, *The Price of Robustness*, author-hosted full text, pp. 37–38](https://www.mit.edu/~dbertsim/papers/melvyn/The-Price-Of-Robustness-OR52.pdf#page=3) and [journal record](https://doi.org/10.1287/opre.1030.0065). Proposition 1 and Theorem 1 express budgeted coefficient protection as a linear program and use its dual. The paragraph following (5) applies this device to the squared readout norms. The common-reference term, recovery of signed trials and approximation bounds exploit the feeder model.
10. Chuan Wu, COMP9602 Optimization, Fall 2026. The slide map below uses local PDF page numbers.
11. [Permenter and Parrilo, preprint v2, p. 1](https://arxiv.org/pdf/1608.02090#page=1). The group-average projection preserves feasibility and objective values of invariant SDPs. This gives existence of a symmetric optimum. It does not assert uniqueness of the optimal Gram matrix.
12. Topo revision `65a72617c7cb2cd28b4e9846888ee585bdc62353`, seed 21, is the source of the two simulated layouts and normalization. The earlier `quality` experiment in this repository retains the history fits and AC replay. The standalone calculation uses the lateral counts, linear response structure, declared precision caps and synthetic prices. Its output is a linear-model variance guarantee.

## Scope of the derivations

The contribution for this course is the connection between the local response in (1), the two thresholds, and the number of usable trials. The physical model, covariance assumption and proof of closure must all hold. The comparisons above use full-text passages and support this distinction from the cited examples. Publication priority remains open.

- The Gram matrix (6) is exact when any finite number of trials is allowed. The SOCP (8) discards transverse closure. Two scalar levels solve the latter for the budgeted set in (4). The supporting slope in (12) is essential at a tie. Equations (13) and (14) specify the moments and test actual recoverability.
- If a relaxed optimum fails to close, interpolate normalized moments between an optimal Gram factor and this open configuration. Convex sublevel sets give a two-trial optimum at polygon equality. When the relaxation closes strictly, excluding two trials instead requires information about *all* optimal moments. The 32-meter interval check supplies this for one input.
- Equations (15) and (16) bound what more can be saved after signing the transverse lengths and recomputing the inputs. This is an upper bound on the value of a third trial. The bound is independent of any uniform price ratio. Its asymptotic conclusion requires both a positive common lower variance bound and a finite common upper variance bound.
- The single-trial comparison (17) permits every partition and optimizes weights. A preselected prefix need not give its optimum. The 32-meter proof uses rational enclosures. Across 160 identified-meter inputs the checks are numerical. An extra 80 anonymous-list inputs are separate controls.
- The Chinese supplement retains the known-label two-trial theorem and 4.808164% ceiling on pp. 19–21. The ceiling assumes at least three inside meters, unit prices, one unit reference and minimum inside variance one. Pages 22–28 treat permutation uncertainty, including the 5/12 mean-risk weight and the 20.710678% tight premium for two equally sized price groups with at least two rows each.
- Pages 29–32 explain why the 4.0432783% peak against two preset patterns depends on the noise-to-reference ratio, cap dispersion and repeated prices. The 0.712882% and 0.626857% results bound the third-trial gain for one four-meter price vector. They have different hypotheses from (16).

## Course map

| Lecture and PDF pages | Topic | Application in the English report |
|---|---|---|
| 2, pp. 7–8 | Positive semidefinite order | Joint covariance cap (3) and tracing it against the readout in (5) |
| 3, pp. 9–10 and 26–27 | Convexity and perspectives | The maximum of a constant and a quadratic-over-linear function in Section IV, convex sublevel sets in Section V |
| 6, pp. 7–8 | Second-order cones | The rotated cone for each row of (8) |
| 6, pp. 17–19 | Semidefinite programs | Exact Gram formulation (6) and the independent numerical reference |
| 11, pp. 4–7 | Descent and step selection | Section IV-D uses the monotone sign test (12) to halve a scalar interval |
| 13, pp. 11–13 | Bounding objective error | Inequality (10) against a feasible plan, loss identity (15), and the fee decisions in Section VI-C |

The lecture references identify course concepts. The thresholds, projection, interval tests and trial-count arguments are worked out in the report and supplement.
