# What is established and what is specific to this exercise

The comparison in Section II uses selected passages of full texts. The locations below refer to the linked versions. The course report uses the journal citation when the corresponding article was identified. Numbering follows the English report. The priced design keeps both inputs and readout weights fixed across assignments. A known-label calculation supplies a lower bound and a trial-count comparison. The search focused on feeder probing, symmetric model discrimination, robust sensor design, adjustable robust optimization, multiresponse c-optimal design and semidefinite symmetry reduction. This is a focused course comparison and leaves open the possibility of related formulations elsewhere.

## Relevant passages

1. [Cavraro and Kekatos, open manuscript, Theorem 1 and discussion on PDF p. 6](https://arxiv.org/pdf/1802.06027#page=6). The sufficient test uses leaf inputs and full voltage observation. The exercise isolates one possible edge using a reference and a subset of homes.
2. [Bhela, Kekatos and Veeramachaneni, open manuscript, pp. 2–4](https://arxiv.org/pdf/1806.08836#page=3). The feasibility screen and separation of candidate states address injection design for load inference. The examples use a priced quadratic budget without individual feasibility limits.
3. [Harman and Müller, open manuscript, pp. 7–8, Proposition 1](https://arxiv.org/pdf/1709.10320#page=8). Their symmetric criterion minimizes separation over parameters of both mean models. In this exercise any constant private gain must cancel. The published title differs from the manuscript title.
4. [Skanda and Lebiedz, open manuscript, pp. 11–13, Algorithm 1](https://arxiv.org/pdf/1101.3663#page=12). The finite restriction grows as adverse parameters are added. Their nonlinear optimization uses local solutions and discusses stationarity. A sorting oracle finds the worst variance assignment in the present model.
5. [Cheong and Manchester, preprint, p. 6, Algorithm 1](https://arxiv.org/pdf/1310.7262#page=6). A randomization procedure extracts inputs from a semidefinite relaxation. Here the allowed trial count makes recovery from the common Gram matrix exact.
6. [Sagnol, preprint v3, Theorem 3.3, Eqs. (8)–(10), pp. 9–10](https://arxiv.org/pdf/0912.5467#page=9) and [journal record](https://doi.org/10.1016/j.jspi.2010.11.031). The dual for a finite menu has a norm for each experiment. Here the menu starts as arbitrary real input matrices. Private gains impose rowwise orthogonality. The scalar bound and the signed or planar recovery use this additional structure.
7. [White et al., preprint v1, Section 2.3, Eqs. (9)–(16)](https://arxiv.org/html/2604.14497v1#S2.SS3). The worked robust placement model averages over failure scenarios. The authors also mention a maximum or conditional value at risk. In the present model all meters stay in place. Labels bound noise, and a mean versus maximum risk comparison uses the same information.
8. [Ben-Tal, Goryashko, Guslitzer and Nemirovski, published article, pp. 352–353, Example 1.1 and the adjustable robust counterpart](https://www2.isye.gatech.edu/~nemirovs/MP_Elana_2004.pdf#page=2), [DOI](https://doi.org/10.1007/s10107-003-0454-y). The timing of uncertainty determines which variables can adapt. Their general LP framework includes affine decision rules to manage complexity. Here one full Gram matrix is shared across assignments. Observing the ratings before choosing the experiment would constitute a different information set.
9. Chuan Wu, COMP9602 Optimization, Fall 2026. The slide map below uses local PDF page numbers.
10. [Permenter and Parrilo, preprint v2, p. 1](https://arxiv.org/pdf/1608.02090#page=1). The group-average projection preserves feasibility and objective values of invariant SDPs. This gives existence of a symmetric optimum. It does not assert uniqueness of the optimal Gram matrix.
11. Topo revision `65a72617c7cb2cd28b4e9846888ee585bdc62353`, seed 21, is the source of the two simulated layouts and normalization. The earlier `quality` experiment in this repository retains the history fits and AC replay. The standalone calculation uses the lateral counts, linear response structure, declared precision caps and synthetic prices. Its output is a linear-model variance guarantee.


## What the comparison supports

The project asks how jointly designed injections and readout weights can protect one shared gain against an unknown permutation of meter precision, when controls have different quadratic prices. The comparison with a uniform-mean design is made before observing that permutation. The mathematical results were derived for this project. The focused reading of public full-text passages above does not establish a claim of publication priority.

The two-trial result concerns arbitrary known positive variances and prices. The tight 4.808164% ceiling also needs at least three inside laterals, unit prices, a single unit reference and minimum inside variance one. The 20.710678% protection premium bound compares the robust optimum to the mean optimum for two equal-sized price groups of at least two each. These claims have different hypotheses and denominators.

## Course map

| Lecture and PDF pages | Topic | Application in the English report |
|---|---|---|
| 2, pp. 7–8 | Positive semidefinite order | Joint covariance cap (2) and attainable variance (4) |
| 3, pp. 9–10 and 26–27 | Convexity and perspectives | Curvature of (8), and the convex moment argument in (12) |
| 6, pp. 7–8 | Second-order cones | The closed quadratic perspective in (12) has a rotated cone epigraph |
| 6, pp. 17–19 | Semidefinite programs | Exact block formulation (5) and numerical reference |
| 11, pp. 4–7 | Descent and step selection | The monotone equation (14) permits direct scalar bracketing |
| 13, pp. 11–13 | Bounding objective error | Feasible upper bounds and mixture lower bounds in Fig. 5 |

The lecture pages identify course concepts. The count of trials, polygon construction, saturation test, sharp constants and supporting line in (18) use the particular feeder model.

At threshold 1/2 and target standard error 1/4, the one-sided variance inequality bounds either conditional error by 20%. The optimization covers linear unbiased estimation. One 3 kW input, a 200 kW power base, a 0.8 ohm impedance base and a 4 milliohm minimum extra resistance give a squared-voltage scale of (3/200)(2 × 0.004/0.8) = 1.5 × 10⁻⁴. See comp9602_probe/quality/notes/evidence.tex at revision 8afda53a. The numerical experiment uses the local linear model and does not estimate a field failure rate.
