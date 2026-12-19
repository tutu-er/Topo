# What is established and what is specific to this exercise

The comparison in Section II uses selected passages of full texts. The locations below refer to the linked versions. The course report uses the journal citation when the corresponding article was identified. Numbering follows the English report. The experiment fixes inputs and readout weights before either a permutation or a set of variance increases is chosen. Calculations for known variances provide lower bounds and separate the effect of information from that of allocation. The search focused on feeder probing, symmetric model discrimination, robust sensor design, adjustable robust optimization, multiresponse c-optimal design and semidefinite symmetry reduction. This is a focused course comparison and leaves open the possibility of related formulations elsewhere.

## Relevant passages

1. [Cavraro and Kekatos, open manuscript, Theorem 1 and discussion on PDF p. 6](https://arxiv.org/pdf/1802.06027#page=6). The sufficient test uses leaf inputs and full voltage observation. The exercise isolates one possible edge using a reference and a subset of homes.
2. [Bhela, Kekatos and Veeramachaneni, open manuscript, pp. 2–4](https://arxiv.org/pdf/1806.08836#page=3). The feasibility screen and separation of candidate states address injection design for load inference. The examples use a priced quadratic budget without individual feasibility limits.
3. [Harman and Müller, open manuscript, pp. 7–8, Proposition 1](https://arxiv.org/pdf/1709.10320#page=8). Their symmetric criterion minimizes separation over parameters of both mean models. In this exercise any constant private gain must cancel. The published title differs from the manuscript title.
4. [Skanda and Lebiedz, open manuscript, pp. 11–13, Algorithm 1](https://arxiv.org/pdf/1101.3663#page=12). The finite restriction grows as adverse parameters are added. Their nonlinear optimization uses local solutions and discusses stationarity. A sorting oracle finds the worst variance assignment in the present model.
5. [Cheong and Manchester, preprint, p. 6, Algorithm 1](https://arxiv.org/pdf/1310.7262#page=6). A randomization procedure extracts inputs from a semidefinite relaxation. Here the allowed trial count makes recovery from the common Gram matrix exact.
6. [Sagnol, preprint v3, Theorem 3.3, Eqs. (8)–(10), pp. 9–10](https://arxiv.org/pdf/0912.5467#page=9) and [journal record](https://doi.org/10.1016/j.jspi.2010.11.031). The dual for a finite menu has a norm for each experiment. Here the menu starts as arbitrary real input matrices. Private gains impose rowwise orthogonality. The scalar bound and the signed or planar recovery use this additional structure.
7. [White et al., preprint v1, Section 2.3, Eqs. (9)–(16)](https://arxiv.org/html/2604.14497v1#S2.SS3). The worked robust placement model averages over failure scenarios. The authors also mention a maximum or conditional value at risk. In the present model all meters stay in place. Labels bound noise, and a mean versus maximum risk comparison uses the same information.
8. [Ben-Tal, Goryashko, Guslitzer and Nemirovski, published article, pp. 352–353, Example 1.1 and the adjustable robust counterpart](https://www2.isye.gatech.edu/~nemirovs/MP_Elana_2004.pdf#page=2), [DOI](https://doi.org/10.1007/s10107-003-0454-y). The timing of uncertainty determines which variables can adapt. Their general LP framework includes affine decision rules to manage complexity. Here one full Gram matrix is shared across assignments. Observing the ratings before choosing the experiment would constitute a different information set.
9. [Bertsimas and Sim, *The Price of Robustness*, author-hosted full text, pp. 37–38](https://www.mit.edu/~dbertsim/papers/melvyn/The-Price-Of-Robustness-OR52.pdf#page=3) and [journal record](https://doi.org/10.1287/opre.1030.0065). Proposition 1 and Theorem 1 express budgeted coefficient protection as a linear program and use its dual. Equation (8) here applies that device to the squared readout norms. The common-reference term, recovery of signed trials and approximation bounds exploit the feeder model.
10. Chuan Wu, COMP9602 Optimization, Fall 2026. The slide map below uses local PDF page numbers.
11. [Permenter and Parrilo, preprint v2, p. 1](https://arxiv.org/pdf/1608.02090#page=1). The group-average projection preserves feasibility and objective values of invariant SDPs. This gives existence of a symmetric optimum. It does not assert uniqueness of the optimal Gram matrix.
12. Topo revision `65a72617c7cb2cd28b4e9846888ee585bdc62353`, seed 21, is the source of the two simulated layouts and normalization. The earlier `quality` experiment in this repository retains the history fits and AC replay. The standalone calculation uses the lateral counts, linear response structure, declared precision caps and synthetic prices. Its output is a linear-model variance guarantee.

## What the comparison supports

The project evaluates joint inputs and readout weights for one shared gain with different quadratic prices. A permutation list is exchangeable. Individual bounds and a budget on simultaneous increases retain the meter identities. Each benchmark uses the same information as its corresponding optimized plan. The mathematical results were derived for this project. The focused reading of public full-text passages above does not establish a claim of publication priority.

The two-trial result concerns arbitrary known positive variances and prices. The tight 4.808164% ceiling also needs at least three inside laterals, unit prices, a single unit reference and minimum inside variance one. The 20.710678% protection premium bound compares the robust optimum to the mean optimum for two equal-sized price groups of at least two each. These claims have different hypotheses and denominators.

The 4.0432783% peak concerns savings over the better of two preset patterns at a specified noise-to-reference ratio and adequate spread in the list. Its denominator is the risk of the better pattern. The 0.712882% and 0.626857% figures are upper bounds on savings from a third trial for one four-meter vector of prices. A three-meter counterexample and a numerical test of 240 larger inputs are in the Chinese supplement. The large tests compare a joint design with a wider, partly optimized menu. A count of 223 out of 240 uses the lower bound from the small cones, before the fallback.

## Course map

| Lecture and PDF pages | Topic | Application in the English report |
|---|---|---|
| 2, pp. 7–8 | Positive semidefinite order | Joint covariance cap (2) and its trace risk in (5) |
| 3, pp. 9–10 and 26–27 | Convexity and perspectives | Quadratic-over-linear inequality in (7) and the maximum in (8) |
| 6, pp. 7–8 | Second-order cones | One rotated cone per row in (7), with a gap test in (10) |
| 6, pp. 17–19 | Semidefinite programs | Exact block formulation (5) and numerical reference |
| 11, pp. 4–7 | Descent and step selection | Monotone scalar searches for the comparison rules in Section VI-B |
| 13, pp. 11–13 | Bounding objective error | Feasible upper bounds and the lower bound (10) certify the last column of Table I |

The lecture pages identify course concepts. The trial count, polygon construction, sharp constants in Section V and supporting line in Section VI-A use the particular feeder model.

At threshold 1/2 and target standard error 1/4, the one-sided variance inequality bounds either conditional error by 20%. The optimization covers linear unbiased estimation. One 3 kW input, a 200 kW power base, a 0.8 ohm impedance base and a 4 milliohm minimum extra resistance give a squared-voltage scale of (3/200)(2 × 0.004/0.8) = 1.5 × 10⁻⁴. See comp9602_probe/quality/notes/evidence.tex at revision 8afda53a. The numerical experiment uses the local linear model and does not estimate a field failure rate.
