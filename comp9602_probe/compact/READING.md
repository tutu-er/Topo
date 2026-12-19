# What is established and what is specific to this exercise

The comparison in Section II uses selected passages of full texts. The locations below refer to the linked versions. The course report uses the journal citation when the corresponding article was identified. Numbering follows the English report. The revision on 19 December 2026 checks the information constraints against the adjustable-optimization literature and adds an early-label construction. The search focused on feeder probing, symmetric model discrimination, robust sensor design, adjustable robust optimization, multiresponse c-optimal design and semidefinite symmetry reduction. This is a focused course comparison and leaves open the possibility of related formulations elsewhere.

## Relevant passages

1. [Cavraro and Kekatos, open manuscript, Theorem 1 and discussion on PDF p. 6](https://arxiv.org/pdf/1802.06027#page=6). The sufficient test uses leaf inputs and full voltage observation. The exercise isolates one possible edge using a reference and a subset of homes.
2. [Bhela, Kekatos and Veeramachaneni, open manuscript, pp. 2–4](https://arxiv.org/pdf/1806.08836#page=3). The feasibility screen and separation of candidate states address injection design for load inference. The compact example uses an energy budget alone.
3. [Harman and Müller, open manuscript, pp. 7–8, Proposition 1](https://arxiv.org/pdf/1709.10320#page=8). Their symmetric criterion minimizes separation over parameters of both mean models. In this exercise any constant private gain must cancel. The published title differs from the manuscript title.
4. [Skanda and Lebiedz, open manuscript, pp. 11–13, Algorithm 1](https://arxiv.org/pdf/1101.3663#page=12). The finite restriction grows as adverse parameters are added. Their nonlinear optimization uses local solutions and discusses stationarity. The current symmetry argument removes the scenario search.
5. [Cheong and Manchester, preprint, p. 6, Algorithm 1](https://arxiv.org/pdf/1310.7262#page=6). A randomization procedure extracts inputs from a semidefinite relaxation. Here the allowed trial count makes recovery from the common Gram matrix exact.
6. [Sagnol, preprint v3, Theorem 3.3, Eqs. (8)–(10), pp. 9–10](https://arxiv.org/pdf/0912.5467#page=9) and [journal record](https://doi.org/10.1016/j.jspi.2010.11.031). The dual for a finite menu has a norm for each experiment. The sum-of-norms construction and c-optimality are established ideas. In this exercise the menu starts as arbitrary real input matrices. Simultaneous permutation symmetry reduces it to equal and contrast directions. The explicit late weights, strict timing comparison, projection bound, minimum precise-meter count and two-trial realization are derived for this feeder model.
7. [White et al., preprint v1, Section 2.3, Eqs. (9)–(16)](https://arxiv.org/html/2604.14497v1#S2.SS3). The worked robust placement model averages over failure scenarios. The authors also mention a maximum or conditional value at risk. Here the sensors stay in place and the controls and weights are optimized under different information.
8. [Ben-Tal, Goryashko, Guslitzer and Nemirovski, published article, pp. 352–353, Example 1.1 and the adjustable robust counterpart](https://www2.isye.gatech.edu/~nemirovs/MP_Elana_2004.pdf#page=2), [DOI](https://doi.org/10.1007/s10107-003-0454-y). The timing of uncertainty determines which variables can adapt. Their general LP framework includes affine decision rules to manage complexity. Here the late estimator can be chosen separately for each assignment. The full SDP preserves the same probe Gram matrix for all those assignments. Nothing in that paper is used to assert that two probes suffice here.
9. Chuan Wu, COMP9602 Optimization, Fall 2026. The slide map below uses local PDF page numbers.
10. [Permenter and Parrilo, preprint v2, p. 1](https://arxiv.org/pdf/1608.02090#page=1). The group-average projection preserves feasibility and objective values of invariant SDPs. This gives existence of a symmetric optimum. It does not assert uniqueness of the optimal Gram matrix.
11. Topo revision `65a72617c7cb2cd28b4e9846888ee585bdc62353`, seed 21, is the source of the two simulated layouts and normalization. The earlier `quality` experiment in this repository retains the history fits and AC replay. The standalone calculation uses only the lateral counts and declared precision caps. Its output is a linear-model variance guarantee.

## What the comparison supports

This is a targeted reading of public full-text sections, not a priority search. The optimization question specific to this exercise is whether disclosure before probing makes inaccurate readings dispensable at the all-precise cost. With k >= 3, the answer depends on k, the number of references and the count of unit-cap inside meters. An exact formulation for arbitrary positive caps is different from a direct two-level solution. Section IV and the Chinese derivation give the proofs. The stress profile, reference covariance and information timing are modeling choices.

## Course map

| Lecture and PDF pages | Topic | Application in the English report |
|---|---|---|
| 2, pp. 7–8 | Positive semidefinite order | Joint covariance cap and worst variance in (2)–(4) |
| 3, pp. 9–10 and 26–27 | Lower supports and perspectives | Joint convexity in (15) and the quadratic support in (18) |
| 6, pp. 7–8 | Second-order cones | One cone for each norm in (16) |
| 6, pp. 17–19 | Semidefinite programs | Exact joint design, (5), with the appropriate shared blocks |
| 11, pp. 4–7 | Descent methods | Closed-form solution of the two blocks of the late design |
| 13, pp. 11–13 | Bounding objective error | Certificate (18) uses curvature. The lecture illustrates an interior-point duality gap. |

The nominal threshold at 1/2 and target standard error 1/4 imply an upper bound of 20% on either one-sided error. The convex program minimizes variance over linear unbiased estimators. It does not optimize all possible decision rules. Physical normalization uses one 3 kW input, a 200 kW power base, a 0.8 ohm impedance base and a 4 milliohm minimum extra resistance. These give a squared-voltage scale of (3/200)(2 × 0.004/0.8) = 1.5 × 10⁻⁴. See the prior Topo experiment in comp9602_probe/quality/notes/evidence.tex at revision 8afda53a. Results here do not estimate a field failure rate.
