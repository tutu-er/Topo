# What is established and what is specific to this exercise

The comparison in Section II uses selected passages of full texts. The locations below refer to the linked versions. The course report uses the journal citation when the corresponding article was identified. Numbering follows the compact report. The search focused on feeder probing, symmetric model discrimination, robust sensor design, multiresponse c-optimal design and semidefinite symmetry reduction. This is a focused course comparison and leaves open the possibility of related formulations elsewhere.

## Relevant passages

1. [Cavraro and Kekatos, open manuscript, Theorem 1 and discussion on PDF p. 6](https://arxiv.org/pdf/1802.06027#page=6). The sufficient test uses leaf inputs and full voltage observation. The exercise isolates one possible edge using a reference and a subset of homes.
2. [Bhela, Kekatos and Veeramachaneni, open manuscript, pp. 2–4](https://arxiv.org/pdf/1806.08836#page=3). The feasibility screen and separation of candidate states address injection design for load inference. The compact example uses an energy budget alone.
3. [Harman and Müller, open manuscript, pp. 7–8, Proposition 1](https://arxiv.org/pdf/1709.10320#page=8). Their symmetric criterion minimizes separation over parameters of both mean models. In this exercise any constant private gain must cancel. The published title differs from the manuscript title.
4. [Skanda and Lebiedz, open manuscript, pp. 11–13, Algorithm 1](https://arxiv.org/pdf/1101.3663#page=12). The finite restriction grows as adverse parameters are added. Their nonlinear optimization uses local solutions and discusses stationarity. The current symmetry argument removes the scenario search.
5. [Cheong and Manchester, preprint, p. 6, Algorithm 1](https://arxiv.org/pdf/1310.7262#page=6). A randomization procedure extracts inputs from a semidefinite relaxation. Here the allowed trial count makes recovery from the common Gram matrix exact.
6. [Sagnol, preprint v3, Theorem 3.3, Eqs. (8)–(10), pp. 9–10](https://arxiv.org/pdf/0912.5467#page=9) and [journal record](https://doi.org/10.1016/j.jspi.2010.11.031). The dual for a finite menu has a norm for each experiment. The sum-of-norms construction and c-optimality are established ideas. In this exercise the menu starts as arbitrary real input matrices. Simultaneous permutation symmetry reduces it to equal and contrast directions. The explicit pair weights, strict comparison with a row average, and curvature certificate use this feeder model.
7. [White et al., preprint v1, Section 2.3, Eqs. (9)–(16)](https://arxiv.org/html/2604.14497v1#S2.SS3). The worked robust placement model averages over failure scenarios. The authors also mention a maximum or conditional value at risk. Here the sensors stay in place and the controls and weights are optimized under different information.
8. [Lanckriet et al., JMLR, pp. 557–558, Theorem 2](https://www.jmlr.org/papers/volume3/lanckriet02a/lanckriet02a.pdf#page=4). The minimax decision formulation optimizes a hyperplane with moment constraints. The error conversion in Section V is derived for a scalar estimate after optimizing the experiment.
9. Chuan Wu, COMP9602 Optimization, Fall 2026. The slide map below uses local PDF page numbers.
10. [Permenter and Parrilo, preprint v2, p. 1](https://arxiv.org/pdf/1608.02090#page=1). The group-average projection preserves feasibility and objective values of invariant SDPs. This gives existence of a symmetric optimum. It does not assert uniqueness of the optimal Gram matrix.
11. Topo revision `65a72617c7cb2cd28b4e9846888ee585bdc62353`, seed 21, is the source of the two simulated layouts and normalization. The earlier `quality` experiment in this repository retains the history fits and AC replay. The standalone calculation uses only the lateral counts and declared precision caps. Its output is a linear-model variance guarantee.

## Course map

| Lecture and PDF pages | What to look for | Use in the report |
|---|---|---|
| 2, pp. 7–8 | Positive semidefinite order | A bound for every noise direction, Eq. (2) |
| 3, pp. 9–10 and 26–27 | First-order lower supports and perspective functions | Joint convexity in Eq. (8) and the stronger quadratic lower support in Eq. (14) |
| 6, pp. 7–8 | Second-order cones | One epigraph per norm in Eq. (9) |
| 6, pp. 17–19 | Semidefinite programs | The exact common-input formulation in Eq. (5) |
| 11, pp. 4–7 | Descent methods | An exact step in each of the two variables, with a separate convergence proof |
| 13, pp. 11–13 | Bounding an objective error to stop | The paper obtains its lower bound from curvature. The lecture illustrates a duality gap for an interior-point method. |

The precision labels, assignment set, standard error of 1/4 and stress multipliers are modeling choices. A fixed threshold of 1/2 gives a different error guarantee from the optional independent random threshold. The numerical results do not estimate a field failure rate.
