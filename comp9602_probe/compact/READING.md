# Sources and course map for the nested-line project

The English report numbers the sources in this order. The comparison uses the cited portions of **full texts**. Page numbers below are PDF pages of the linked copies. The journal references in `report/references.bib` may have different pagination. The focused search covered active feeder probing, robust model discrimination, multiresponse experimental design, semidefinite input recovery, and sparse Gram factors. It establishes the scope of this course adaptation and leaves open the possibility of equivalent formulations in other work.

## What each source contributes

1. [Cavraro and Kekatos, Theorem 1 and discussion, p. 6](https://arxiv.org/pdf/1802.06027#page=6). The noiseless recovery result uses full observation and a rank condition on leaf inputs. The present question is the effort needed to distinguish contractions of a given hierarchy at a specified error radius.
2. [Bhela, Kekatos and Veeramachaneni, pp. 2–4](https://arxiv.org/pdf/1806.08836#page=3). The design screens inverter injections and separates predicted measurements for load states. The project changes the target to shared-line status and removes individual actuator constraints for exact Gram recovery.
3. [Du, Engelmann, Jiang, Faulwasser and Houska, Section 3.3, p. 4](https://arxiv.org/pdf/1912.09017#page=4). Their AC admissible-input design uses a covariance trace to estimate admittances. This motivates the mean-variance control with the same available input directions.
4. [Harman and Müller, pp. 7–8](https://arxiv.org/pdf/1709.10320#page=8). The symmetric distance allows both candidate models to refit. In this project each tree chooses one gain vector for all trials, and all supports compete. The manuscript and published titles differ.
5. [Skanda and Lebiedz, Algorithm 1, pp. 11–13](https://arxiv.org/pdf/1101.3663#page=12). Their finite restrictions and adverse-parameter solves handle robust discrimination in nonlinear models. The present interval construction makes a finite description possible before optimization.
6. [Dette and Titoff, Theorem 3.1, p. 11](https://arxiv.org/pdf/0908.1912#page=11). The equivalence of discrimination and estimating an added term under a linear rival is an important precedent. Here the separate step is reducing all competing supports, with both sides uncertain, to one-coordinate variance tests.
7. [Sagnol, Theorems 3.3 and 4.1, pp. 9–10 and 13](https://arxiv.org/pdf/0912.5467#page=9). Multiresponse c- and A-optimal designs with finitely many available experiments admit second-order cone formulations. A fixed menu is useful as an optimized control. The unrestricted physical probes of this project have arbitrary signed directions.
8. [Boyd and Vandenberghe, Convex Optimization, ``5.2, 7.5, 9.5 and 11](https://web.stanford.edu/~boyd/cvxbook/bv_cvxbook.pdf#page=399). These sections treat duality, information matrices, Newton methods and barriers. The observation-specific operator, bound witnesses and calibration test are derived in the project.
9. Topo revision `65a72617c7cb2cd28b4e9846888ee585bdc62353`, seed 21. The repository records `silent/data/homes6.json` and `silent/data/homes10.json` contain the original meter selections and scales. The archived `quality/ac_inputs.json` contains the operating point and measured gain offsets. The optional repository check `nested/audit_topo.py` compares the exported records with the locked simulator and its archived voltage responses. The additional candidate groups, widths and prices are stated modeling choices. The 32-meter geometry and shuffles are synthetic.
10. [Cheong and Manchester, Algorithm 1 and randomization, p. 6](https://arxiv.org/pdf/1310.7262#page=6). A lifted design can require randomized input extraction under restrictions on sequences. Here a factor has exactly the same effort and distances because enough signed trials are available.
11. Chuan Wu, COMP9602 Optimization, Fall 2026. The local course materials are indexed below.
12. [Zheng, Sootla and Papachristodoulou, Definition 2, p. 3](https://arxiv.org/pdf/1909.11076#page=3). The factor-width characterization explains why adding arbitrary embedded positive semidefinite two-by-two blocks traces out exactly the menu of signed trials with at most two active meters.

## Course map

| Lecture and PDF pages | Concept | Where it appears |
|---|---|---|
| 2, pp. 7–8 | Positive semidefinite order | The homogeneous test on a coordinate and the matrix lower bound |
| 6, pp. 7–8 | Second-order cones | The exact two-active-meter comparator, Chinese p. 13 |
| 6, pp. 17–19 | Semidefinite programming | The primary program (6), the independent block program (13) |
| 7, p. 14 | Weak duality | Evaluating a lower bound from any witness in (10) |
| 11, pp. 9–12 | Newton directions | Matrix derivatives in Section IV-B |
| 13, pp. 4–11 | Log barriers | Initialization, centering and gap control in Section IV |

## What is specific here

* All trees come from independent contractions of a fixed nested or disjoint family. Private gains are unrestricted above. A rescaling at the largest shared coordinate turns every relaxed direction into a physical pair when the positive width is at least the minimum gain.
* At a particular optimum, complementary slackness allows a stronger calibration conclusion. The dual directions in (11) give sufficient widths below one. For the reported numerical matrices the data certify a relative cost difference. The thresholds are sufficient and need not be minimal.
* The narrow-interval check in `intervals.py` uses one linear separator per difference box. It keeps exponential enumeration confined to genuinely narrow coordinates. That program can require a different decoder. The simple half-threshold guarantee refers to a design satisfying (6).
* Section V-B also tests whether solo and coordinated experiments can share one allocation. In the two copies of (13), the Gram matrices agree on the diagonal. The resulting minimax ratio and the test obtained by adding their dual inequalities appear on p. 14 of the Chinese notes. This diagnostic imposes no common allocation on the main problem.
* The gain from relaxing a participation restriction, the gain under identical probe permissions, the cost of refit protection and the matched AC recovery counts use four distinct comparisons. None estimates a population-level percentage for real networks.
