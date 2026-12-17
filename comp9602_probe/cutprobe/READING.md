# Prior work, scope and course connections

The numbers below follow the report. Comparisons use selected passages
of full texts, including public author manuscripts. Page numbers refer to
the linked versions. They describe the specific distinction supported by
each passage. The survey is focused on the course problem and does not
establish priority across all network design or power systems literature.

## How observations limit the question

1. [Cavraro and Kekatos, inverter probing, Theorem 1 and discussion, p. 6](https://arxiv.org/pdf/1802.06027#page=6).
   Their recovery condition uses probing at the leaves, sufficient input
   rank and a full vector of bus voltages. That is valuable when the task
   is recovering the grid. One fast customer voltage cannot support the
   same goal in our junction.
2. [Cavraro and Kekatos, graph algorithms, Assumption 1 and Sec. V, pp. 2–4](https://arxiv.org/pdf/1803.04506#page=2).
   Metered level sets recover a reduced grid under their access assumptions.
   We use a different observation pattern. The reporting lateral does not
   act, and the acting customers do not supply fast voltages. Restricting
   the disputed line to the reporter's path removes an explicit ambiguity.
3. [Bhela, Kekatos and Veeramachaneni, Part II, (6)–(12), pp. 2–4](https://arxiv.org/pdf/1806.08836#page=3).
   Their design screens feasible injections and promotes diversity to
   learn loads. Here we can check the whole command envelope at one fixed
   forecast. Covering all endpoints still leaves an invisible group if
   the only tests transfer within that group.

## What to protect against

4. [Harman and Müller, Secs. 2.1–2.3, Proposition 2.1](https://pmc.ncbi.nlm.nih.gov/articles/PMC9328432/).
   Symmetric discrimination allows both parameter vectors to move and
   yields a criterion concave in design weights. The report uses this
   principle. The two additional discrete choices are subsets of laterals.
   Each vector must fit one whole experiment and the historical record.
5. [Skanda and Lebiedz, (36) and Algorithm 1, pp. 11–13](https://arxiv.org/pdf/1101.3663#page=12).
   Their dynamic discrimination design iteratively adds adverse parameter
   scenarios. Our static, matched active-power changes yield affine
   comparisons after squaring amplitudes. We can identify the exact worst
   comparison by a cut under a historical support condition. We make no
   KL interpretation of the AC trial counts.

## What the graph contributes

6. [Chakrabarty, Mehta and Vazirani, Secs. 1 and 3.1, manuscript pp. 1, 3, 5–6](https://www.cs.dartmouth.edu/~deepc/PUBS/CMV-full.pdf#page=6)
   and [journal record](https://doi.org/10.1137/080735898).
   Budgeted maximin network design and using a minimization oracle for
   separation have precedents. Their ellipsoid analysis motivates using
   such an oracle. Our LP constraint generation has a different iteration
   bound. Here the designer buys tests. Re-estimating the trunk creates
   additional edges whose capacities cannot be purchased independently.
7. [Dörfler and Bullo, Schur complement and Theorem 3.4(3), pp. 1–2 and 15](https://arxiv.org/pdf/1102.2950#page=15).
   Kron reduction explains the complete graph obtained by removing a
   star center. Our center is the shared error in the trunk estimate. A
   Schur complement alone gives a lower bound. A feasible pair of wiring
   maps must also attain it. The lighter-side construction in Proposition 1
   provides that pair.
8. [Stoer and Wagner, Sec. 2, Theorem 2.1 and minimum-cut phases, pp. 586–589](https://www.cs.dartmouth.edu/~ac/Teach/CS105-Winter05/Handouts/stoerwagner-mincut.pdf).
   The dense implementation adds one vertex at a time by maximum adjacency,
   records the last cut and contracts the last two vertices. It uses integer
   capacities after clearing denominators. This is a known algorithm. The
   mathematical work in the report is proving that it solves our worst
   comparison and deriving when the resulting design must mix actions.

## Inputs, course and independent verification

9. Topo, revision `65a72617c7cb2cd28b4e9846888ee585bdc62353`.
   [Input lock](../source_lock.json) and [preparation](../prepare.py).
   The simulator, residual scaling and path sensitivities are reused.
   The graph oracle, its witnesses, the exchange LP and the comparison
   on this candidate family are implemented here. The old tariff problem
   has a separate protocol.
10. Chuan Wu, *COMP9602 Optimization*, HKU, Fall 2026. The page map below
    refers to the local course PDFs.
11. [Sion, Theorem 3.4, journal p. 174](https://msp.org/pjm/1958/8-1/pjm-v8-n1-p14-p.pdf).
    On the compact convex hull of all squared action-response vectors the
    payoff is bilinear in the expenditure simplex and the adversary's
    mean vector. Minimax interchange applies. Conditional on any pair,
    Jensen's inequality lets the adversary use a single parameter vector
    for that pair. Multiplying its coordinates by the pair probability
    gives a convex perspective. This yields the independent program in
    [reference.py](reference.py), without assuming a worst pair is flat.

| Lecture PDF | Pages | Use in the report |
| --- | --- | --- |
| 2, convex sets | 7, 16, 22 | Intersections of comparison halfspaces and separating supports |
| 3, convex functions | 6, 20 | Hypograph of a lower envelope of affine scores |
| 4, convex programs | 6–11 | Why maximizing that envelope admits global bounds |
| 7, duality I | 13–18 | Weak duality and the max-over-columns upper bound |
| 8, duality II | 5–6 | LP multipliers as prices for difficult comparisons |
| 9, duality III | 6–11 | Five binding cuts and equal marginal prices in the closed-form solution |
| 15, localization | 3–6 | Constructing a violated inequality from the current query |

The project brief (`project_COMP9602_Fall2026.pdf`, pp. 1–3) asks for
a newly formulated optimization problem, prior work, model, algorithm,
correctness, performance, conclusions and numbered references in at
most five IEEE double-column pages. The one-meter premise, the
4 milliohm floor and the all-tree mixing result are specific to this
project. Report pp. 1–2 define the observation and original convex
program. Pages 2–3 prove separation and the bounds. Pages 3–4 give
analytic solutions and performance. Page 5 checks the historical
condition, distinguishes observed errors from the guaranteed radius,
states limitations and includes an assistance disclosure.
