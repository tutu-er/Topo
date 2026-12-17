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
   such an oracle. In the small examples we include all cuts in one conic program.
   For larger instances we discuss adding violated cuts. Re-estimating the trunk creates
   additional edges whose capacities cannot be purchased independently.
7. [Dörfler and Bullo, Schur complement and Theorem 3.4(3), pp. 1–2 and 15](https://arxiv.org/pdf/1102.2950#page=15).
   Kron reduction explains the complete graph obtained by removing a
   star center. Our center is the shared error in the trunk estimate. A
   Schur complement alone gives a lower bound. A feasible pair of wiring
   maps must also attain it. The lighter-side construction in Claim 1
   provides that pair.

## Inputs, course and independent verification

8. Topo, revision `65a72617c7cb2cd28b4e9846888ee585bdc62353`.
   [Input lock](../source_lock.json) and [preparation](../prepare.py).
   The simulator, residual scaling and path sensitivities are reused.
   The cut oracle, historical witnesses, device caps, conic design
   and AC comparison on this candidate family are implemented here. The old tariff problem
   has a separate protocol.
9. Chuan Wu, *COMP9602 Optimization*, HKU, Fall 2026. The page map below
    refers to the local course PDFs.
10. [Stoer and Wagner, Sec. 2, Theorem 2.1 and minimum-cut phases, pp. 586–589](https://www.cs.dartmouth.edu/~ac/Teach/CS105-Winter05/Handouts/stoerwagner-mincut.pdf).
    The dense implementation adds one vertex at a time by maximum adjacency,
    records the last cut and contracts the last two vertices. It uses integer
    capacities after clearing denominators. This is a known algorithm. The
    mathematical work is showing how it solves the worst comparison and
    deriving when the design must mix actions.
11. [Sion, Theorem 3.4, journal p. 174](https://msp.org/pjm/1958/8-1/pjm-v8-n1-p14-p.pdf).
    On the compact convex hull of all squared action-response vectors the
    payoff is bilinear on the capped expenditure simplex and the adversary's
    mean vector. Minimax interchange applies. Conditional on any pair,
    Jensen's inequality lets the adversary use a single parameter vector
    for that pair. Multiplying its coordinates by the pair probability
    gives a convex perspective. This yields the independent program in
    [limited.py](limited.py), function `benchmark`. Budget and upper-bound
    prices replace the uncapped maximum over actions. [reference.py](reference.py)
    also checks all pairs directly at fixed candidate allocations. Both checks
    use the engineering boxes. The historical witnesses attain the same minimum
    inside the screened sets.

| Lecture PDF | Pages | Use in the report |
| --- | --- | --- |
| 2, convex sets | 7, 16, 22 | Intersections of comparison halfspaces and separating supports |
| 3, convex functions | 6, 20 | Hypograph of a lower envelope of affine scores |
| 4, convex programs | 6–11 | Why maximizing that envelope admits global bounds |
| 7, duality I | 13–18 | Weak duality and upper bounds from averaged affine comparisons |
| 8, duality II | 5–6 | Using multipliers to prioritize tight comparisons |
| 9, duality III | 6–11 | A tight affine upper bound and a feasible six-home solution with matching value |
| 15, localization | 3–6 | Finding a violated cut for an optional restricted problem |

The project brief (`project_COMP9602_Fall2026.pdf`, pp. 1–3) asks for
a newly formulated optimization problem, prior work, model, algorithm,
correctness, performance, conclusions and numbered references in at
most five IEEE double-column pages. The project derives the cut identity
for one disputed segment with a single reporting lateral, its history
condition, and the capacity threshold under one reservation per action.
The novelty claimed is the course formulation and its derivation. The
minimum-cut algorithm, conic programming and maximin principle are
established tools.

| Printed pages | Contents |
| --- | --- |
| English 1–2 | Observation pattern, literature, device limits, robust program (6) |
| English 2–3 | Common nuisance parameter, tightness condition (9), cut (10), equal spending (13), conic program (14) and verification |
| English 3–4 | Protocol, voltage and history checks, two examples, algorithm performance |
| English 5 | Replay, slot reuse, eight daily demand caps, limitations, future work, assistance and references |
| Chinese 1–4 | Signal model, derivation, historical witnesses and six-home optimum |
| Chinese 5–7 | Capacity threshold, ten-home upper bound, simple algorithm and its scaling |
| Chinese 8–10 | AC counts, reusable slots, equal-spending guarantee, eight daily demand caps and error ranking |
