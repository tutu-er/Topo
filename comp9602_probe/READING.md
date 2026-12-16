# Reading record for the report

Checked on 16 December 2026. The four leads in the project note were
supplemented by searches for distribution-grid probing and topology
identifiability, maximin model-discrimination design, AC optimal
experiment design, minimax interchange, and testing two convex sets.
Terms included 配电网主动探测 and 拓扑辨识. This was a focused comparison.
No correction affecting the cited claims was apparent in the sources
checked. Version equivalence outside those claims is unverified.

No matching files were found in the project's local literature index.
The eight research references below were consulted in the body of public
full texts, at the specified locations. No subscription session or local
PDF archive was needed. Publication details in the bibliography refer
to the journal or proceedings record. Page numbers below refer to the
versions actually read. Statements based on abstracts alone were excluded.

| Key | Publication and version read | Location and use |
|---|---|---|
| cavraro | G. Cavraro and V. Kekatos, [journal record](https://doi.org/10.1109/TCNS.2019.2901714), [arXiv v3](https://arxiv.org/pdf/1802.06027v3) | pp. 3–6, Sec. III, especially Theorem 1 and Sec. III-C. Full row rank, all leaves probed and all bus voltages observed are sufficient for the stated noiseless identifiability result. Relaxation of the fit is a different step. |
| placement | G. Cavraro, A. Bernstein, V. Kekatos and Y. Zhang, [journal record](https://doi.org/10.1109/LCSYS.2019.2926101), [author-hosted paper](https://engineering.purdue.edu/~kekatos/papers/L-CSS-2019.pdf) | pp. 3–5, (11)–(12), Theorem 1 and the discussion after Fig. 5. Switch status recovery on specified line infrastructure with ideal covariance inputs. A sufficient placement uses meters on paths between boundary nodes in each island. No minimality is asserted. |
| bhela | S. Bhela, V. Kekatos and S. Veeramachaneni, [journal record](https://doi.org/10.1109/TPWRS.2019.2906306), [arXiv v2](https://arxiv.org/pdf/1806.08836v2) | pp. 2–4, (6)–(12). Candidate library, robust voltage test over load uncertainty, maximum sum of pairwise distances and randomized rounding for larger designs. |
| du | X. Du et al., [proceedings record](https://doi.org/10.1016/j.ifacol.2020.12.163), [arXiv v2](https://arxiv.org/pdf/1912.09017v2) | pp. 3–4, Secs. 3.2–3.3, (5)–(6), Algorithm 1. The trace of the inverse Fisher information and a charge for moving controls are used to estimate parameters on known connections. |
| harman | R. Harman and W. G. Müller, [published open text](https://onlinelibrary.wiley.com/doi/full/10.1002/bimj.201900074) | Secs. 2.1–2.3, Proposition 2.1 and closing discussion. Symmetric minimum response distance, concavity in design measures, box-constrained least squares, and sensitivity to nominal sets. Cuboids are their computational choice, not a general requirement. |
| skanda | D. Skanda and D. Lebiedz, [journal record](https://doi.org/10.1007/s10107-012-0532-0), [arXiv v2](https://arxiv.org/pdf/1101.3663v2) | pp. 5 and 10–13, especially (36), Algorithm 1 and its convergence discussion. Robust KL, finite subproblems and augmentation. Their nonlinear inner search uses multiple starts and a local procedure. The LP/QCQP interval in this report uses different structure. |
| sion | M. Sion, [published article](https://msp.org/pjm/1958/8-1/pjm-v8-n1-p14-p.pdf), [DOI](https://doi.org/10.2140/pjm.1958.8.171) | p. 174, Theorem 3.4. Compact convex sets, quasi-concavity/quasi-convexity and semicontinuity suffice. The game here is continuous and affine/convex. |
| gold | A. Goldenshluger, A. Juditsky and A. Nemirovski, [journal record](https://doi.org/10.1214/15-EJS1054), [arXiv v7](https://arxiv.org/pdf/1311.6765v7) | pp. 5–6, Sec. 2.3.1, (7) and remarks. Whiten and separate two Gaussian mean sets by their closest points. The abstention rule and AC noise experiment are choices for this project. |

The IEEE publication ranges were also cross-checked on the [coauthor's
publication list](https://engineering.purdue.edu/~kekatos/publications.html).
The online versions above supply the technical evidence. The paper uses
its own notation, feeder model specialization, structural budget calculation,
certificates and numerical comparisons.

## Code and simulation provenance

The Topo entry is a local software source. Its pinned tree is
65a72617c7cb2cd28b4e9846888ee585bdc62353, with input hashes in
[source_lock.json](source_lock.json). The original code is under
topology_study/ptid. Read cases/physics.py for the AC sweep, method/model.py
for GLS, variance and the old fixed-tree score, method/sets.py for line
counting, method/probe.py for the forecast, signed quotes and fit-based
sensitivity, and runs/node_study.py, node_probe.py and node_probe_roots.py
for simulator, participants and N6. The two READMEs under
experiments/node_miqp and experiments/probe_order distinguish the older
MIQP margin and hourly capped-evidence purchase comparison. Only archived
historical proposals and their gains enter the new N6 sample. The older
day-ahead decisions and enumeration values are excluded.
