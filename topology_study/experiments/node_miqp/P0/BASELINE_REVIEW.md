# Baseline-set review for D21 (citations checked 2026-12-18)

Written by a web check of ext_spec section 2.5 (the P0 design spec) on 2026-12-18; generic technical searches only. VERIFIED = bibliographic data confirmed (Crossref, arXiv or publisher); method details as stated per entry. Not yet a decision: which methods join the baseline set is the user's call (D21).

## Summary

All 8 cited sources in ext_spec Sec. 2.5 exist and their bibliographic data are confirmed (Crossref, arXiv or publisher). Several details need correcting, and the table misses the closest published comparators.

Bibliographic additions and fixes:
- **Park, Deka, Chertkov:** PSCC 2018, DOI 10.23919/PSCC.2018.8442881, arXiv:1710.10727. Its journal extension is TCNS 7(3):1428-1440, 2020, DOI 10.1109/TCNS.2020.2979882, arXiv:1803.04812. That version states its proofs for hidden nodes of degree greater than three, while PSCC needs >= 3. A cabinet with exactly two children meets PSCC but not the TCNS condition.
- **Karunarathne, Liu, Ochoa, Alpcan:** TPWRS 40(3):2465-2477, May 2025, DOI 10.1109/TPWRS.2024.3474672. Its data are smart-meter V and I (5-min, 60 days, a real 14-customer Victorian network); phase is an output. Junction nodes ('direct', 'semi-direct', 'indirect') are created, according to the authors' slides.
- **Still UNVERIFIED** (full text not reachable):
  - the 'Project EDGE' networks and 'No. 2: 46 customers, synthetic' in EXPERIMENTS.md near line 350;
  - the power factor 'uniform 0.90-0.99 inductive' in edp_feeder.py line 23;
  - whether P and Q enter Karunarathne's regressions.
- **Deka, Backhaus, Chertkov:** TCNS 5(3):1061-1074, 2018, DOI 10.1109/TCNS.2017.2673546. The missing-data variant is ECC 2016 (arXiv:1603.01650). The table understates what it needs: a known candidate graph with line impedances, known injection covariances at hidden nodes, and hidden nodes more than two hops apart. It is not applicable to our cabinets.
- **Bolognani et al.:** CDC 2013, pp. 1659-1664, DOI 10.1109/CDC.2013.6760120. Weng, Liao, Rajagopal: TPWRS 32(4):2682-2694, 2017, DOI 10.1109/TPWRS.2016.2628876. Both need voltage at all buses and assume uncorrelated injections, and neither has latent nodes. The spec's reading is confirmed.
- **Short:** TSG 4(2):651-658, 2013, DOI 10.1109/TSG.2012.2219081. Its 'partial' latent-node entry is UNVERIFIED.
- **Choi et al.:** JMLR 12:1771-1812, 2011. The paper's main algorithm is CLGrouping, not RG; a reviewer may ask why RG.
- **Cavraro and Kekatos:** TCNS 6(3):980-992, 2019 and L-CSS 2(4):689-694, 2018. Hidden nodes are handled only partly (a reduced feeder under partial observation). Also cite Taheri, Kekatos, Cavraro, PowerTech 2019 (DOI 10.1109/PTC.2019.8810900): it is the closest prior exact mixed-integer topology search.

Competitive verdicts:
- **Park et al.:** YES. It uses the same data (|V|, P, Q at meters, known PCC, no phasors) and the same target (a tree with latent nodes). Its uncorrelated-injection assumption is violated, but that is no reason to drop it; keep 'add'.
- **Karunarathne et al.:** comparable but probably not reproducible (heuristic thresholds, closed access, no code, needs all customers metered). Read the full text first; otherwise list it as related work and say why.
- **Deka, Bolognani, Weng:** NO.
- **Short:** covered by resid/rrows.
- **Cavraro and Kekatos:** an active method, related work for C2.

Missing comparators a reviewer would expect:
- **Flynn et al. 2023** (TSG 14(5):3850-3861, DOI 10.1109/TSG.2023.3239650), with its predecessor **Pengwah et al. 2022** (IEEE Syst. J. 16(4):5708-5719, DOI 10.1109/JSYST.2021.3128175). They estimate smart-meter voltage sensitivities and the transformer voltage, then build a Steiner tree with latent internal nodes by RG with backtracking and candidate selection. This is the closest published passive method, and the strongest candidate to add.
- **Fang et al. 2024** (IJEPES 158:109949, DOI 10.1016/j.ijepes.2024.109949, open access, verified from the full text). It is the three-phase version (|V|, |I|, power factor; IEEE European 55-node feeder) and suits E15.
- **Feng, Du, Ding 2024** (TSG 15(6):5826-5839, DOI 10.1109/TSG.2024.3435069). A metaheuristic search with latent nodes and no phase angles; its data quantities are UNVERIFIED.

Also seen, not counted among the three:
- Cunha, Freitas, Trindade, Santoso, TSG 11(6):5028-5038, 2020, DOI 10.1109/TSG.2020.3004096. LV smart-meter regression for topology, line parameters and phases, using 15 days of hourly data; its latent-node handling is UNVERIFIED.
- Mohammadi, Bui, Su, PESGM 2025, arXiv:2502.18939. Allows degree-2 latent poles but assumes uniform, known resistance and zero hidden injections, so it is a weak baseline.
- Moffat, Bariya, von Meier, TSG 11(1):846-856, 2020. Needs D-PMU phasors, so it is not applicable.
- The tutorial by Deka, Kekatos, Cavraro, TSG 15(1):999-1013, 2024, DOI 10.1109/TSG.2023.3271902, should be cited.

All web searches used only generic technical keywords. No code or project files were changed.

## Cited methods

### S. Park, D. Deka, M. Chertkov, "Exact Topology and Parameter Estimation in Distribution Grids with Minimal Observability," 2018 Power Systems Computation Conference (PSCC), Dublin, June 2018, pp. 1-6. DOI 10.23919/PSCC.2018.8442881; arXiv:1710.10727 (v1 30 Oct 2017, v2 12 Mar 2018). Journal extension: S. Park, D. Deka, S. Backhaus, M. Chertkov, "Learning With End-Users in Distribution Grids: Topology and Parameter Estimation," IEEE Trans. Control Netw. Syst. 7(3):1428-1440, Sep 2020. DOI 10.1109/TCNS.2020.2979882; arXiv:1803.04812.

- Status: VERIFIED: title, authors, venue, year, DOI and arXiv id. The spec row is correct; add the PSCC venue and DOI, and cite the TCNS 2020 extension as well. Crossref misspells the authors as 'Seiun Park' and 'Chcrtkov'; use the arXiv spelling. Our code (passive_baselines.park) follows the PSCC version: the moments in eq. (5), resistance distances in (6) and finite-sample RG in Sec. III-B.
- Data needs: Time-stamped voltage magnitudes plus active and reactive injections (P, Q) at the end-user (leaf) meters only. The root/substation is known and held at nominal voltage. No phase angles, line parameters, number of hidden nodes or hidden-node injection history are needed; Algorithm 2 uses only E[v_a p_b], E[v_a q_b], E[p^2], E[q^2] and E[pq]. Assumptions: (1) a lossless linearised LC-PF model; (2) injections uncorrelated across nodes (Assumption 2); (3) a non-degenerate per-node P-Q moment matrix (Assumption 3), which a fixed power factor makes singular; (4) hidden nodes of degree >= 3 (Assumption 1). Samples: the experiments use 1,000-10,000 samples on 100-node random trees and a 56-node IEEE-based feeder. The paper claims O(|V| log |V|) samples 'under some mild assumptions' and defers the proof to the extended version.
- Latent nodes: Yes. Output is a tree with the hidden nodes inferred, plus r and x for each line. Pairwise resistance and reactance distances between metered nodes are estimated first; finite-sample recursive grouping with tolerance eps then builds the tree, raising eps x1.5 when no relation updates. PSCC requires hidden-node degree >= 3. The TCNS 2020 abstract states its proofs for hidden buses of degree 'greater than three'. A cabinet with exactly two children has degree 3: it meets the PSCC condition but not the TCNS proof condition as stated. Check before claiming the guarantees apply.
- Competitive here: YES. It uses the same data (meter |V|, P, Q, known PCC, no phasors) and has the same target (a radial tree with latent nodes, plus impedances). Its uncorrelated-injection assumption is violated by real household profiles and by M-set batteries/PV. That explains possible weak results but is not a reason to drop it. The spec's 'add' recommendation stands: the code exists and it costs little.
- Sources: https://arxiv.org/abs/1710.10727v2 ; https://ar5iv.labs.arxiv.org/html/1710.10727 ; https://arxiv.org/abs/1803.04812v3 ; Crossref records for 10.23919/pscc.2018.8442881 and 10.1109/tcns.2020.2979882

### E. Karunarathne, M. Z. Liu, L. F. Ochoa, T. Alpcan, "Using Real Smart Meter Data to Construct Three-Phase Low Voltage Network Models," IEEE Trans. Power Systems 40(3):2465-2477, May 2025 (online Oct 2024). DOI 10.1109/TPWRS.2024.3474672. No arXiv version; closed access.

- Status: VERIFIED bibliographically. Crossref gives vol. 40, no. 3, pp. 2465-2477, May 2025, matching edp_feeder.py's 'IEEE TPWRS 40(3) 2025'. Method details are verified only at abstract and slide level; the full text was not reachable. UNVERIFIED: (a) 'two Project EDGE networks' and 'No. 2: 46 customers, synthetic data' (EXPERIMENTS.md near line 350); (b) power factor 'uniform 0.90-0.99 inductive' for the synthetic network (edp_feeder.py line 23). No accessible source mentions Project EDGE, a 46-customer network or that power-factor range. Check them in the full text before citing.
- Data needs: Smart-meter data only, with no GIS or prior network data. Abstract: real smart-meter voltage and current (V, I) at 5-min resolution for 60 days, from a real 14-customer LV network in Victoria, Australia. The slides say the approach needs smart-meter data from all customers. Method: two multiple linear regression models with clustering and Spearman correlation. Whether P, Q or power factor also enter the regressions is UNVERIFIED. Phase is an output (phase groups), not an input, so the spec's 'meter V, P, Q (and phase)' should read 'meter V, I (P/Q unverified); phase groups estimated'. Outputs: topology, line impedances and phase groups of a three-phase model. Reported mean error about +/-1 V between measurements and power-flow simulation.
- Latent nodes: Yes, according to the authors' slides (secondary source). Node identification has seven stages: k-means on regression R^2/RMSE finds candidate nodes, and Spearman voltage correlation refines them. Created nodes are classed 'direct' (connecting only meters), 'semi-direct' (one direct node plus meters) or 'indirect' (combinations of identified nodes). These are unmetered pole/junction nodes. The exact rules and thresholds are UNVERIFIED.
- Competitive here: Comparable data and target: smart meter only, latent junctions, LV, no phasors, three-phase, and it is the E15 reference, so a reviewer may ask for it. But it is a multi-stage heuristic with data-tuned clustering thresholds, published only as a closed-access paper without code, and validated on one 14-customer network. Keep the spec's recommendation: read the full text first. Implement it only if every stage's rule and threshold is specified. Otherwise list it as related work and state why (not reproducible from the publication; requires all customers metered).
- Sources: Crossref 10.1109/TPWRS.2024.3474672 ; https://findanexpert.unimelb.edu.au/scholarlywork/1937603-using-real-smart-meter-data-to-construct-three-phase-low-voltage-network-models ; Semantic Scholar record (abstract) ; authors' slides https://energy.unimelb.edu.au/__data/assets/pdf_file/0003/4819314/ES-Eshan-Karunarathne.pdf (seen only through search snippets)

### D. Deka, S. Backhaus, M. Chertkov, "Structure Learning in Power Distribution Networks," IEEE Trans. Control Netw. Syst. 5(3):1061-1074, Sep 2018. DOI 10.1109/TCNS.2017.2673546 (preprints arXiv:1501.04131 Part I and arXiv:1502.07820 Part II). Missing-data variant: D. Deka, S. Backhaus, M. Chertkov, "Learning Topology of the Power Distribution Grid with and without Missing Data," European Control Conference (ECC) 2016, arXiv:1603.01650.

- Status: VERIFIED bibliographically (Crossref). The spec row is right in substance but understates what the method needs. Which preprint corresponds to the TCNS 2018 article is UNVERIFIED.
- Data needs: Full observation: voltage magnitudes at all non-substation nodes. The operating tree is the minimum spanning tree of a given loopy permissible-edge graph (or the complete graph), weighted by the variance of voltage-magnitude differences. No line parameters are needed. Missing-data case: voltages at observed nodes only, but the impedances of all candidate lines and the injection covariances at all nodes, missing ones included, must be known. Injections are uncorrelated across nodes; LC-PF/LinDistFlow model.
- Latent nodes: Limited. Missing nodes must be separated by more than two hops (Assumption 2; the text also says 'at least two'). A known candidate graph with impedances is required. Adjacent unmetered cabinets (series cabinet lines as in F397) or cabinets next to laterals violate this. Handling unknown hidden covariances is left as future work.
- Competitive here: NO. It needs data we do not have: a candidate graph with line impedances and injection covariances at hidden nodes. Its hidden-node separation condition fails for our cabinets. List it as related work and state why. The multiphase follow-up (Deka, Chertkov, Backhaus, IEEE TPWRS 35(3):1663-1673, 2020) relies on voltage angles, according to Fang et al. 2024, so it is not applicable either.
- Sources: Crossref (10.1109/tcns.2017.2673546) ; https://arxiv.org/abs/1501.04131 ; https://arxiv.org/abs/1603.01650 ; https://ar5iv.labs.arxiv.org/html/1603.01650

### S. Bolognani, N. Bof, D. Michelotti, R. Muraro, L. Schenato, "Identification of power distribution network topology via voltage correlation analysis," 52nd IEEE Conference on Decision and Control (CDC), 2013, pp. 1659-1664. DOI 10.1109/CDC.2013.6760120.

- Status: VERIFIED: full text read from the authors' PDF; DOI and pages from Crossref.
- Data needs: Voltage magnitudes at all nodes; no phasors and no injections. Active and reactive demands are assumed uncorrelated across nodes with finite variance (Assumption 5). Approximate linear model. Simulations use the IEEE 37-bus feeder with the nonlinear model, realistic demands and measurement noise; data sizes 1,440-5,760 samples.
- Latent nodes: No. It returns a graph over the measured nodes only. The paper names the case where not all nodes are monitored (hidden variables in the Markov random field) as future work.
- Competitive here: NO, because it has no latent nodes. The spec is correct: use it only as a labelled supplement (closest coded builders: volt and volt_m).
- Sources: https://automatica.dei.unipd.it/wp-content/uploads/2022/03/CDC13_Topology_Identification.pdf ; Crossref

### Y. Weng, Y. Liao, R. Rajagopal, "Distributed Energy Resources Topology Identification via Graphical Modeling," IEEE Trans. Power Systems 32(4):2682-2694, July 2017. DOI 10.1109/TPWRS.2016.2628876.

- Status: VERIFIED: full text read from a co-author's PDF; bibliographic data from journal listings.
- Data needs: A voltage time series at every bus (each bus is a variable; the reference bus is fixed). Voltage phasors are preferred. For smart meters a magnitude-only approximation I(|Vi|;|Vj|) is given, justified by the small variance of the phase angles. Current injections are assumed independent (Lemma 1). Historical data are needed; tests use IEEE and EPRI feeders and PG&E data.
- Latent nodes: No. It returns a mutual-information maximum-weight spanning tree (Chow-Liu, built with Kruskal) over the measured buses, with an extension for partially meshed grids.
- Competitive here: NO, because it has no latent nodes. The spec is correct: supplement only, labelled.
- Sources: https://yzliao.github.io/pub/TPS_info.pdf ; https://asu.elsevierpure.com/en/publications/distributed-energy-resources-topology-identification-via-graphica

### T. A. Short, "Advanced Metering for Phase Identification, Transformer Identification, and Secondary Modeling," IEEE Trans. Smart Grid 4(2):651-658, June 2013. DOI 10.1109/TSG.2012.2219081.

- Status: VERIFIED bibliographically; method verified at abstract level only. The spec's 'partial' entry for hidden nodes is UNVERIFIED (full text not read).
- Data needs: AMI voltage and kWh (interval energy) data from two circuits. Uses linear regression and basic voltage-drop relations. Also does phase and transformer identification, meter-to-transformer mapping, unmetered-load detection and primary-voltage profiles.
- Latent nodes: The abstract says secondary connectivity and impedance models 'can be auto generated'. Whether shared secondary junction nodes are created is UNVERIFIED.
- Competitive here: Partly. It is regression-based secondary modelling. Keep the spec's entry: covered by resid/rrows; cite it.
- Sources: Crossref ; https://manuscript.isc.ac/Inventory/49/80529.htm

### M. J. Choi, V. Y. F. Tan, A. Anandkumar, A. S. Willsky, "Learning Latent Tree Graphical Models," Journal of Machine Learning Research 12:1771-1812, 2011; arXiv:1009.2722. The RG builder's source.

- Status: VERIFIED (title, authors, venue, volume, pages).
- Data needs: An additive tree metric (information distances) between the observed variables. Here it comes from the meters through the shared-resistance front end.
- Latent nodes: Yes. Recursive grouping builds the latent tree bottom-up by finding sibling groups. It assumes minimal latent trees, with hidden nodes of degree >= 3. That condition is from memory and from the descriptions in Mohammadi et al. 2025 and Fang et al. 2024; it was not re-read in the JMLR text.
- Competitive here: Already in the set (RG). Note: the paper's main contribution is CLGrouping (CLRG/CLNJ), which the authors find more efficient than RG on large-diameter trees. A reviewer may ask why RG and not CLGrouping. Consider stating this, or adding CLRG/CLNJ as builders at small cost.
- Sources: https://jmlr.org/papers/volume12/choi11b/choi11b.pdf ; https://ar5iv.arxiv.org/html/1009.2722

### G. Cavraro, V. Kekatos, "Inverter Probing for Power Distribution Network Topology Processing," IEEE Trans. Control Netw. Syst. 6(3):980-992, 2019. DOI 10.1109/TCNS.2019.2901714; arXiv:1802.06027. Also: G. Cavraro, V. Kekatos, "Graph Algorithms for Topology Identification Using Power Grid Probing," IEEE Control Systems Letters 2(4):689-694, 2018, DOI 10.1109/LCSYS.2018.2846801, arXiv:1803.04506. And: S. Taheri, V. Kekatos, G. Cavraro, "An MILP Approach for Distribution Grid Topology Identification using Inverter Probing," IEEE PowerTech Milan 2019, pp. 1-6, DOI 10.1109/PTC.2019.8810900, arXiv:2004.02370.

- Status: VERIFIED (Crossref and arXiv). The spec row needs a correction: its 'yes' for hidden nodes holds only partly.
- Data needs: Commanded short perturbations of inverter injections (probing) and the resulting voltage-magnitude responses; load knowledge is not needed. TCNS 2019: probing the leaf nodes is enough for exact recovery if voltages are metered at all buses. L-CSS 2018: voltages only partly observed (for example only at the probed buses). Taheri et al.: noisy probing data, with the topology found by an MILP (the first, simpler MILP gave a tree in about 90% of the tests).
- Latent nodes: Partial. With voltages metered at all buses, hidden nodes do not arise. With partial observation, the L-CSS paper recovers only a reduced feeder that resembles the actual one, not the full tree with its junctions.
- Competitive here: Not a passive baseline: it is an active method with free probing, not bought orders under a budget. It belongs in related work for C2; RAND-H, RAND-F and EXC remain the probing baselines. Cite Taheri, Kekatos and Cavraro 2019 explicitly: it is the closest prior exact mixed-integer topology search, relevant to both the node MIQP (C1) and probing (C2).
- Sources: Crossref ; https://ar5iv.arxiv.org/html/1802.06027 ; https://arxiv.org/abs/1803.04506v2 ; https://ar5iv.labs.arxiv.org/html/2004.02370

## Missing comparators a reviewer would expect

### C. Flynn, A. B. Pengwah, R. Razzaghi, L. L. H. Andrew, "An Improved Algorithm for Topology Identification of Distribution Networks Using Smart Meter Data and Its Application for Fault Detection," IEEE Trans. Smart Grid 14(5):3850-3861, Sep 2023. DOI 10.1109/TSG.2023.3239650. Predecessor: A. B. Pengwah, L. Fang, R. Razzaghi, L. L. H. Andrew, "Topology Identification of Radial Distribution Networks Using Smart Meter Data," IEEE Systems Journal 16(4):5708-5719, Dec 2022 (online Dec 2021). DOI 10.1109/JSYST.2021.3128175.

- Why: The closest published passive comparator, and missing from the spec table. Data: smart meters only. Voltage sensitivity coefficients are estimated by a physically constrained quadratic program, with the unmetered LV transformer voltage estimated (Pengwah 2022 held it constant). Output: a Steiner tree with customers as leaves and unmetered ('concealed') internal nodes, built by recursive grouping with backtracking into several candidate topologies and chosen by combined goodness-of-fit measures. Single-phase model. Tests: random topologies with noise and real Australian smart-meter data (Pengwah 2022 also the IEEE European LV feeder). Competitive: YES, with the same data and target. Its front end resembles our shared-resistance/r_hat front end plus RG, so a reviewer would expect it. Cost: medium (a Gurobi QP plus RG backtracking and selection). Verified: bibliographic data (Crossref) and abstracts. The latent-node and transformer-voltage details come from the related-work section of Fang et al. 2024 (secondary). The exact meter quantities in Flynn 2023 are UNVERIFIED.
- Sources: Crossref 10.1109/tsg.2023.3239650 and 10.1109/jsyst.2021.3128175 ; https://ieeexplore.ieee.org/document/9641748 ; Fang et al. 2024 (open access) Sec. 1.1

### L. Fang, A. B. Pengwah, L. L. H. Andrew, R. Razzaghi, M. A. Munoz, "Three-phase voltage sensitivity estimation and its application to topology identification in low-voltage distribution networks," International Journal of Electrical Power & Energy Systems 158:109949, 2024 (online 30 Mar 2024). DOI 10.1016/j.ijepes.2024.109949. Open access, CC BY.

- Why: VERIFIED from the full text. Data: smart-meter voltage magnitude, current magnitude and power factor with lead/lag flag (equivalent to P and Q), at 5-min resolution (288 samples a day). Targets three-phase LV networks with single-phase loads. A constrained optimisation estimates the three-phase sensitivity matrix and the unmetered LV transformer voltage. An enhanced recursive grouping with backtracking and candidate-topology selection then builds a Steiner tree with unmetered internal (latent) nodes. Tests: the IEEE European 55-node LV feeder and synthetic networks. It reports four-fold better sensitivity accuracy and fewer topology mistakes than Flynn 2023. Competitive: YES, the same target and data with no phasors. It fits E15 (three-phase physics) especially well. Cost: medium to large.
- Sources: https://minerva-access.unimelb.edu.au/server/api/core/bitstreams/26bfcb36-fcc3-4676-9b6d-9099b38c3e13/content (accepted PDF, text extracted locally)

### N. Feng, Y. Du, Y. Ding, "A Heuristic-Search-Based Topology Identification and Parameter Estimation Method in Low Voltage Distribution Grids With Low Observability," IEEE Trans. Smart Grid 15(6):5826-5839, Nov 2024. DOI 10.1109/TSG.2024.3435069.

- Why: Abstract-level verification only (closed access). Covers LV grids with unknown topology and line parameters, without phase-angle information, and claims to recover the complete topology with 'numerous latent nodes'. Method: candidate distance-topology matrices are scored against the observations and searched by an enhanced stochastic fractal search (a metaheuristic); an improved hierarchical clustering then recovers the full tree. Tests: real Shenzhen LV grids and the IEEE European LV feeder (55 loads). It is a search-based competitor to our exact MIQP search with the same target, so a reviewer would expect it to be cited. UNVERIFIED: the exact meter quantities (presumably smart-meter |V| with P, Q), whether the transformer voltage is measured, and sample sizes. Reproduction cost is large (no code; metaheuristic), so cite it as related work unless code can be obtained.
- Sources: Crossref 10.1109/tsg.2024.3435069 ; Semantic Scholar record (CorpusId 271563877)

