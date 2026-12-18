# Robust Subset Probing Before the Cost Rule Is Known

**COMP9602 · Individual project**

Choose the signals once, before a judge selects how to score the players' bills. Each score is divided by the smallest bill achievable if that score were known. The design minimizes the largest such ratio. A factor of 1.07870 means the chosen signals cost at most about 7.87% more under every allowed rule.

For a guided derivation see the Chinese notes, pp. 2–5. For the theoretical results start with Section IV of the English paper. The [source and lecture map](READING.md) distinguishes established tools from the arguments developed for this game.

## Run a single game

Use Python 3.10 or later. Start in the directory containing `scoregame/` and `tests/`. The following commands only need NumPy.

```sh
python -m scoregame --case homes6
python -m scoregame --case homes10
python -m scoregame 1 1 5 6
```

The last command accepts any list of at least two positive finite prices. Output includes an outward-rounded interval, matrix step count, rank tests, charges and signals. Use the full precision prices in [inputs.csv](inputs.csv) for exact comparisons with the report. The displayed signal matrix is a floating factor of a certified Gram matrix. Rounding its entries may reduce the separation slightly.

| Prices | Full optimization | With price and rank tests | Optimal factor | Explanation |
| --- | ---: | ---: | ---: | --- |
| Six homes, two players | 87 | 0 | 1 | One difference attains both individual bounds. |
| Ten homes, four players | 5,396 | 241 | 1.07870 | Equal energy minimizes the total. The peak and total determine the optimum. |
| Synthetic (1, 1, 5, 6) | 595 | 734 | 1.06019 | The two largest charges together are decisive. The extra tests cost 139 steps. |

A matrix step is one iteration of `design.solve`. These counts exclude independent reference solves and verification. A step of the single SDP in `reference.single` solves a different, larger system. It takes 6, 12 and 11 interior-point iterations on these examples. For four players it is a convenient direct implementation.

## What is being optimized?

Player `i` sends column `u_i` of a real matrix `U` and pays `d_i = c_i ||u_i||²`. Every proper subset, including the empty set, is a possible label. A member has a gain in [1, 2], others have gain zero. Every explanation can fit a common offset and the gains separately, holding them constant for the whole matrix. Distinct response sets must be at least one unit apart in Euclidean distance. This gives a deterministic decoding guarantee for errors of norm strictly below one half.

1. **Signal design.** Project out the common offset. The centered Gram matrix `X = UᵀU` must dominate `(e_i−e_j)(e_i−e_j)ᵀ` for each pair in the positive semidefinite order. Every feasible matrix factors into `m−1` rows. The equivalence uses all proper subsets and independent gains of width at least one above the unit floor.
2. **Uncertain score.** Write `P_k` for the sum of the `k` largest charges and `β_k` for its attainable minimum. Minimize `max_k P_k(d)/β_k`. The prefix tests cover every norm invariant to signs and permutations and monotone on nonnegative inputs. Each score uses its own best feasible design as the reference.
3. **Simplest exact formulation.** Use the scaled dual of each benchmark to embed all denominators in one SDP. Equations (3)–(6) correspond to `reference.single`. The exponentially many box comparisons in `reference.boxes` are an independent check for small inputs.
4. **Matrix algorithm.** The same update computes a benchmark or the joint design. Weight players by the charges that matter and pairs by the contrasts hardest to distinguish. Solve `Y C Y = L` by a matrix square root. Reweight both groups using (15). Averaging positive matrices and their inverse bounds gives (16). A relative gap test replaces a fixed iteration count.
5. **When to stop earlier.** Test the exact price conditions before computing scores. Use the geometric mean of feasible matrices to turn the remaining gap into a bound on all optimal charges. If the intermediate ranks pass (17), the two-score optimum suffices. A failed or inconclusive test triggers full optimization.

The cost of learning the score is bounded above by `3(m−1)/(2m−1)` for positive prices. The constant `3/2` is sharp across dimensions. The finite-dimensional expression is an upper bound. An exact simultaneous optimum exists precisely when at least `m−1` players tie at the highest price. The weaker test for equal energy to minimize the total is that the two lowest prices sum to at least the mean.

## Repeat the study

Tested with CPython 3.10.20. The package versions are pinned in [requirements.txt](requirements.txt). For reproducible comparisons use single-threaded BLAS. The study entry point also sets a thread limit. The commands below write to a new `rerun/` folder.

```sh
python -m pip install -r scoregame/requirements.txt
python -m pytest -p no:cacheprovider -q tests/test_scoregame.py
python -m scoregame.study rerun
python -m scoregame.study rerun --verify
python -m scoregame.screen rerun/screen.json
python -m scoregame.screen rerun/screen.json --check
python -m scoregame.paper rerun --dest rebuilt
```

The last command first checks the witnesses, tables, traces and shortcut results. It creates `numbers.tex` and vector figures in `rebuilt/report` and `rebuilt/notes`. In the full Git checkout, omit `--dest rebuilt` to regenerate directly in the source projects. The separate LaTeX archive already includes all inputs for both documents.

| File in the output directory | What to check |
| --- | --- |
| `summary.csv` | Optimal value intervals, steps, box SDP values and least-squares separation by case and score |
| `performance.csv` | Seven methods, all prefix ratios and worst-score intervals. The two-score row is evaluated again under every score. |
| `signals.csv` | One factor for each full joint design, with one-based row and player numbers |
| `witnesses.json` | Primal matrix, dual prices, pair distribution, test vectors and exact rational endpoints for the 16 main runs. Independent numerical SDP results are stored separately in each record. |
| `screen.json` | Standalone price tests, partial rank solves, fallback runs and exact final intervals |
| `trace.csv` | Bounds at each iteration for fixed input budgets. Histories are independent of the final rational repair. |
| `environment.json` | Package versions, seed, input and source hashes, and wall times in seconds |

The reproduction ZIP includes `output/` with all seven files. `scoregame/results/` is the smaller checked subset used by the tests. To check the archived run without solving it again, use `python -m scoregame.study output --verify` and `python -m scoregame.screen output/screen.json --check`. The table verifier repeats the signal fits. The screening verifier recomputes rational inequalities from stored matrices without invoking the optimization routine. To reproduce screening alone without the price test, call `screen(c, use_equal=False)` from `scoregame.screen`. For ten homes the step count is then 405. The 241-step path uses the exact total benchmark, with 108 steps for the peak, 121 for the two-score design and six per intermediate rank. The 5,396-step full experiment computes all benchmarks to the same tolerance.

## Accuracy and limitations

* Each numerical call targets an upper-to-lower ratio at most `1 + 10⁻⁸` and has a 50,000-step cap. Partial tests may return `target`. A limit or loss of positive definiteness does not qualify as convergence. The theoretical iteration bound uses exact arithmetic. It is a conservative worst-case guarantee on the best saved bounds.
* `proof.py` reads binary64 data as exact rationals. It verifies positive pivots, rescales the primal matrix, normalizes prices, and inflates the dual denominator by an explicit row-sum error bound. The joint lower bound uses upper benchmark budgets. The joint upper bound uses lower benchmark budgets. Thus the two-stage ratio is bounded by `(1 + ε)²` under exact per-stage bounds.
* The software rejects final relative gaps above `10⁻⁷` or an independent reference error above `10⁻⁶`. The published checks are tighter. The largest final gap was below `2 × 10⁻⁸` and the largest relative box disagreement below `5 × 10⁻⁸`. The independent reference values are floating-point checks. All signal fits use the complete set of 3 or 105 distinct label pairs.
* The gain box, arbitrary real rows and uncertain scoring rule define a mathematical game. A single common gain per label admits a unit-energy pair design with no score conflict. The data supply illustrative prices only. No integer implementation, device feasibility, AC validation or statistical performance is attributed to these results. Exhaustive reference checks are intended for small instances.

## Inputs and optional Topo check

The two feeder cases use two homes per lateral, one reporting lateral and the first home on each other lateral. Forecast noon demand `a_i` in kW gives the dimensionless price `(max_j a_j / a_i)²`. The history contains 192 hours generated with seed 21. The synthetic four-player example is a separate counterexample. The input prices are fixed before optimization.

The full Topo checkout records simulator revision `65a72617c7cb2cd28b4e9846888ee585bdc62353` in `source_lock.json`. Running `python prepare.py` and then `python -m scoregame.study rerun_topo --topo` in `comp9602_probe/` checks the simulated demands and prices against `cutprobe.range_study.feeders`. This additional path needs the historical Git objects and Topo environment. The compact archive uses the identical frozen numbers and includes the input hashes. No simulator or commercial solver is needed for its ordinary commands.

## Compile and audit the PDFs

The LaTeX ZIP contains `report/` and `notes/`. The English source uses IEEEtran conference mode at 10 pt and BibTeX. The Chinese source uses XeLaTeX, ctex and Fandol. Both were compiled with TeX Live 2026. To build from the numerical archive, extract the separate LaTeX ZIP into `rebuilt/`, then rerun the figure command above. The optional checker uses PyMuPDF 1.25.2.

```sh
latexmk -cd -pdf -interaction=nonstopmode -halt-on-error -latexoption=-no-shell-escape rebuilt/report/main.tex
latexmk -cd -xelatex -interaction=nonstopmode -halt-on-error -latexoption=-no-shell-escape rebuilt/notes/main.tex
python -m pip install PyMuPDF==1.25.2
python scoregame/audit/check_pdf.py --tex rebuilt --results rerun
```

The checker verifies the document structure, links, citation keys, 17 equation tags, fonts, text margins, figure placements and reported numbers. It is specific to this edition. Use `--compare OTHER` to compare every page with a second build under `OTHER/report` and `OTHER/notes` at 144 dpi. The course PDF is the English paper. The Chinese notes and source archives are supporting material.
