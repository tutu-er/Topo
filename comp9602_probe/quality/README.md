# How much energy can meter quality flags save?

The operator chooses a matrix of demand changes before learning which meters have lost precision. A flag reports each meter's variance cap after the last trial. The goal is the least sum of squared amplitudes that keeps the worst false-alarm probability and the worst miss probability at or below 10% on two candidate feeders. One local fit on each feeder has to explain every trial.

The key decision is **when to combine the readings**. If we reduce all readings to one fixed linear score, the flags can still change its threshold or even its entire decision function. The analysis optimizes over that class, including the input matrix. If we retain the readings, the flags can instead change their relative weights. Both controllers see exactly the same flags.

| Energy divided by $\sigma^2$ | Six homes | Ten homes |
|---|---:|---:|
| Optimal test without flags | 95.3286 | 27.4164 |
| One fixed linear score with unrestricted late recalibration | 95.3286 | 27.4164 |
| Same normalized probes, adjust the reading weights | 52.9521 | 15.0966 |
| Optimize probes and the adjustable decision rule together | 52.9519 | 14.9392 |
| Best single probe direction, adjustable decision rule | 160.0000 | 29.0909 |

Here at most half the inside meters have a threefold noise standard deviation cap. This is a stress setting. At the original probe proportions, adjustable weights reduce energy by 44.45% and 44.94% relative to the best fixed score. Reoptimizing the proportions saves another 0.00035% and 1.04% of the remaining energy. With a twofold cap the joint savings are 18.40% and 20.07%. At unit cap the value of the flags is zero.

The fixed-score result holds for any integer degradation budget. The optimum over all blind decisions uses a pair of complementary low-precision sets when the budget is half of the inside meters. The algorithm reports this blind optimum only where proved. It handles general integer budgets for the adjustable design and the fixed linear score.

## Where the optimization enters

1. A common mass shared by two distributions with admissible covariances gives a lower bound for every decision. A private uniform threshold has the same worst error. The resulting required distance is $4\sigma$ at 10% risk.
2. The choice of real probes becomes a semidefinite program in their Gram matrix. Any positive semidefinite trace-one matrix has a real factor with at most $k$ columns. The cost has no fixed charge per column.
3. Permutation averaging gives one correlation parameter. Each evaluation solves the adverse joint fit analytically using two precision levels. Bisection balances the gains on the sum and on its orthogonal complement. Two endpoint fits, averaged over permutations and mixed in the right proportions, bound every input from above. Rational arithmetic brackets the optimum.
4. With uncertainty about which meters are less precise, exact optimality forces full row rank. The number of precomputed linear scores needed before the flags arrive is a different question. In the binary examples it is two and six, respectively. One can simply retain the record and compute one score after receiving the flags.

| Question | English paper | 中文推导 |
|---|---|---|
| What is decided, when, and against what uncertainty? | I–III | 1–4 |
| Why is the semidefinite problem exact? | IV | 4–6 |
| Which two witnesses prove convergence and global optimality? | V | 7, 10, 17 |
| What if the flags are withheld? | VI | 8–9 |
| Why compare with a globally optimized single direction? | VI–VII | 11–13 |
| How much comes from changing the weights? | VI–VII | 14–15, 19 |
| What comes from the two histories and the AC check? | VII | 16–18 |
| How many linear scores preserve the optimum? | Supplement | 20 |

See the [reading and course map](READING.md), [numerical notes](results/README.md), [ten comparisons](results/summary.csv), [other degradation budgets](results/budgets.csv) and [iteration records](results/trace.csv). In the full checkout the source entry points are `quality/report/main.tex` and `quality/notes/main.tex`. Both are included in the separate LaTeX archive.

## Reproduce the study

Run from the directory **containing** `quality/` and `silent/`. This is `comp9602_probe/` in the checkout or the root of the unpacked code archive. Both include the small simulation records. The solver and the first three examples need only NumPy and the standard library. The full experiment was run with Python 3.10.20 and the versions in [requirements.txt](requirements.txt).

```sh
python -m pip install -r quality/requirements.txt
python -m quality 2 3 --flags 1 1/9
python -m quality 4 3 --flags 1/9 1/9 1 1
python -m quality 5 2 --bad 2
python -m pytest -p no:cacheprovider -q quality
python -m quality.study rerun
python -m quality.replay rerun/ac.csv
python -m quality.paper rerun --dest rebuilt
```

The two positional arguments are the number of **inside meters** and the standard deviation cap multiplier. They are separate from the total number of homes. The options `-n`, `--bad`, `--sigma`, `--alpha` and `--tol` set the number of reference meters, maximum degraded count, noise scale, conditional error limit and tolerance in unit squared distance. For an odd number of inside meters give `--bad` explicitly. Flags are **precisions**, so a threefold standard deviation gives `1/9`. Supplying flags only constructs the detector after the inputs have been fixed.

The study writes seven stable design and validation files and a machine-dependent `time.csv`. The replay adds `ac.csv`. The plotting command checks the numbers and builds seven vector figure PDFs and two files of table macros. It leaves the original TeX files unchanged when using `--dest rebuilt`. Last digits, reference solver statuses and runtimes can vary across installations. The authoritative bounds are in [designs.json](results/designs.json). A separate run with `python -m quality.study tighter --strict` tests sensitivity to changing the conic tolerance from $10^{-8}$ to $10^{-9}$. The rational stopping tolerance stays at $10^{-12}$.

## Rebuild and inspect the PDFs

The LaTeX archive is self-contained. From its own root use the following commands. The English paper needs the IEEEtran class, BibTeX and pdfLaTeX. The Chinese tutorial uses XeLaTeX, ctex and Fandol. TeX Live 2026 was used.

```sh
latexmk -cd -pdf -interaction=nonstopmode -halt-on-error -latexoption=-no-shell-escape report/main.tex
latexmk -cd -xelatex -interaction=nonstopmode -halt-on-error -latexoption=-no-shell-escape notes/main.tex
```

In the full checkout, `python -m quality.paper rerun` places the generated files next to the sources. Run the two commands above from inside `quality/`. The private author file is included in the local LaTeX archive only. Without it the source uses a generic author. Run the audit from the directory containing `quality/` using a Python environment with PyMuPDF 1.25.2.

```sh
python quality/audit/check_pdf.py --results rerun --json checked.json
```

For separate archives unpacked side by side as `code/` and `tex/`, run the audit from `code/` and add `--tex ../tex`. This checks the reported experiment, including the documented reference statuses. To compare every rendered page against another complete TeX build, add `--compare path/to/original`.

## Implementation and scope

| File | Role |
|---|---|
| [model.py](model.py) | Exact two-class fit, scalar bisection, global bounds, single-direction optimum |
| [policy.py](policy.py) | Symmetric input factor, adjustable and fixed decisions |
| [scores.py](scores.py) | Common score with identical flags, covariance lift and dimensions of score spaces |
| [evidence.py](evidence.py) | Full observation laws for the complementary-pattern lower bound |
| [comparisons.py](comparisons.py) | Restricted designs, including a reoptimized pair and a held input shape |
| [reference.py](reference.py) | Unrestricted SDPs and separate two-tree history refits |
| [point.py](point.py) | Point-fit benchmark and a feasible pair with indistinguishable responses |
| [study.py](study.py), [replay.py](replay.py), [paper.py](paper.py) | Deterministic experiment, nonlinear AC check and figures |
| [audit/check_pdf.py](audit/check_pdf.py) | Page, font, link, equation, bibliography, bound and table checks |

The input scale is 3 kW. Energy measures squared control amplitude. The disputed edge spans 4–16 mΩ. Each case has 192 simulated hours with seed 21. The active lateral order is A, B with reference C or A, B, C, E with reference D. Each lateral has two homes. The first supplies its meter and, on an inside lateral, the controlled demand. The mathematical guarantees assume truthful precision bounds, an unchanging quality pattern and fixed local gains across trials. The independent AC replay uses a fixed operating point and a different observation law. Its empirical error rates apply to those two simulations.

The full checkout can reproduce the history and AC input exports from the locked Topo revision with the original simulator dependencies. This optional step needs the pinned Git object and project files outside the portable archive.

```sh
python -B prepare.py
python -B -m silent.source regenerated
python -B -m quality.replay regenerated/ac_inputs.json --export
```

Compare the resulting `homes6.json` and `homes10.json` with [the bundled QR files](../silent/data/) and the AC export with [ac_inputs.json](ac_inputs.json). Line endings are normalized when hashing the histories.
