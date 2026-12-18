# Minimum-energy probing for shared-line detection

An extra line carries the sum of the inside households' changes. A same-sign experiment maximizes that signal when the local resistances are known. With uncertain local responses, an opponent can sometimes fit away the entire signal. A second, zero-sum trial can reveal the same local responses without exciting the disputed line.

**Goal.** Choose a real input matrix and a decision rule. Minimize the sum of squared amplitudes needed to keep both the worst false-alarm probability and the worst miss probability at or below 10%. The candidates can each refit their parameters, but each fit must explain every trial. Noise has zero mean and covariance at most $\sigma^2 I$ in the positive semidefinite order. This bounds every normalized contrast, including those combining trials.

* With a private independent threshold draw the necessary separation is $4\sigma$. With a deterministic decision it is $6\sigma$. The same directions work, with different amplitudes. Under standard Gaussian noise at boundary means $\pm2$ the randomized rule makes more errors, 5.24% against 2.28%.
* The matrix $Z=VU^{\mathsf T}$ combines the detector and the probes. Its nuclear norm is exactly the least signal amplitude. In the dual bound a single clipping level determines the adverse diagonal. Bisection and one singular value decomposition per step recover a design with at most two columns. No trial schedule is supplied to the solver.
* For all $k\ge2$ inside meters, $n\ge1$ references and finite nonnegative calibration widths, the best single trial costs at most $9/8$ of the unrestricted optimum. This compares optimized inputs. A poorly chosen single input can have no finite guarantee at all.

## What to read

The English report gives the complete problem, derivations and comparison in five pages. Its entry point in the source distribution is `report/main.tex`. The Chinese tutorial starts at `notes/main.tex`.

| Question | Report | 中文推导 |
| --- | --- | --- |
| How can two individually inconclusive signals work together? | I, VI-A | 1, 9 |
| How do moments set the target distance and threshold? | III | 2–4 |
| Why is the norm program exact? | IV | 5–6 |
| How do the endpoints give two trials and global bounds? | V | 6–8 |
| What does a second trial actually buy? | VI, VII-B | 9–15 |
| Where do the data and assumptions matter? | VII, VIII | 16–18 |

See the [reading and lecture map](READING.md), [numerical notes](results/README.md), [eight comparisons](results/summary.csv) and [running bounds](results/trace.csv).

## Reproduce the study

Run commands in the directory **containing** `silent/`. This is `comp9602_probe/` in the checkout or the unpacked code archive's top directory. The portable package uses the two embedded simulation inputs and needs no connection to Topo.

Python 3.10 was used for the experiment. Install the pinned packages in a suitable environment. The solver and the first three examples only need NumPy and the standard library.

```sh
python -m pip install -r silent/requirements.txt
python -m silent 30 30
python -m silent 30 30 --deterministic
python -m silent 1.922 0.860 2.707 1.956
python -m pytest -p no:cacheprovider -q silent
python -m silent.study rerun
python -m silent.paper rerun --dest rebuilt
```

The positional arguments are differences of the gain bounds, in units of the minimum line resistance. `-n` sets the number of reference meters. `--alpha` changes the conditional error target and `--sigma` the noise scale. A plain call reports the energy in units of $\sigma^2$, the input matrix, the score weights, the centering threshold and the width of the uniform threshold draw. The estimated gaps from `solve` are floating-point diagnostics. `proof.enclose` recomputes outward bounds from the actual witnesses. Use full precision when evaluating a plan.

| Input | Equal | Fixed pair | Best one | Optimum | Bisections |
| --- | ---: | ---: | ---: | ---: | ---: |
| 6 homes, history alone | ∞ | 29.86 | 32.00 | 29.86 | 0 |
| 10 homes, history alone | ∞ | 10.47 | 10.67 | 10.47 | 0 |
| 10 homes, 7.5% calibration | 12.38 | 10.30 | 9.91 | 9.77 | 35 |

The 7.5% row saves 21.03% against equal amplitudes, 5.12% against the fixed pair and 1.39% against the best single trial. The last comparison isolates the value of the additional trial. With a nonnegative fixed charge per trial, compare the one- and two-trial total costs. The break-even charge in this row is about $0.138\,\sigma^2$.

The study writes six deterministic result files and a separate machine-dependent `time.csv`. The software versions and normalized input hashes are in [environment.json](results/environment.json). On a different platform, repeated singular spaces, solver iterations and last digits may differ. Compare the intervals, recovered score gaps and energies rather than individual singular vectors. The primary conic tolerance is `1e-8`. For the stricter diagnostic run, use `python -m silent.study rerun-tight --strict` in a separate directory. Two reduced-accuracy flags at `1e-9` are documented in the numerical notes. The plotting script checks the primary run before writing its figure PDFs and table macros.

## Implementation map

| Module | Responsibility |
| --- | --- |
| [design.py](design.py) | Level, top singular pair, planar construction, unit probes and detector |
| [risk.py](risk.py) | Minimax risk, gap requirement, scaling and a decision rule |
| [proof.py](proof.py) | Exact rational correction of the floating factors and a positive-definiteness test on the adverse bound |
| [single.py](single.py) | A separate best-single-trial check for the eight rows. It stops if no matching one-trial certificate is available |
| [reference.py](reference.py) | Independent nuclear program, two full history programs and raw least-squares refits |
| [history.py](history.py) | Paths, 40 corners, zero line and the optional known-source-voltage check |
| [decision_check.py](decision_check.py) | Full-dimensional adverse distributions, grid probability linear programs and Gaussian integrals |
| [study.py](study.py) and [paper.py](paper.py) | Replay every step, publish results, generate the tables and figures |
| [test_rounding.py](test_rounding.py) | Check the proof of the uniform single-trial bound at unequal caps and exact ties |
| [audit/check_pdf.py](audit/check_pdf.py) | Inspect compiled pages, labels, evidence and optional render equivalence |

## Rebuild the two PDFs

In the repository run `python -m silent.paper rerun` to place the generated inputs next to the TeX sources. The private author file is omitted from Git. A neutral author is used when it is absent. The separate LaTeX archive already contains the author file, data macros and vector figures.

```sh
latexmk -cd -pdf -interaction=nonstopmode -halt-on-error -latexoption=-no-shell-escape silent/report/main.tex
latexmk -cd -xelatex -interaction=nonstopmode -halt-on-error -latexoption=-no-shell-escape silent/notes/main.tex
python -m pip install PyMuPDF==1.25.2
python -B silent/audit/check_pdf.py --tex silent --results rerun --json verified.json
```

For a standalone build unpack the LaTeX archive inside a directory called `tex` next to `silent` and use `tex/report/main.tex`, `tex/notes/main.tex` and `--tex tex` instead. The `rebuilt` directory contains only the regenerated figures and macros, so an independent comparison can keep the shipped TeX tree unchanged. The audit expects the original page structure and the actual reference status of the main run. It was run with TeX Live 2026, BibTeX, IEEEtran, XeLaTeX, ctex and Fandol fonts. PyMuPDF can run in a separate Python environment.

## Scope and data provenance

The two 192-hour simulations use seed 21. Each lateral has two homes, one of which supplies a reading. The six-home order is A, B, C. The ten-home order is A, B, C, E, D. The last is the reference in each case. The additional 2.5%, 5% and 7.5% calibration boxes are assumptions about local sums. Each normalized difference cap is rounded to three decimals before the optimization. The rational checks treat the binary values stored by Python as exact inputs. The shared edge has resistance 4–16 mΩ. A zero minimum makes the two fitted responses coincide. The power unit is 3 kW and the energy is squared input magnitude, not metered electricity.

To regenerate the small QR data from the original simulator, use the full checkout with its historical dependencies, including the parent `prepare.py` file and access to the pinned Git object. Only this optional export needs them.

```sh
python -B prepare.py
python -B -m silent.source regenerated
```

The two JSON files can then be compared with [data/](data/). The new guarantees cover linear responses, a positive line floor, fixed gains across trials and arbitrary signed real inputs. The trial count, bound and exact rotation need rechecking under hardware limits, gain drift or other covariance sets. The report contains no new nonlinear AC replay or field validation.
