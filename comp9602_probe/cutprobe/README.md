# Robust subset identification with limited overlap

The [English report](report/main.tex) and [Chinese derivation](notes/main.tex)
ask how to choose real signals so that even the closest two fitted subset
sums remain distinguishable. See [the reading guide](READING.md) for the
literature, lecture pages and equation map, and [the study record](OVERLAP.md)
for the settings and comparison changes.

## Which optimization problem is solved?

Let $U=[u,W]$ have $m=n+1$ columns, $v=W\mathbf1$ and $h=u+v$. Before
observing a signal choose the columns subject to $\|U\|_F^2\le1$ and
$\|\operatorname{proj}_{\mathrm{range}(W)}u\|^2\le q$. Maximize the least
squared norm of $U(r\mathbf1_S-r'\mathbf1_T)-bh$ over distinct proper
subsets (including empty), gains in $[1,4]$ and one real background shift.
The shift and each gain are common to all coordinates in a comparison.

The vector game and the three blocks in [overlap.py](overlap.py) are
equivalent. Rotate the first axis along the private component of $u$ and
the second along its projection. For a zero component use any admissible
orthogonal completion. In reverse, all other columns vanish in the first
coordinate, so the shared amplitude bounds the projection norm. This
argument uses Euclidean errors. Calendar-specific amplitudes need to be
checked in the actual coordinates.

A useful independent check is to put $G=U^\top U$. Replacing $G_{11}$
by $q$ must give a positive semidefinite matrix. Indeed, for all $a$,
$q-2u^\top Wa+a^\top W^\top Wa\ge0$ is exactly the projection cap,
also for dependent columns. This is one way to see the underlying convex
geometry. The solver needs only two second-order cones, independent of $m$.

| Step | Evidence |
| --- | --- |
| Bound arbitrary designs | Weighted singleton comparisons, English (3)–(5). The auxiliary $x$ need not be the original first-column energy. Chinese p. 4 gives a counterexample. |
| Recover a design | [frame](overlap.py) implements (6) with orthogonal rows or repeated late pairs. The complete graph in (7) protects every distinct pair. |
| Solve | [solve](overlap.py) compares a monotone scalar function to $q$ with rational signs. It stops at a scaled gap of at most $10^{-10}$. Endpoints use formulas. |
| Audit | [certify, cones and exact_game](overlap_check.py) check the interval, the conic reference, the Gram matrix and all label pairs for small designs. |
| Compare evenly split energies | [equal_energy](overlap.py) implements the crossing of the two bounds in English (14). [Tests](../tests/test_cutprobe_overlap.py) check both this case and independent matrix upper bounds. |
| Check fixed windows | [overlap_cases.py](overlap_cases.py) checks peaks, all commands, exact projected distances, bounded least squares and paired AC simulations. [feeder.py](feeder.py) checks the historical witnesses and operating envelope. |

## Quantitative results

| Homes | Controls | Overlap cap | No private round | Best balanced joint round | Simple split | Best equal columns | Optimum |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 2 | 0.246762 | 0.24676 | 0.37330 | 0.42662 | Full equal budget infeasible | 0.427744 |
| 10 | 4 | 0.196719 | 0.19672 | 0.23806 | 0.23588 | 0.246208 | 0.246220 |

Entries are squared worst distances. In six homes A's two available slots
cannot supply half of the total energy. In ten homes almost the entire
gain over the simple split is attainable with equal column energies.
Allowing unequal energies adds 0.0048% relative to the best equal plan.
The two plans make 7,265 and 7,266 errors on the same 30,000 trials.
At half noise the counts become 150 and 149. The minimum separation
criterion does not optimize mean error.

A cap on the total energy A can spend when others are available always
gives the upper bound. It gives the exact optimum if a matching signal
matrix fits. Without a private opportunity, A's entire energy is capped
at $q$. The best all-balanced realization attains $\min(q,1/m)$ when
it fits. Splitting rows at equal total energy preserves the Gram matrix,
but a new window can change the total available $q$. All ten plans pass
the actual peak and operating checks in the two illustrative calendars.

* [Scalar intervals and conic solves](results/overlap_game.csv) cover six
  sizes and ten budgets each plus two calendar settings. The largest
  scaled gap is below 9.38e-11. All 62 solver values agree with the
  scalar method within 6.2e-11. The 44 interior solves take 28–34 steps.
* [Plan comparisons](results/overlap_examples.csv) include the supporting
  upper bound and independent box fit. [Commands](results/overlap_commands.csv)
  use the original home order and kW for the first sign of each trial.
  The second sign reverses every entry. Peaks come from eight simulated
  noon forecasts at 100% and 60%. The access windows are scenario inputs.
* [Trial counts](results/overlap_errors.csv) include both relative noise
  levels, right, wrong and undecided cases. Seed 21 fixes each history.
  The draws use (20261217, 31, m, mask), paired across plans and scaled
  between noise levels. Per label there are 2,000 repeats and 1,800
  readings per meter per sign. The reported AC rates condition on the
  same forecast, prescribed gains and line truth.

## Reproduce the report

Start in `comp9602_probe` with Python 3.10.20. The reproduction ZIP
supplies `../overlap` and all 19 pinned Topo inputs. In the Git checkout
`prepare.py` can recover those inputs from the locked Topo revision.
Use a fresh output directory. In the ZIP run

    python -m pip install -r requirements.txt networkx==3.4.2
    python -B prepare.py
    python -B -m pytest -p no:cacheprovider -q tests/test_cutprobe.py tests/test_cutprobe_feeder.py tests/test_cutprobe_devices.py tests/test_cutprobe_overlap.py cutprobe/test_review.py
    python -B -m cutprobe.overlap_study ../overlap --check
    python -B -m cutprobe.overlap_study ../recheck --compare ../overlap
    python -B -m cutprobe.overlap_study ../recheck --check
    python -B -m cutprobe.overlap_paper ../recheck

In a checkout without the supplied archive replace the two lines that
mention `../overlap` by `python -B -m cutprobe.overlap_study ../recheck`.
The exact comparison checks parsed records and omits elapsed time. If
solver choices vary on a different platform, omit `--compare` and keep the
independent `--check`. The saved `environment.json` pins source hashes,
packages and inputs. The archived run took 2.41 seconds on the original
host for generation and writing through the six CSV files, excluding
imports, tests, subsequent checks, plotting and TeX. See `timings.json`
for the wall times of each scalar solve and reference solve.

`overlap.json.gz` holds witnesses, linear envelopes, exact fractions,
plans and simulated outcomes. The six CSV files cover 62 solves, 1,407
bisection steps, 10 plans, 72 command rows, 204 per-label count rows
and 20 aggregate count rows. [overlap_study.py](overlap_study.py) checks
each supplied CSV against this record and re-evaluates the design
certificates. The delivery also verifies full repeatability on extraction.

## Build and check the two documents

Run the commands below after generating the figures, or use the separate
LaTeX ZIP that already contains them. The English project uses IEEEtran and
BibTeX, the Chinese project uses XeLaTeX, ctex and Fandol. The optional
local `report/author.tex` supplies the byline. Regenerated Chinese figures
use DengXian, Noto Sans CJK SC, Source Han Sans CN or SimHei if installed,
with English fallback.

    latexmk -cd -pdf -interaction=nonstopmode -halt-on-error -latexoption=-no-shell-escape cutprobe/report/main.tex
    latexmk -cd -xelatex -interaction=nonstopmode -halt-on-error -latexoption=-no-shell-escape cutprobe/notes/main.tex
    python -m pip install PyMuPDF==1.25.2
    python -B -m cutprobe.check_pdf cutprobe/report --render ../qa/en --save ../qa/en.json
    python -B -m cutprobe.check_pdf cutprobe/notes --render ../qa/zh --save ../qa/zh.json

The [PDF check](check_pdf.py) targets the supplied layout and font setup.
It checks build logs, fonts, links, margins, bookmarks, 14 English equation
numbers, seven Chinese tags, 11 references, figure commands and all ten
table rows against the CSV values, then renders every page at 144 dpi.

## Earlier controls

The earlier [fixed-slot study](DEVICE.md) and [separate transfer study](PROTOCOL.md)
are retained for provenance. They use different feasible sets. The current
documents use `overlap_paper`. The historical `paper` command generates
other figures and tables.

The [original two-map control](../PROTOCOL.md) uses a separate action menu
and prices. Its archived `baseline` contains two histories, six designs,
38 exchange iterations and 24,000 scored paths. For an independent repeat
use a fresh directory and run

    python -B -m probe.run --suite pair --out ../newpair
    python -B verify.py ../newpair
