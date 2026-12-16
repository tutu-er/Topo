# Design the experiment and the decision together

The [five-page paper](report/main.tex) and [Chinese companion](notes/main.tex)
answer the current course question. In 48 trials, choose perturbations, remote
meters and pairwise decision margins to minimize the number of independent
samples per meter per window sufficient for a correct declaration on every
retained tree with probability at least 95%. Count abstentions as failures.
The load histories and voltage measurements are simulated.

**What changes the decision?** At the balanced maximin design for the
three-lateral menu, a double-reading pulse is worth 13/12 of a transfer at
the margin. It takes the time of one transfer and the readings of two.
With both policies able to afford their plans, the preferred direction
reverses at 29/17 paired readings per trial. This follows from the two sums
of directional derivatives in Section V. Only the two scalar optimum
fractions depend on the desired risk. See [policy.py](policy.py) and
[the check against the eight-action problem](../tests/test_policy.py).

## Rebuild the course version

Work in the directory `comp9602_probe`, one level above this file.
The local reproducibility ZIP includes the pinned simulator, the six-home
and N6 source records, the short run in `evidence/` and both complete TeX
directories. The repository keeps source only for the current edition.
Use Python 3.10.20 in a fresh environment. PyMuPDF is only for PDF checks.

```text
python -m pip install -r requirements.txt
python -m pip install PyMuPDF==1.25.2
python -B prepare.py
python -B -m pytest -q -p no:cacheprovider
python -B -m joint.course ../fresh-course
python -B -m joint.course ../fresh-course --check
python -B -m joint.policy ../fresh-course/policy.json
python -B -m joint.paper ../fresh-course --notes joint/notes
```

Use a new output directory on the first course invocation. For the ZIP,
the second invocation also accepts `--compare evidence`. It checks the
calculation records apart from timing and host metadata, the summary,
the binary plans, its bounds, reference solves and decision counts.
Exact numerical comparisons target the pinned environment. Results on
other platforms can vary in the final digits or the selected LP basis.
The separate `--check` path reconstructs the reported certificates.

The input check verifies 19 hashes against [the lock](../source_lock.json).
A Git checkout needs Topo object `65a72617c7cb2cd28b4e9846888ee585bdc62353`
or `python -B prepare.py --study PATH_TO_PINNED_topology_study` on its first
run. The local ZIP needs neither. The original Topo modules import
gurobipy. The course solves use SciPy HiGHS, Clarabel and CVXPY.
No Gurobi optimization or external service is required.

## Compile and check

The LaTeX ZIP starts at `report/` and `notes/`. Compile inside each
directory. It includes all generated tables, vector PDFs and the local
author file. The repository build uses a generic author by default.
The builds use TeX Live 2026, latexmk, IEEEtran 1.8b, BibTeX, ctex and Fandol.

```text
cd joint/report
latexmk -pdf -interaction=nonstopmode -file-line-error -halt-on-error main.tex
cd ../notes
latexmk -xelatex -interaction=nonstopmode -file-line-error -halt-on-error main.tex
cd ../..
python -B -m joint.check_pdf joint/report --render ../english-pages
python -B -m joint.check_pdf joint/notes --render ../chinese-pages
```

For a fast rebuild from the reproducibility ZIP, use the TeX files
as delivered, or run `python -B -m joint.paper evidence --notes joint/notes`
before compiling. The PDF checker accepts `--compare PATH_TO_PDF` for
page-by-page RGB equality at 144 dpi on the same renderer. Creation times
can change PDF hashes. The SHA-256 manifest describes the untouched ZIP
contents before any rebuild.

## Where the numbers come from

| Report item | Program and saved data |
|---|---|
| Historical sets, equipment and voltages | [feeders](../multi/feeders.py), `calculations.json.gz → data[].history` |
| Path scores and symmetry | [panel](panel.py) checks each compressed coefficient against [the path model](../multi/algebra.py) |
| Table I and Fig. 3 | [course](course.py), `summary.json → rows` and `calculations.json.gz → data[].runs[].methods` |
| Fig. 2 and prices | [policy](policy.py), `policy.json → faces, columns, points` |
| Rounding and the sharper argument on companion p. 9 | [example](example.py), `summary.json → example` |
| Binary controls, references, AC paths | [original solver](../probe/solve.py), [replay](../probe/replay.py) and `pair/` |
| All printed tables and plots | [paper](paper.py) and [PDF checks](check_pdf.py) |

The [calculation record](CHECKS.md) describes the inputs, model scope,
commands, tolerance conventions, negative cases and reference warnings.
The [reading record](READING.md) identifies the passages used and course
connections. In the local ZIP, `validation/version.json` identifies the
Git revision of the complete source snapshot.

## Scope of this edition

The small run covers both resource regimes and two different feeder sizes.
The [earlier protocol](PROTOCOL.md) and [full-list follow-up](FINITE.md)
describe the broader development study that preceded the classroom
reduction. The short run fixes the first flat history in each family
and two contrasting resource limits. These histories have been used
before. They are worked examples. The paper uses no large-study averages.
The broader study can be run with
`python -B -m joint.reproduce run NEW_FOLDER`. Its raw outputs are kept
separately. Rebuilding the paper does not invoke it.
