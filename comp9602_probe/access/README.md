# What does one more meter reading buy?

The current COMP9602 paper is [report/main.tex](report/main.tex).
The [Chinese walkthrough](notes/main.tex) uses the three-lateral example
to explain the calculation before changing the available actuators and
the meters that may report. The paper fits five IEEE conference pages.
Only the English report is intended for course submission.

## Model and main findings

Choose the fractions of 48 trial types, remote meters read on each
trial, and margins for each pair of candidate topologies. Minimize
the common number of independent samples per meter per window that
suffices for a 95% declaration probability on every retained tree.
A missing declaration counts as a failure. A simultaneous guarantee
requires the linear Gaussian model and the true tree and impedances
to survive historical screening. These are synthetic examples.

* [The solver](lp.py) builds one LP per round. For a trial mix with
  positive distances, a single normalization of the Gaussian tails
  constructs a feasible upper bound. The solver needs neither a
  nonlinear optimizer for the thresholds nor second derivatives.
  [The checker](bounds.py) independently adds the supporting inequalities
  with nonnegative weights to obtain a lower bound.
* A fixed mix benefits from threshold adjustment precisely when the
  midpoint risk sums differ at the minimum midpoint precision. In the
  six-home case at 8 CNY and one read per trial, changing the mix as
  well saves 1.21% relative to retuning the optimum midpoint mix.
  The marginal ratio 13/12 and the crossing 29/17 depend on the menu.
  Giving the third lateral actuation removes this crossing.
* [The visibility check](problem.py) finds candidates that agree on
  every available action after a common trunk adjustment. The N6
  14-tree list can be separated. With arbitrary memberships, 26 extra
  groups made up entirely of passive laterals can look like the flat
  feeder. More samples alone cannot help.
* [The access examples](examples.py) show why reporting rights matter.
  [The pairing checks](pairing.py) compare two additions with an
  addition and a deletion. A shared source meter makes the signs
  important. With three additions and only three restricted readings,
  rounding the continuous sample count gives 2084. A lower bound
  for whole trials and a feasible schedule both give 2109.

See the [calculation record](CHECKS.md) for assumptions, references,
limits and data keys. The original two-tree problem, independent
minimax check and AC replay are retained as controls. See
[scope](SCOPE.md) and the [pairing extension](PAIRING.md).

## Rebuild from the repository or the local package

Work in `comp9602_probe`. Use Python 3.10.20. The measured versions are
in [requirements.txt](../requirements.txt) and the packaged
`../evidence/environment.json`. On Windows with PowerShell:

```powershell
python -m pip install -r requirements.txt
python -m pip install PyMuPDF==1.25.2
$env:OPENBLAS_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
$env:PYTHONUTF8='1'
python -B prepare.py
python -B -m pytest -q -p no:cacheprovider
python -B -m joint.course ../fresh-baseline
python -B -m joint.course ../fresh-baseline --check
python -B -m joint.policy ../fresh-baseline/policy.json
python -B -m access.study ../fresh --baseline ../fresh-baseline
python -B -m access.study ../fresh --baseline ../fresh-baseline --check
python -B -m access.pairing ../fresh
python -B -m access.pairing ../fresh --check
python -B -m access.paper ../fresh --baseline ../fresh-baseline
```

Choose previously unused output paths. The tests include the earlier
programs. There are 112 in this snapshot. A full checkout needs the
pinned Topo object `65a72617c7cb2cd28b4e9846888ee585bdc62353` or
`python -B prepare.py --study PATH_TO_PINNED_topology_study` on the
first run. The local ZIP already contains all 19 [locked files](../source_lock.json).
The Topo imports use gurobipy. No Gurobi optimization is required
by this course study. SciPy linprog uses its own HiGHS library.

The local ZIP also contains `../baseline` and `../evidence`. To verify
those records in place, use the following commands after preparation.

```powershell
python -B -m joint.course ../baseline --check
python -B -m access.study ../evidence --baseline ../baseline --check
python -B -m access.pairing ../evidence --check
```

For the fresh run, append `--compare ../baseline` to the first
`joint.course` invocation and `--compare ../evidence` to the first
`access.study` and `access.pairing` invocations. The comparisons
ignore elapsed times. The binary control compares designs, outcomes
and bounds at numerical tolerance. Exact scientific field equality
assumes the pinned numerical stack. Other machines may choose a different
LP basis or return slightly different digits. Inspect certified bounds
when comparing across platforms.

## Build documents

The source-only ZIP starts at `report` and `notes`, with generated
figures, tables and a local `author.tex` already included. In that ZIP,
skip the prefix `access/`. The Git checkout uses a neutral author field
unless `access/report/author.tex` defines `\studentname`. Install a TeX
distribution with IEEEtran, BibTeX, XeLaTeX, ctex and Fandol fonts.
The checked build used TeX Live 2026.

```powershell
Push-Location access/report
latexmk -pdf -interaction=nonstopmode -halt-on-error -file-line-error main.tex
Pop-Location
Push-Location access/notes
latexmk -xelatex -interaction=nonstopmode -halt-on-error -file-line-error main.tex
Pop-Location
python -B -m access.check_pdf access/report --render ../pages-en
python -B -m access.check_pdf access/notes --render ../pages-zh
```

The last two commands use the Python source in the repository or
reproducibility ZIP. Append `--compare PATH_TO_REFERENCE_PDF` to
compare each rendered page at 144 dpi. Rebuilding a PDF can change
its metadata while preserving every page image.
