# How much reporting capacity should a feeder operator hold in reserve?

Start with the [five-page report](report/main.tex) or the
[Chinese derivation](notes/main.tex). The English report is the course
deliverable. The Chinese guide walks through the six homes, derives the
one-dimensional algorithm and explains on page 8 why the earlier 13/12
and 29/17 do not transfer. The local LaTeX archive includes the figures
and all numerical fields. [Protocol](PROTOCOL.md), [checks](CHECKS.md)
and [sources and lecture pages](READING.md) document the study.

## A short route through the code

The gateway chooses ordinary record volumes and buys protected capacity
before discovering which records are missing. Minimize cost subject to
95% success on the *entire* vector of memberships for every admissible
line and loss pattern. Without a sampling limit, allocating recovery
rights separately before delivery has no cost advantage. With limited
sampling time, sharing those rights can determine feasibility.

* [model.py](model.py) contains the complete optimization algorithm.
  In `matched_point` compute the quota, residual and price from one
  risk contribution. In `bisect` keep the half interval where the
  price can equal the recovery tariff or where a cap binds. The
  independent `planes` routine handles unequal meters.
* [proof.py](proof.py) checks the cost bounds and integer plans with
  rational arithmetic. [feeder.py](feeder.py) refits nuisance lines at
  the minimum added resistance, checks the physical menu and replays
  the integer plan on AC data. [reference.py](reference.py) handles
  an uncertain reference and the blind pair if the pulse misses the line.
* [sampling.py](sampling.py) uses the same scalar solver to check
  sampling limits. For equal precision, spreading the recovery allowance
  equally across the ten targets in advance leaves just one tenth as
  much available for a concentrated loss as sharing it.
* [study.py](study.py) records 12 settings, two six-home histories and
  two 36-home histories. The older binary and threshold controls retain
  separate inputs and objectives. [paper.py](paper.py) generates the
  figures and tables. [check_pdf.py](check_pdf.py) verifies both PDFs.

From `comp9602_probe`, the equal-meter calculation needs only NumPy
and SciPy. Volumes are counts of disjoint paired meter contrasts.

```python
from reserve.model import Problem, bisect

p = Problem(noise=(1.,)*10, loss=4000, cap=2000, price=4)
a = bisect(p)
print(a["plan"], p.cost @ a["plan"], len(a["trace"]))
# The first 10 entries are ordinary quotas. The last is the reserve.
# Each quota is about 5598.09, the reserve 1678.85, cost 62696.25, 23 steps.
```

A whole-record plan sends 5,598 from nine streams and 5,599 from
one, with 1,679 credits. Its cost is 62,697. A fixed assignment costs
65,400 at the same price. These are reporting units. The expense of
48 one-hour pulses is 172.8 CNY in both plans. The least-cost shared
plan needs at most 1,167 fresh time pairs per trial. With all 2,000
credits available, the minimum rate is 1,142 pairs with pooling and
1,334 with fixed assignments. A recovery retransmits a cached sample.

## Reproduction

Use a new output path for each fresh run. Run these PowerShell commands
in `comp9602_probe` with Python 3.10.20. The tests include the earlier
course programs. On the local reproduction ZIP the 19 pinned input
files are already in `vendor`. A Git checkout fetches them from its
object database at revision `65a72617c7cb2cd28b4e9846888ee585bdc62353`.
With only the pinned research source use
`python -B prepare.py --study PATH_TO_PINNED_topology_study`.
Topo imports gurobipy. These checks require no Gurobi optimization.

```powershell
python -m pip install -r requirements.txt
python -m pip install PyMuPDF==1.25.2
$env:PYTHONUTF8='1'
$env:OPENBLAS_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
python -B prepare.py
python -B -m pytest -q -p no:cacheprovider
python -B -m joint.course ../new-base
python -B -m joint.course ../new-base --check
python -B -m joint.policy ../new-base/policy.json
python -B -m reserve.study ../new-study --baseline ../new-base
python -B -m reserve.study ../new-study --baseline ../new-base --check
python -B -m reserve.paper ../new-study
```

To compare with the local archive append `--compare ../baseline` to
the fresh `joint.course` run and `--compare ../evidence` to the
fresh `reserve.study` run. Timings are excluded. On the recorded
numerical stack, the expected results are 129 passing tests, a maximum
relative cost gap below 2e-8 and matching records. Different BLAS or
LP libraries may change last digits or choices among near-optima.
For in-place verification of the archive instead of a fresh solve use

```powershell
python -B -m joint.course ../baseline --check
python -B -m reserve.study ../evidence --baseline ../baseline --check
python -B -m reserve.paper ../evidence
```

## Document builds

Use TeX Live with IEEEtran, BibTeX, pdfLaTeX, XeLaTeX, ctex and Fandol.
The recorded build used TeX Live 2026. The Git version uses a neutral
author unless `reserve/report/author.tex` defines `\studentname`. The
private source ZIP includes the author. Inside the LaTeX-only archive
build from `report` and `notes` directly, omitting `reserve/`.

```powershell
Push-Location reserve/report
latexmk -pdf -interaction=nonstopmode -halt-on-error -file-line-error main.tex
Pop-Location
Push-Location reserve/notes
latexmk -xelatex -interaction=nonstopmode -halt-on-error -file-line-error main.tex
Pop-Location
python -B -m reserve.check_pdf reserve/report --render ../pages-en
python -B -m reserve.check_pdf reserve/notes --render ../pages-zh
```

The verifier uses PyMuPDF. Append `--compare PATH_TO_PDF` to check
every page at 144 dpi. A timestamp change can change PDF bytes even
when the rendered pages match.
