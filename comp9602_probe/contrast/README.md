# The cost of a missing probe

How much more must an operator spend on feeder identification to
tolerate the loss of any one record? For 12 laterals, at least 11
actuators, 48 available trials and the stated noise conditions, the
answer is **230.4 yuan**. The optimal prices are 158.4 and 388.8.
This comparison holds the two-meter service and sample count fixed.

- [English report](report/main.tex) and [references](report/references.bib).
- [中文模型速读](MODEL.md) and [中文推导](notes/main.tex). Pages 1–3
  set up the six homes, measurements and decision problem. Pages 4–6
  derive the cut, reduction and prices. Pages 7–9 check schedules and
  errors. Pages 10–11 explain the general construction and the two
  fractions from the earlier six-home problem.
- [Protocol](PROTOCOL.md), [verification notes](CHECKS.md) and
  [source and lecture guide](READING.md).

## Run the optimization in isolation

From `comp9602_probe` these three lines need only the standard library.

```python
from contrast.design import integer_bound, twelve, counts
print(integer_bound(12, 48, losses=0))  # p=44, t=0, cost=792/5
print(counts(twelve(48)))              # p=30, t=18, cost=1944/5
```

`integer_bound` evaluates a two-variable LP that gives a necessary
cost bound for whole trials. In `design.py`, `price` gives the simpler
LP before adding the one-hit cut. `lossless` and `twelve` construct
integer solutions on the respective ranges N >= 44 and N >= 39.
An infeasible LP rules out a schedule when the required history points
are present. A finite LP cost alone does not certify a discrete plan.

- [design.py](design.py) and [proof.py](proof.py) compute the bound,
  verify the two constructions, preserve a counterexample and solve
  small uncompressed LPs. A row `(i,j,k,l)` uses +3 kW at i and,
  when j is nonnegative, -3 kW at j. The two reporting laterals are
  k and l. Their orientation is drop at k minus drop at l.
- [risk.py](risk.py) checks the finite-sample requirement by counting
  neighbours and bounding normal tails. [cycle.py](cycle.py) gives a
  separate construction and decoder for d >= 4 when N >= binom(d,2).
  The decoder does not enumerate maps. The test harness does.
- [feeder.py](feeder.py) handles the common history gate, screens and
  AC replay. [study.py](study.py) stores the test instances, software
  digests, evidence and summary.
- [paper.py](paper.py) reads the saved study and cycle checks, then
  writes both sets of vector figures and numerical fields.
  [check_pdf.py](check_pdf.py) verifies both PDF builds.

## Reproduce the study

Start in `comp9602_probe`. Use a fresh directory for each run. The
local archive includes the 19 pinned Topo inputs in `vendor`. In a
full Git checkout, `prepare.py` reads the locked revision from Git.
If the pinned source is separately available, use
`python -B prepare.py --study PATH_TO_PINNED_topology_study`.
The source imports gurobipy. No Gurobi solver call is needed here.

Use Python 3.10.20 and the pinned numerical packages for maximum
reproducibility. The following are PowerShell commands. The certificate
checks import the existing Topo helpers. Prepare the locked inputs
before using those checks.

```powershell
python -m pip install -r requirements.txt
$env:PYTHONUTF8='1'
$env:OPENBLAS_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
python -B prepare.py
python -B -m pytest -p no:cacheprovider -q tests
python -B -m joint.course ../new-base
python -B -m joint.course ../new-base --check
python -B -m joint.policy ../new-base/policy.json
python -B -m contrast.study ../new-study --baseline ../new-base
python -B -m contrast.study ../new-study --baseline ../new-base --check
python -B -m contrast.cycle --out ../new-study/cycle.json
python -B -m contrast.paper ../new-study
```

For an exact comparison to the accompanying records on the same
numerical stack, append `--compare ../baseline` to the first
`joint.course` command, `--compare ../evidence` to `contrast.study`
and `--compare ../evidence/cycle.json` to `contrast.cycle`. The
history and study comparison excludes timing. Different solver and
BLAS builds may change low-order digits or simplex iteration counts.

To use the archived records directly, the following re-evaluates
the controls, reconstructs all saved history scores, reruns the
threshold-independent schedule and AC checks, and regenerates
the figures. An already populated evidence directory is read only.

```powershell
python -B prepare.py
python -B -m joint.course ../baseline --check
python -B -m contrast.study ../evidence --baseline ../baseline --check
python -B -m contrast.cycle --compare ../evidence/cycle.json
python -B -m contrast.paper ../evidence
```

## Build and verify the documents

Use TeX Live with IEEEtran, BibTeX, XeLaTeX and the Fandol fonts. The
separate LaTeX ZIP already contains the author line, numerical fields
and figures. Git defaults to a neutral author label. Keep a local
`contrast/report/author.tex` with `\newcommand{\studentname}{...}`
for a personalized build. The PDF checker can use a separate Python
environment with PyMuPDF 1.25.2.

```powershell
latexmk -cd -pdf -interaction=nonstopmode -halt-on-error contrast/report/main.tex
latexmk -cd -xelatex -interaction=nonstopmode -halt-on-error contrast/notes/main.tex
python -m pip install PyMuPDF==1.25.2
python -B -m contrast.check_pdf contrast/report --render ../pages-en
python -B -m contrast.check_pdf contrast/notes --render ../pages-zh
```

Both checks accept `--save PATH.json` and `--compare OTHER.pdf`.
The comparison hashes all rendered RGB pages at 144 dpi. For the
separate LaTeX ZIP, pass its `report` and `notes` directories directly.
