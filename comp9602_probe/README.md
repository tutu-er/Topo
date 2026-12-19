# Minimum-cost probing for nested shared lines

The [current COMP9602 project](compact/README.md) designs signed inputs before the status and resistance of multiple feeder lines are known. A contraction argument reduces the closest pair of candidate trees to one information inequality per line. A dual witness certifies which narrower resistance ranges preserve the design.

* [English report](compact/report/main.tex), [中文推导](compact/notes/main.tex) and [sources and course map](compact/READING.md)
* [Standalone code](compact/nested/README.md), [ten-home SDP](compact/nested/example.py), [NumPy solver](compact/nested/design.py), [plotting](compact/nested/figures.py) and [direct measurements](compact/nested/readout.py)
* [Nine inputs](compact/nested/results/summary.csv), [common allocation](compact/nested/results/shares.csv), [matched nominal comparison](compact/nested/results/nominal.csv), [rational checks](compact/nested/results/certified.csv) and [nonlinear replay](compact/nested/results/replay.csv)

Run `python compact/nested/design.py` for the quick example. With seven lines on 32 inside meters, committing to one budget split before learning whether coordinated trials are permitted costs at least 9.41% extra in one mode. The cost of that commitment is only 0.0067% for ten homes. Keeping the same actions and comparing against the best protected plan within 0.1% of nominal optimality gives a 5.70% saving. The earlier [single-line, unknown-noise project](https://github.com/tutu-er/Topo/tree/3df5df4c/comp9602_probe/compact) remains available at its own revision.

<details>
<summary>Earlier decision-risk formulation with history fits and AC replay</summary>

The [earlier decision-risk project](quality/README.md) chooses the probes before the operator knows which meters have lost precision. It measures the value of waiting for the flags before combining the readings. The best precomputed linear score can use any flag-dependent decision. Allowing the weights themselves to change saves 44.45% and 45.51% in the main six- and ten-home stress cases. At equal precision the saving is zero.

* [Five-page paper](quality/report/main.tex) and [中文推导](quality/notes/main.tex)
* [Model, scope and runnable commands](quality/README.md) and [full-text references](quality/READING.md)
* [Ten comparisons](quality/results/summary.csv), [bounds](quality/results/trace.csv), [paired AC errors](quality/results/ac.csv) and [numerical checks](quality/results/README.md)
* [Scalar solver](quality/model.py), [probe and decision rules](quality/policy.py), [fixed-score comparison](quality/scores.py) and [independent SDPs](quality/reference.py)

Run `python -m quality 2 3 --flags 1 1/9` from this directory for the six-home case. The second argument multiplies the standard deviation bound. The flags are lower bounds on precision.

</details>

<details>
<summary>Earlier course formulations, source preparation and the original Topo control</summary>

## Earlier design with uniform precision

The [uniform-precision project](silent/README.md) minimizes probing
energy for a worst-case bound on each conditional error. One local
gain fit must explain every trial. The probe and detector factor an
exact nuclear-norm problem. A scalar bisection constructs at most two
real probes. An optimized single trial costs at most 9/8 as much.
The six- and ten-home examples separate the effects of calibration,
trial count and the decision rule.

* [English paper](silent/report/main.tex) and [中文推导](silent/notes/main.tex)
* [Derivation and full-text references](silent/READING.md)
* [Reproduction commands](silent/README.md#reproduce-the-study), [eight settings](silent/results/summary.csv) and [numerical checks](silent/results/README.md)
* [Two-probe design](silent/design.py), [decision rule](silent/risk.py), [single trial](silent/single.py) and [rational bounds](silent/proof.py)

Run `python -m silent 30 30` for the six-home example or
`python -m silent 1.922 0.860 2.707 1.956` for the ten-home case
with 7.5% calibration. Add `--deterministic` for a fixed threshold.

## Previous version with an unknown cost rule

The [earlier score game](scoregame/README.md) designs signals before
learning how individual charges will be scored. It preserves the six-
and ten-home input prices. Each score uses its own attainable minimum
as the benchmark. At ten homes equal energies minimize the total, yet
the worst excess over all scores drops from 17.96% to 7.87% by changing
the design. The two-price guarantee is sharp in the limit over dimensions.

* [English paper](scoregame/report/main.tex) and [中文推导](scoregame/notes/main.tex)
* [Literature and lecture map](scoregame/READING.md)
* [Reproduction commands](scoregame/README.md#repeat-the-study), [inputs](scoregame/inputs.csv) and [certified values](scoregame/results/summary.csv)
* [Matrix algorithm](scoregame/design.py), [price and rank tests](scoregame/screen.py), [rational bounds](scoregame/proof.py) and [independent SDPs](scoregame/reference.py)

Run `python -m scoregame --case homes10` here with NumPy installed.
Use `python -m scoregame 1 1 5 6` for a case where both extreme ranks
alone miss the largest excess.

## Previous version with a known total-cost objective

The [earlier total-cost study](cutprobe/README.md) chooses priced signals to
distinguish hidden subsets despite uncertain member gains and a fitted
background. An exact reduction gives one matrix inequality per pair for
gain widths of at least one. The same program gives the optimal cost
already at width one half. The exact threshold is half an effective
resistance. Each iteration needs only one eigendecomposition. A price
test decides whether to use equal energies at any width.

* [English report](cutprobe/report/main.tex) and [中文推导](cutprobe/notes/main.tex)
* [Study settings](cutprobe/RANGE.md) and [full-text and course map](cutprobe/READING.md)
* [Solver](cutprobe/rangegame.py), [independent check](cutprobe/range_check.py) and [exact sorting test](cutprobe/equal_test.py)
* [Critical width](cutprobe/saturation.py) and [the two nearby full-label solutions](cutprobe/results/range_saturation.json)
* [Input prices](cutprobe/results/range_inputs.csv), [costs](cutprobe/results/range_wide.csv), [uncertainty widths](cutprobe/results/range_widths.csv) and [edge designs](cutprobe/results/range_pairs.csv)

The earlier [overlap budget](cutprobe/OVERLAP.md),
[device limits](cutprobe/DEVICE.md) and [transfer graph](cutprobe/PROTOCOL.md)
describe different constraints. The two-cone report at revision
`d4ec7848` treats a shared gain and one projection budget.

<details>
<summary>Earlier formulations and the original two-tree experiment</summary>

The [waveform and decision-threshold study](waveform/README.md)
uses different observations, risks and actions.

The [loss-tolerant schedules](contrast/README.md),
[recovery study](reserve/README.md), [measurement access](access/README.md),
[fixed menu and thresholds](joint/README.md) and [multi-tree allocation](multi/README.md)
have their own constraints and units. The binary control below keeps the
original actions and tariff to check the Topo integration. Each report uses its own scores.

## Binary baseline

The question is local. A and B may share an
extra upstream line. An operator can change active demand at A and C and
obtain one or more fast meter readings. How much separation can 48 paired
trials guarantee when both trees can refit the same hourly history?

## Start here

* [Paper](report/main.tex) and [references](report/references.bib). The
  local submission and LaTeX archives include the author, vector figures
  and generated table rows. The Git copy defaults to "Individual Project"
  and regenerates the figures and tables from [results](results).
* [Recorded protocol](PROTOCOL.md), [history experiment](HISTORY_STRESS.md),
  [linear control](HISTORY_CONTROL.md), [validation and earlier failures](CHECKS.md)
  and [sources read](READING.md).
* [Full configuration](config.json) and [input hashes](source_lock.json).
  All loads and histories are simulated. Each of the eight small histories
  uses 1,000 fresh meter-noise paths. Those 8,000 replays share four feeder
  seeds with and without the proposed segment.

Run the commands from this directory using Python 3.10.20. Commands are
shown one per line. Create a fresh environment, then install the pinned
packages for the experiments. PyMuPDF is optional and used only for
checking the finished document. The TeX toolchain is separate.

    python -m pip install -r requirements.txt
    python -m pip install PyMuPDF==1.25.2

### Rebuild the article without running an optimizer

For plots and tables use Matplotlib 3.10.8 with NumPy 2.2.6.
The LaTeX-only archive starts in the report directory, so run just
the latexmk command there. The build used TeX Live 2026 with pdfLaTeX, latexmk, BibTeX,
IEEEtran 1.8b and IEEEtran.bst. Compile in the folder containing main.tex.

    python -B paper.py
    cd report
    latexmk -pdf -interaction=nonstopmode -file-line-error -halt-on-error main.tex
    cd ..
    python -B check_pdf.py report --render runs/pages

The last command checks this edition's PDF structure, log, numbers,
citations and table rows. It renders five PNGs for inspection. Add
--compare followed by the path of the archived PDF to require equal
RGB images at 144 dpi on the same renderer. PDF byte hashes can change
with the time of compilation.

### Prepare the inputs and run a small example

The local reproducibility archive already contains all 19 locked inputs.
In a full Topo clone, prepare.py can read them from Git objects at
65a72617c7cb2cd28b4e9846888ee585bdc62353, reachable from the original
exp/node_miqp_20261128 history. An alternate source is
*python -B prepare.py --study PATH*, where PATH points to the corresponding
topology_study directory. CRLF is normalized before hashing. Only the
sixteen selected historical starting proposals, gains and open decisions
are extracted from probe_roots.jsonl. The experiment generates its own
load and noise data.

    python -B prepare.py
    python -B -m pytest -q
    python -B -m probe.run --suite pair --out runs/pair
    python -B verify.py runs/pair

Expect 17 tests in the original checkout (55 with the extension),
two scalar controls and six designs for
six-home seed 21 (two topologies and three layouts). The original Topo
modules import gurobipy. The commands above need the Python package and
do not start a licensed Gurobi model. The main cutting planes, conic
reference, voltage screening, integer mapping, AC replay and follow-ups
also run without a Gurobi solve. Only --legacy and independent.py require
a working licence with sufficient model size.

### Reproduce the full study

Use a new output directory for each attempt. For the full audit, the
following commands repeat the recorded run with new wall times. Without
a licence, omit both --legacy flags and the independent.py step. The
ordinary reference and verify.py remain available. The publication
export below expects both additional checks.

    python -B -m probe.audit --legacy --out runs/fresh/audit.json
    python -B -m probe.run --suite all --legacy --out runs/fresh/grid
    python -B verify.py runs/fresh/grid
    python -B stress.py --out runs/fresh/stress.json
    python -B stress.py --linear --out runs/fresh/control.json
    python -B independent.py runs/fresh/grid --stress runs/fresh/stress.json --control runs/fresh/control.json --out runs/fresh/independent.json
    python -B summarize.py runs/fresh --out runs/checked
    python -B box_check.py runs/fresh/grid --out runs/checked/box_check.json
    python -B paper.py --data runs/checked --report runs/regen

The last command exercises the published result checks and generates
only the figures and rows under runs/regen. It keeps the report and
its recorded timing table intact. To recheck the archived results
without a new optimization, run the following in a disposable extraction
of the reproducibility archive. Verification refreshes a timestamp in
verification.json. The remaining source data stay unchanged.

    python -B verify.py runs/final/grid
    python -B summarize.py runs/final --out runs/checked
    python -B box_check.py runs/final/grid --out runs/checked/box_check.json
    python -B paper.py --data runs/checked --report runs/regen

For the strict repeat check, add --compare runs/final/grid to the
verification of runs/fresh/grid. Similarly add --compare runs/final/stress.json
and --compare runs/final/control.json to the respective fresh stress runs.
These checks assume identical software and arithmetic. Different BLAS,
linear-program bases or solver versions can change witnesses, ties,
iteration counts and replay decisions. The absolute optimization
tolerance is 1e-6. Timings are never compared for equality.

## How to audit the results

| Question | Evidence |
|---|---|
| Which histories support two trees? | [gates.csv](results/gates.csv) records 54 cases with fit scores, caps, resource status and truth coverage. Fourteen tight caps exclude a tree. Two settings of one absent-line history lack C. |
| What is the plan? | [designs.csv](results/designs.csv) has one row per design, 260 primary and 16 follow-ups. Shares and counts use idle, A, C, transfer in that order. Fees are CNY for all 48 pairs. Score intervals are per pair. |
| How close is the solution? | [summary.json](results/summary.json) gives statuses, times, input hashes and interval checks. [traces.csv](results/traces.csv) supplies Fig. 2. The raw archive contains all 1,414 primary iterations. |
| Did the additional voltage test pass? | [box_check.json](results/box_check.json) checks full engineering ranges from raw noon readings. The tighter history-based test determined the published menu. |
| What changes with history? | [history_effect.csv](results/history_effect.csv) gives support limits in physical milliohms, the score of the equal split, and physical score minus cap. Positive excess flags missed coverage. |
| Where is the raw evidence? | In the local package, runs/final/grid contains the manifest, toy examples, histories, gate records, optimization traces with primal and dual witnesses, all detector scores, failure log and verification. The parent folder holds model, history and independent audits. |

For example, **small-21-6-4-broad-BC-3.6-60** means seed 21, simulated
6 milliohms, floor 4 milliohms, broad allowance, meters B and C, a 3.6
CNY average cap and 60 readings per window. Label 0 means the disputed
line is absent, 1 means the actual and proposed groups agree, and -1
means neither candidate is true. For -1 use the H0, H1 and abstention
counts. Correct and wrong counts are intentionally empty. A missing
device or incompatible set is a screening outcome, separate from a
detector abstention. Each replay uses the same noise stream for both
policies. The closest-pair detector is primary. The fitted detector is
exploratory.

## What is certified

The new solver starts with both feasible constrained fits. The cut LP
uses SciPy's HiGHS 1.8.0 dual simplex. Clarabel 0.11.1 separates each
allocation and CVXPY independently constructs the finite minimax model.
For every cut and lower bound, [certificates.py](probe/certificates.py)
checks the binary input matrices with integer arithmetic and treats
decimal prices exactly. A feasible pair bounds the inner minimum from
above. A tangent plus cone multipliers gives its lower bound. The best
such lower bound and repaired master dual upper bound enclose the
continuous optimum. A common response resolves zero-floor degeneracy.
See [solve.py](probe/solve.py) for the 150-iteration stopping rule,
[oracle.py](probe/oracle.py) for the conic settings and
[independent.py](independent.py) for the second formulation, including
Gurobi retries. Each master LP and conic solver call has a 30-second limit.

For the main six-home comparison, moving from B to BC raises the robust
worst score from 0.03897 to 0.15590 at 172.8 CNY. At the higher target
the required spend drops from 748.8 to 172.8 CNY, before paying for any
extra meter. With one reading per window every small-case primary
decision at the default budget is open. Five of eight positive N6
proposals miss the true group. The certificates cover the linear,
continuous, fixed-pair model. The integer plans are evaluated separately
and the AC results describe the specified operating states and noise
experiment.

The recorded runs used the experiment sources at d616517e. They retain
per-file hashes, configuration, seeds, solver versions and single-thread
wall times. [CHECKS.md](CHECKS.md) separates the development failures,
the corrected runs and the later verification steps. All article plots
are generated by [plots.py](plots.py). For the intermediate waveform model
see the [waveform study](waveform/README.md).

</details>

</details>
