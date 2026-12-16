# Joint probe and meter allocation for feeder identification

Use [the five-page English report](report/main.tex) for COMP9602. The
[Chinese companion](notes/main.tex) develops the proofs and worked
examples. The local reproducibility archive includes the two compiled
PDFs as multi/report/main.pdf and multi/notes/main.pdf, and a standalone
Chinese demonstration as explorer.html at the package root.

The operator schedules a load pulse or transfer and up to two remote
meters per trial. A single pair of impedances must explain all trials
under comparison. Vary the design to maximize separation of the hardest
pair of historically plausible trees. The local experiment keeps the
original flat tree, the proposed group and every valid one-lateral edit.
A separate 12-lateral calculation includes every possible group. The
[earlier binary experiment](../README.md) fixes one proposal throughout.

## What is proved and where to look

| Question | Method and code | Recorded evidence |
|---|---|---|
| Is this a convex program? | [Model](report/model.tex) and [algorithm](report/algorithm.tex). Trees and impedances index affine constraints on continuous action fractions. A mixed-opponent dual uses convex quadratic perspectives. | [Toy models](results/examples.json), including the failure of interchanging a single rival and the design. |
| When can one remove the line parameters? | [Historical tests](feeders.py), [path coefficients](algebra.py) and [full perspective model](perspective.py). The common trunk interval at the line floor suffices. | [Cases](results/cases.csv), [120 original-set checks](results/qcqp.csv) and [a control where the interval fails](results/control.csv). |
| How accurate are the optima? | [Full](solve.py) and [symmetry-reduced](orbits.py) cutting planes, an [independent conic formulation](reference.py) and a second mixed dual. The dual checks every action, including inactive columns. | [192 intervals](results/certificates.csv), [iterations](results/steps.csv) and [aggregate checks](results/summary.json). |
| Can the schedules be executed? | [Nearest integer counts](schedules.py), [meter noise and AC replay](replay.py), [independent checks](audit.py). | [All four policies](results/plans.csv), [path counts](results/decisions.csv) and [grouped counts](results/grouped.csv). |
| How many readings suffice? | [Threshold](report/threshold.tex), [counting argument](notes/counting.tex), [excluded small graphs](notes/exclusions.tex), [construction](frontier.py) and [two checks of the minimum](frontier_check.py). | [All 97 limits](results/curve.csv), [full history fits by group size](results/histories.csv) and [61/96 checks by history](results/sharp.csv). |
| Can a correct decision be guaranteed with a finite number of samples? | [Common-reference converse and Gaussian tail sums](reliability.py), [independent integer checks](reliability_check.py) and [derivation](notes/converse.tex). | [36 schedules](results/sampling.csv), [original endpoint schedules](results/sampling_primary.csv), [universal limits](results/reliability.json) and [strict probability bounds](results/reliability_check.json). |

The [design protocol](PROTOCOL.md) records the input choices.
[Additional controls](FOLLOWUP.md), [the reading sweep](FRONTIER.md)
and [the finite-sample analysis](RELIABILITY.md) were added after the
first local runs. See [sources and passages](READING.md)
for the literature and the earlier Topo inputs. This is a development
comparison on simulated feeders.

## Run from the comp9602_probe directory

Use CPython 3.10.20 and a clean environment. No GPU, remote solver or
licensed Gurobi optimization is required by this edition. The historical
Topo modules import gurobipy. The pinned environment includes it.
PyMuPDF is only needed to inspect the PDFs and may be installed separately.

    python -m pip install -r requirements.txt
    python -B prepare.py
    python -B -m pytest -q

There are 55 tests including the earlier binary controls. The local
archive includes all 19 inputs in vendor. On a Git checkout, prepare.py
recovers the files from Topo revision
65a72617c7cb2cd28b4e9846888ee585bdc62353. A shallow clone may lack
these objects. In that case use the local archive or run
`python -B prepare.py --study PATH` against that topology_study
directory. The [source lock](../source_lock.json) pins the files after
line-ending normalization. The [configuration](../config.json) gives
the seeds, history length, impedance boxes and baseline settings.
The [feeder construction](feeders.py) checks the physical interventions.
[records.py](records.py) specifies the four budgets and two reading
limits used here. [solve.py](solve.py) sets the tighter gap for this edition.
No private customer data are used.

### Verify the distributed results

In a fresh extraction of the full archive use a new output directory.
Run this **before** regenerating the illustrations or recompiling, as
regeneration can change file hashes.

    python -B -m multi.rebuild rerun/check --audit-only

This checks SHA256SUMS.txt, verifies the locked inputs, runs the tests,
recomputes the physical and statistical checks, rebuilds the reading
curve from saved history records and checks all 18 published result
files. It uses the stored timing observations. The 16,332 historical
fits in the supplementary sweep are regenerated by the full run below.
Inspect rerun/check/completed.json and the numbered logs. The raw
archives are read-only throughout. The script stops at a failed job
and retains the logs under the new directory.

### Repeat the experiments

    python -B -m multi.rebuild rerun/fresh --workers 4 --compare

Omit --compare on a Git checkout without the archived runs. Use a
different output name for each attempt. The default is one worker.
Only the last four independent history sweeps use the extra workers.
The script runs the following jobs with all paths recorded under the
new directory.

1. Fit each local family, gate the actions, solve the 192 designs and
   controls, map the fractions to counts and replay independent noise.
2. Benchmark both LPs with a warm-up, solve the mixed conic dual and
   check the original-set perspective formulation. Test the complete
   family on the original participation masks and on simulated full
   access. Audit the resulting witnesses and decisions.
3. Refit 4,083 trees on each of the four eligible N6 histories.
   At each positive reading limit check the construction against every
   pair by integer arithmetic and separately by deleting observations.
4. On each of the 36 positive schedules and eight earlier endpoint
   records, test the finite-sample necessary and sufficient conditions.
   Check the reported cutoffs by a different implementation using
   normal-probability intervals and integer arithmetic.
5. Rebuild the tables, vector plots and LaTeX macros under the requested
   directory. With --compare, also check the new records against
   runs/multi and runs/frontier. The claims check uses the archived
   timing data because the article reports those specific measurements.

[reproduce.py](reproduce.py) compares 79 primary records after omitting
timing and host fields. [frontier_check.py](frontier_check.py) compares
six supplementary records after omitting elapsed time and worker count.
The comparison includes numerical arrays, source digests, plans, statuses
and noise outcomes. The four files from the finite-sample follow-up
are also compared byte for byte after normalizing line endings. Different floating-point libraries can change a
fingerprint. Preserve the logs and check the intervals and feasibility
before drawing conclusions. The local package includes original receipts
under validation. Historical vectors for the final sweep are recorded
by digest, score, slack and fit gap. A full repeat regenerates the vectors.

### Build the reports and demonstration

To rebuild from the published tables, run the following in a disposable
copy. The Git copy uses a generic author unless multi/report/author.tex
is present. The LaTeX-only archive contains the author's file, generated
tables and four vector figures, with main.tex at its root. In that archive
run just the pdfLaTeX build command.

    python -B -m multi.paper --notes multi/notes
    cd multi/report
    latexmk -pdf -interaction=nonstopmode -file-line-error -halt-on-error main.tex
    cd ../notes
    latexmk -xelatex -interaction=nonstopmode -file-line-error -halt-on-error main.tex
    cd ../..
    python -m pip install PyMuPDF==1.25.2
    python -B multi/check_pdf.py multi/report --render rerun/pages
    python -B multi/check_notes.py multi/notes --render rerun/notes
    python -B -m multi.explore rerun/explorer.html

The builds use TeX Live 2026, IEEEtran 1.8b, BibTeX, latexmk, pdfLaTeX
and XeLaTeX with ctex and Fandol. Add --compare followed by the matching
distributed PDF to either checker for a 144 dpi RGB comparison. Check
the log, page count, embedded fonts, references, figures and table rows
after every source change. The offline HTML file requires no server.
Add --archive runs/frontier to reuse the checked worst pairs instead
of scanning all of them again. It illustrates seed 66 with A unavailable
for actuation. At zero-score limits one optimal example is shown.

## Scope of the numbers

* Seeds 21–24 give eight six-home histories. Seeds 61–68 give sixteen
  36-home N6 histories. A filename such as n6-66-4 uses the simulated
  4 milliohm line. The last field is zero for the flat case. A history
  has 192 hourly means. The same numerical score cap is applied to
  all trees in a history. The 4 milliohm floor defines the detection
  target. Zero resistance can make a new branch invisible.
* Costs in the raw integer records are tenths of CNY. Tables use CNY.
  One slot covers both windows at one remote meter. K counts effective
  independent readings per window. The raw LP variable is a fraction.
  Normalized values are per trial in units of G unless marked total.
  Multiply by 48 and G(K) for the total Gaussian distance. The
  worst-correct ceiling in the reading curve is a bound for this
  idealization. Replay uses nonlinear power flow and meter errors.
* HiGHS dual simplex in SciPy 1.15.3 uses feasibility tolerances of 1e-9 and
  30 seconds per master LP. The stopping target is a verified absolute
  gap of 2e-7 in normalized units or a flagged stop by 150 LPs.
  All 192 settings passed. Clarabel 0.11.1 via CVXPY 1.7.5 gave 41
  reduced-accuracy warnings
  on the large primal reference and one on the mixed dual. Reconstructed
  primal and dual bounds from the latter enclose every optimum within
  5.92e-9. The direct reference statuses remain in the tables.
* Table I reports one-thread solve times on a Core i9-14900HX, taking
  the median of three warm timings on each instance. It includes LPs,
  separation and bound checks. Matrix assembly, independent auditing,
  rounding, file I/O and AC simulation are timed separately or excluded.
  The N6 median of paired solve-time ratios is 40.8. The small cases
  show no speed benefit. Table II uses the original full LP schedules.
  Nearest-count rounding guarantees resource feasibility for local plans.
  Their scores are recomputed after rounding. The matching global integer
  bounds are for the full-family sweep only.
* For each history, 1,000 new noise paths are shared across policies.
  Replay uses the keys 20261216 and 9602. For 3 of 16 N6 histories the
  true group is absent. Their declarations are reported separately.
  The remaining 13 histories give 13,000 paths per setting. At K=60,
  b=3.6 and two slots per trial, the robust schedule made 997 correct
  calls and the fitted schedule 1,015. At K=600 those counts were
  12,885 and 12,806. Increasing K also increased wrong declarations
  on the three omitted trees. The stronger long-history AC controls
  excluded the physical parameters under the linear fit.
* Sharp integer guarantees apply to the full family with 12 laterals,
  48 trials, 172.8 CNY, at least 11 actuators on different laterals,
  the full screened menu and the stated historical witnesses.
  The 36 positive limits use 8,333,403 pair checks each, once in common
  coordinates and then relabeled for each eligible history. The other
  12 N6 histories have at least two inactive laterals and a blind pair.
  No unconditional field recovery or hardware sampling rate is claimed.

## Reading the probability limits

The full-family analysis assumes a deterministic schedule, common
known Gaussian covariances, independent paired windows and historical
coverage. It is distinct from both the smaller local list in Table II
and the simulation of voltage magnitudes. The target is the lowest
correct probability over all trees and all their compatible parameters.
An abstention counts as failure.

* When K=60, the two closest laws alone give a loose 60.84% accuracy
  ceiling for the 61-slot example. The 4,083 output events are mutually
  exclusive. Combining them under the same flat-tree law puts this
  ceiling below 2.70%. The auxiliary-law argument in the paper excludes
  4.52% for any admissible schedule. The [integer refinement](notes/sampling.tex)
  lowers the universal limit to 4.39%.
* For the same 61-slot construction, accuracy of 95% needs K at least
  3,393 under any decoder. At K=8,345 the sum of individual tail
  probabilities is below 0.05 on every tree under the stated rule.
  This leaves a range of undetermined accuracy. In sampling.csv the
  columns previous_mass and current_mass bracket the necessary count,
  and previous_union and current_union bracket the sufficient count.
* Distance-optimal schedules can differ. An initial check incorrectly
  expected the 96-slot sweep schedule to have the same incidence counts
  as the earlier 96-slot endpoint construction. The test exposed the
  mismatch. Both schedules were retained and checked. The original
  [schedule96](schedules.py) covers 36 pairs once and 30 twice. The
  [sweep plan](frontier.py) covers 42 once, 20 twice, two three times
  and two four times. Both give 191/6912 per trial. Their sufficient
  counts are 7,630 and 7,798. The demonstrated schedule is the sweep
  plan. Only the distance is certified optimal.
* In reliability_check.json the exact fractions verify the reported
  strict inequalities. Integer square roots and adjacent integrated
  Taylor bounds enclose the needed normal probabilities. The upper
  column values in the CSV files are numerical roots. The two sides of
  every sampling threshold are checked. Full row sums are independently
  bounded for the 61-, 62- and 96-slot examples and all eight earlier
  endpoint records.

To run just this follow-up on the local archive, choose a new directory.

    python -B -m multi.reliability runs/frontier runs/multi rerun/sampling
    python -B -m multi.reliability_check rerun/sampling rerun/sampling/reliability_check.json
    python -B -m multi.check_claims runs/multi rerun/claims.json --frontier runs/frontier
