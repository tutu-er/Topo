# Robust probe allocation under device limits

[English paper](report/main.tex) · [中文推导](notes/main.tex) ·
[Experiment settings](DEVICE.md) · [Readings and course pages](READING.md)

The current paper asks which laterals share a missing line with B.
Only B and the source report fast voltages. A single controller can
adjust one home per other lateral and synchronize any pair. Demand
changes must work in both directions without export at the forecast.
The operator reserves one slot for each action, including idle ones.
This makes the design a continuous power allocation. The AC study also
checks what changes if slots can be reassigned.

## Main results

| Simulated junction | Curtailable demand | Capped equal | Point fit, re-evaluated | Robust | Equal transfers after splitting |
| --- | ---: | ---: | ---: | ---: | ---: |
| Six homes, 2 controls | 100% | 0.33739 | 0.37330 | 0.37330 | 0.50000 in 3 slots |
| Ten homes, 4 controls | 50% | 0.16041 | 0.16041 | 0.16041 | Requires 15 slots of 10 |
| Ten homes, 4 controls | 60% | 0.20865 | 0.21820 | 0.22821 | 0.25000 in 9 slots of 10 |
| Ten homes, 4 controls | 100% | 0.22500 | 0.25000 | 0.25000 | No split needed |

Values are normalized worst squared distances. The robust column is for
fixed slots. The last column permits repetitions in other slots and is a
different feasible set. Powers in the text are rounded for reading. The
records preserve the exact fractions or actual floating-point commands.
The assumed 3 kW allowances and adjustable fractions are test settings.
The true impedance parameters enter the simulator and validation only.

* [limited.py](limited.py) builds the capped spending domain and solves
  the finite conic program in [alternatives.py](alternatives.py). The
  only historical check needed for the cut identity is the inclusion
  condition in (9), sufficient but not necessary. [feeder.py](feeder.py)
  fixes the suspect resistance at 4 mΩ, refits other coordinates and
  checks both flat-map endpoints. The simulator and input data come
  from Topo at the [locked revision](../source_lock.json).
* For each admissible wiring, one set of impedances explains all slots.
  The fitted trunk difference acts as a common shift. Its removal
  produces the extra pair weight $p_i p_j/P$. Equation (10) gives the
  worst refit over all map pairs. The model is a semi-infinite LP
  before reduction, with fixed-parameter affine upper bounds on the
  guaranteed margin. Equation (14) uses one second-order cone per cut.
  There is one cut for six homes and seven for ten. The dense
  [minimum-cut routine](design.py) costs cubic time per evaluation.
  The full list of cuts and the historical candidate list still grow
  exponentially in the number of controls.
* [device_study.py](device_study.py) runs all designs and AC replays.
  After solving, it clips spending to the feasible domain, recomputes
  the minimum cut with rational arithmetic and upper-bounds the optimum
  by a convex average of feasible comparisons. It prices the budget
  and each cap separately. The largest difference between bounds in the
  12 settings is under 1.11e-10, against an acceptance tolerance of 1e-7.
  Direct engineering-box refits check all pairs for each of five
  policies at every setting. An independent minimax dual in `benchmark`
  includes all map pairs and agrees within 6e-10. The history witnesses
  ensure equality between the screened and wider-box minima.
* [Designs](results/device_designs.csv) give thresholds, bounds,
  iteration counts and reference values. [Actions](results/device_actions.csv)
  list per-slot spending `cost`, spending cap `cap` and per-endpoint power
  `kw`. A transfer costs twice one endpoint's squared normalized amplitude.
  [Errors](results/device_errors.csv) include wrong and undecided
  trials, denominators, mean and worst frequencies. In the archive,
  `devices/counts.csv` gives the counts by map. The fitted policy
  maximizes distance at each map's estimated point. All policies are
  rescored after refitting. Ties count as failures.
* [paper.py](paper.py) reconstructs all table rows and figures from
  verified records. [Geometry](results/device_geometry.csv) holds a
  supplementary linear calculation with the extra resistance fixed at
  its floor. The `base` and `half` columns are expected numbers of
  competing signals closer than the truth under the linear Gaussian
  approximation at 0.05% and 0.025% meter noise. They are not AC error
  rates. Its seven-action rows refer to the earlier menu, with the exact
  symmetric allocation. The AC counts there use the stored numerical
  allocations in [the old comparison](results/paired.csv).

## Why equal spending is competitive

With every pair available, the weakest singleton is a minimum cut for
equal spending capped by action. It simultaneously has the least solo
weight and the least weight on every incident transfer. Under (9),
both capped equal spending across all actions and the equal-transfer
rule each guarantee at least $(m-1)/m$ of optimal squared distance.
Neither guarantee needs homogeneous devices. With no binding caps,
the fraction for equal spending on all actions is
$1-2/[m(m+1)]$. For four controls it is 90%. At 60% flexibility the
limiting transfer amplitude is 0.733 kW. The equal-action rule spends
only 0.690 kW on the three transfers involving this home. Protecting
these links raises the squared distance by 9.38% and the guaranteed
radius by 4.58%. Mean AC error falls by 116 of 30,000 trials.

There is a separate analytical check after the planned split test.
At 50% flexibility, the common ceiling 1/4 needs every vertex to have
transfer degree 1/4 and no solo effort. The seven plus four slot bound on
p. 5 of the paper proves that ten slots cannot reach it. Eleven would
suffice. Set $w_{13}=w_{24}=0.120$ and the other four weights to 0.065,
splitting a pair into the smallest feasible number of equal-amplitude
repetitions. The slot counts in pair order 12, 13, 14, 23, 24, 34 are
2, 2, 1, 2, 3, 1. This calculation has a unit test. The main comparison
keeps ten slots. No AC result uses eleven slots.

## What changes when all eight noon limits must be met?

The [additional sensitivity calculation](headroom.py) uses the same
eight simulated noon demands after the original protocol. The mean-based
fixed-slot commands exceed at least one daily cap on 4 of 8 days in
the six-home example and 6 of 8 days at 60% in the ten-home example.
These are in-sample equipment checks. No AC error rates are recalculated.

Intersecting all eight daily limits amounts to replacing each mean
demand by that home's minimum in (2). The feasible set has the same
form, and the original minimum-cut derivation still applies. Solving
the same program lowers the fixed-slot optima to 0.30985 and 0.20492.
Capped equal spending gives 0.30985 and 0.20439. The optimizer's gain
over equal spending is now 0.26% in the ten-home setting. The
[additional output](results/device_headroom.csv) gives actual days,
feasible costs in solo-then-pair order, both numerical bounds and the
independent benchmark.

The earlier schedule of three equal transfers in the six-home
case is feasible on all eight days. Equal transfers in the ten-home
case at 60% now require 11 slots. Keep the original nine occupied slots
and the same pairs instead. Assign aggregate weights 0.09 to 13 and 24,
and 0.08 to each remaining pair. Divide each weight touching 2 between
its two slots. All eight demand constraints hold. The singletons weigh
0.25 each, and the three other cuts weigh 0.32 or 0.34. Thus the
ceiling is still attainable in these nine slots. The calculation only
checks demand limits for these eight simulated noon values. It assumes
a single power change per selected action per slot and no cumulative
energy, ramp or tracking constraint.

## Reproduce from the archive

Run in `comp9602_probe`. The ZIP supplies the 19 pinned inputs.
In a full checkout with the archived git objects, `prepare.py` can
reconstruct them. The Git copy omits the personal byline and generated
plots, and uses a neutral author until a local `report/author.tex` is present.
The TeX archive already contains the byline, generated rows and figures.

Use Python 3.10.20, the supplied package versions and one thread each for
OpenBLAS, MKL and OpenMP. The recorded run uses NumPy 2.2.6, SciPy 1.15.3
with bundled HiGHS 1.8.0, CVXPY 1.7.5 and Clarabel 0.11.1. Gurobi is an
import dependency of the pinned code. The conic designs and independent
check use Clarabel. NetworkX supports the archived decoder tests.

    python -m pip install -r requirements.txt networkx==3.4.2
    python -B prepare.py
    python -B -m pytest -p no:cacheprovider -q tests/test_cutprobe.py tests/test_cutprobe_feeder.py tests/test_cutprobe_devices.py cutprobe/test_review.py
    python -B -m cutprobe.device_study ../devices --check
    python -B -m cutprobe.device_study ../recheck --compare ../devices
    python -B -m cutprobe.device_study ../recheck --check
    python -B -m cutprobe.paper ../recheck --geometry ../geometry-check.csv --headroom ../demand-check.csv

The five commands following preparation test the implementation, verify
the recorded hashes and bounds, rerun the whole device comparison into
a fresh directory, verify that new run, and regenerate the two sets of
figures and table inputs. The last command also recomputes both additional
checks in the final sections. The new directory must not already exist.
In a checkout without sibling `devices` use the following command in place of the two commands referring to `../devices`.

    python -B -m cutprobe.device_study ../recheck

On another platform omit `--compare` to permit differences in solver
pivots or selections among tied optima. Retain `--check` for feasibility and
bound verification. Time measurements are excluded from exact comparison.

The original device run took 6.71 s, excluding the two later sensitivity solves. The 12 small conic solves
including bound checks took 0.014–0.034 s each on that host.
`devices/environment.json` records versions and input/source hashes,
`timings.json` records wall seconds, and `device.json.gz` contains the
impedance witnesses, voltage envelopes, exact comparisons, solver output,
full schedules and map-level replay data. History seed 21 and simulation
seed sequence (20261217, 31, m, mask) keep trial draws paired across
policies. The two noise levels reuse the same standardized draws. Trial
counts describe repeated meter noise for two feeders and a fixed forecast.

## Build and check the existing documents

Use TeX Live with IEEEtran, BibTeX, XeLaTeX, ctex and Fandol. The plots
use embedded vector fonts. Chinese labels use an installed DengXian,
Noto Sans CJK SC, Source Han Sans CN or SimHei, with English fallback.

    latexmk -cd -pdf -interaction=nonstopmode -halt-on-error -latexoption=-no-shell-escape cutprobe/report/main.tex
    latexmk -cd -xelatex -interaction=nonstopmode -halt-on-error -latexoption=-no-shell-escape cutprobe/notes/main.tex
    python -m pip install PyMuPDF==1.25.2
    python -B -m cutprobe.check_pdf cutprobe/report --render ../qa/en --save ../qa/en.json
    python -B -m cutprobe.check_pdf cutprobe/notes --render ../qa/zh --save ../qa/zh.json

[check_pdf.py](check_pdf.py) checks the build logs, page count, embedded
fonts, links, margins, bookmarks, equation labels and all 12 rows against
the source counts at both noise levels. It renders each page at 144 dpi.
The English report has five IEEE conference pages including 11 references.
The ten-page Chinese derivation includes both hand calculations and the
explanation of equal spending.

## Earlier controls

The [historical menu](PROTOCOL.md) and [its review](REVIEW.md)
provide the old seven-action comparison used only in the last Chinese
section. Its optional constraint-generation run is independent of
the device study. From the archive, verify or repeat it with

    python -B -m cutprobe.study ../results --check
    python -B -m cutprobe.study ../repeat-old --compare ../results
    python -B -m cutprobe.review ../results ../repeat-review

The [original two-map control](../PROTOCOL.md) has its own trial price
and allocation model. Its archived `baseline` contains two histories,
six designs, 38 exchange iterations and 24,000 scored paths. It can
be checked separately with

    python -B -m probe.run --suite pair --out ../newpair
    python -B verify.py ../newpair
