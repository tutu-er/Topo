# Power profiles and decision thresholds for one uncertain line

英文报告看 [report/main.tex](report/main.tex)。中文讲解从
[六户与主表](notes/start.tex) 开始，第 3 页给
[完整凸模型](notes/model.tex)，第 4 页解释
[阈值、内积与 5% 目标](notes/price.tex)。下文保留复现方法和核查依据。
实验协议见 [PROTOCOL.md](PROTOCOL.md)，课程与文献依据见
[READING.md](READING.md)。

## One question, four designs

Two households can move active demand in opposite windows. The source
and two other homes report voltages. Which of four feeder maps is true?
All designs optimize the split of a common squared power budget. In
`profiles` the power rows can form any angle. In `thresholds` the
thresholds can leave unequal margins on the two sides. In `joint`
both restrictions are lifted.

| Design | Angle | Margins | LP rounds | Worst risk bound | AC worst | AC mean |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| `base` | 90 degrees | equal | 12 | 6.901% | 7.14% | 3.425% |
| `profiles` | free | equal | 16 | 5.416% | 5.54% | 2.745% |
| `thresholds` | 90 degrees | free | 10 | 5.259% | 5.52% | 5.160% |
| `joint` | free | free | 14 | 3.599% | 3.70% | 3.575% |

The objective is a worst sum of directional Gaussian tail probabilities.
The AC columns count failures on four simulated circuits, 5,000 noise
trials per circuit. The methods share the same noise paths. Each wrong
or undecided output counts once. The worst and mean answer different
questions. There were zero undecided outputs in the four primary runs.

Freezing the `profiles` commands and then optimizing the thresholds
gives a bound of 3.766%. That sequence meets a 5% target. Simultaneous
design gains 0.167 percentage points beyond it. This is a model-only
check on those particular frozen commands. It uses no replay outcomes.

## Reproduce the report

Run these commands in `comp9602_probe`. Use Python 3.10 with
[the locked packages](../requirements.txt). The original run used
Python 3.10.20, NumPy 2.2.6, SciPy 1.15.3 with its bundled HiGHS 1.8.0,
CVXPY 1.7.5 and Clarabel 0.11.1. The Topo imports require the
`gurobipy` package. The waveform optimization calls HiGHS, SciPy
bounded least squares and Clarabel. PyMuPDF 1.25.2 in a separate
environment was used for the PDF audit.

```text
python -B prepare.py
python -B -m pytest -p no:cacheprovider -q tests/test_waveform.py tests/test_waveform_feeder.py
python -B -m waveform.study ../waveform-run
python -B -m waveform.study ../waveform-run --check
python -B -m waveform.prices ../waveform-run
python -B -m waveform.prices ../waveform-run --check
python -B -m waveform.paper ../waveform-run
latexmk -cd -pdf -interaction=nonstopmode -halt-on-error waveform/report/main.tex
latexmk -cd -xelatex -interaction=nonstopmode -halt-on-error waveform/notes/main.tex
python -B -m waveform.check_pdf waveform/report --render ../check-en
python -B -m waveform.check_pdf waveform/notes --render ../check-zh
```

A full Topo checkout can recover 19 pinned inputs by Git object ID.
The private archive includes those inputs. `prepare.py` verifies the
hashes when they are already present. The Git version uses an anonymous
author fallback. The private source packages include `report/author.tex`.
Use a fresh destination for a new experiment. The checker never writes
to that run. On the original software stack replace the first study
command with `python -B -m waveform.study ../waveform-run --compare ../results`
to require the numerical records and all CSV tables to match the archive.
Strict numerical comparisons are intended for the same environment.

The 24 waveform tests include coincident maps, every integer direction
in a small grid, orthogonal rotation, independent box supports, damaged
certificates, stopping limits, historical feasibility and AC pairing.
Two 192-hour histories and a single forecast are used. Seed 21 generates
the feeder and history. Seed 2026121707 generates the common trial noise.
The larger geometry has no AC or historical claims.

## How the evidence fits together

| Item | Source and checks | Output in the run directory |
| --- | --- | --- |
| Paired responses, old lines and refits | [model.py](model.py) builds membership matrices and bounded least-squares problems | `commands.csv` gives positive and negative commands in kW |
| Outer LP and its prices | [solve.py](solve.py) uses one master, energy normalization, all negative eigenvector cuts, and analytic tangents | `bounds.csv` has all main iterations. `designs.json.gz` has all 22 plans, witnesses and certificates |
| Independent arithmetic | [check.py](check.py) rebuilds active rows with fractions. [normal.py](normal.py) brackets normal densities and tails | `proof` stores 12-place outward endpoints. Main interval [0.035987832384, 0.035987837930] |
| Independent model | [reference.py](reference.py) lifts filter cross-products and checks box vertices with Clarabel | `reference` for the four main runs. Values agree to within 4e-8. No optimality claim relies on its solver flag |
| Feeder evidence | [feeder.py](feeder.py) verifies 56 history vertices against the original residual, screens the continuous envelope and computes every signed AC state | `validation.json.gz` contains parameter points, scores, voltages and confusion counts |
| Joint versus sequential | [prices.py](prices.py) checks the fixed-profile price equations with a separate two-sided bound | `prices.json` holds the interval [0.037659321963, 0.037659321979] and the price diagnostics |
| Paper inputs | [study.py](study.py), [paper.py](paper.py), [check_pdf.py](check_pdf.py) | `summary.json`, `comparison.csv`, `time.json`, `environment.json` and checked vector figures |

The master stops at an absolute gap of 1e-8, with a 250-round guard.
The independent verifier uses downward tangents and upward feasible
risks. Its 22 intervals have widths at most 1.0071e-8 after directed
rounding. On the recorded machine the main joint solve took around
0.045 s for 14 LP rounds. The full run before the separate price check
took about 4.68 s. The time for `solve` excludes certificate verification,
the reference SDP, history checks, AC replay and plotting. These are
single-run wall times, not a speed comparison.

### Why the sign of the power inner product is forced

In the thresholds-only LP, let `z = X_AC` be fixed at zero. Restore
the coefficient of `z` in every priced distance cut and keep the same
nonnegative multipliers. Minimize the Lagrangian over the remaining
box and diagonal simplex. The intercept lies in
[0.052586470353, 0.052586470354]. The slope lies in
[0.143584872557, 0.143584872558]. The calculation covers every design,
since unused trace can be added on the diagonal without changing `z`.

On `|z| <= 1/2` the intercept can be rounded down far enough to absorb
the entire slope-rounding error. Thus `eta >= 0.052586 + 0.143585 z`.
At `z = -0.018` this gives 0.05000147. The excluded region follows
without reading the optimum. This is a necessary condition for the
5% model target. It depends on the access pattern, noise and budget.

### Which steps generalize

Use [Panel](model.py) for a finite list of proper shared groups. A meter
and an actuator on the same lateral must be distinct homes. Power
commands are continuous, time windows have the same noise model, and
there are at least as many pairs as actuators. The Gram reduction and
LP do not rely on the six-home example. Fewer available pairs would add
a rank restriction. New hardware limits need a fresh envelope check.

For the six-home history the two-sided certificate uses a verified
projection sandwich. The chosen lower-bound witnesses fit inside the
projected historical domain, and feasible scores are checked over the
outer box. A new feeder may fail the vertex or positive-price checks.
Then the outer design still protects the box, but its historical
optimality requires fresh witnesses or direct historical separation.
The four-lateral check uses only the engineering model.

## Original binary control

The initial two-map allocation task is a separate regression test.
It keeps its price budget, 48 pairs, fixed menu and robust versus
point-fit comparison. Its objective is worst normalized separation.
The current model chooses continuous profiles and minimizes a risk bound.
The two studies use different units.

```text
python -B -m probe.run --suite pair --out ../new-pair
python -B verify.py ../new-pair
```

For the private archive, use `python -B verify.py ../new-pair --compare ../pair`
for the last command. The six cases cover two histories and three
layouts. The toy optima 1/4 and 0 are enclosed. For the 6 milliohm
history with B and C reporting, the robust integer evaluation gives
0.155899 versus zero at the point-fit plan. Both have the same price
cap. The closest-pair rule returns 999 correct, zero wrong and one
unresolved versus 1,000 unresolved. On the zero-line history at the
same layout, both plans give 770 correct, zero wrong and 230 unresolved.
All six records and the failure log are retained.
