# When Is Equal Energy Optimal for Robust Subset Identification?

The [English paper](report/main.tex) fits five IEEE conference pages.
The [Chinese walkthrough](notes/main.tex) starts with the six-home example,
works a numerical iteration, and ends with an optional two-page proof.
Use the [source and lecture guide](READING.md) to locate the full-text
comparisons. The [experiment record](RANGE.md) details every check.

## The game and the answer

Each of m players has a real signal column. The designer pays the column
energy times its own price. An adversary chooses two distinct proper
subsets, which may include the empty set. For each explanation it can
refit a free common offset and a gain in [1,1+δ] for each selected member.
All gains are fixed across the measurements. Minimize the total cost needed
for the nearest two possible mean sets to be at least one unit apart.

The game allows arbitrary rows. Measurements can be recovered from a
positive semidefinite Gram matrix at no loss. Throughout, equal energy
means equal squared column norms. The resulting payments can differ.

| Decision | Criterion or algorithm |
| --- | --- |
| Is equal energy globally optimal? | At any width use the linear test in English (10). The Chinese supplement gives the equivalent [sorting test](equal_test.py), taking O(m log m) arithmetic operations. At width at least 1/2 just compare the two lowest prices added together with the mean. |
| What does the optimum cost with prices (1,…,1,p)? | [premium](rangegame.py) evaluates English (13)–(14) for any width, including zero and the transition itself. With two players the cost always equals the price sum. |
| How to optimize at δ ≥ 1/2? | [solve](rangegame.py) performs one spectral best response and one multiplicative update per step. It requires NumPy only. The returned `Plan.edges` are conductances for one unit of cost. Multiply by `Plan.upper` for a numerical candidate with unit separation and call `probes` for the signed measurements. |
| Can this solver work even below 1/2? | For m ≥ 3, the exact threshold is half the optimal resistance between the second and third most expensive players. Use [enclose](saturation.py) for rigorous bounds. See English (11) and Chinese pp. 12–13, 15. |
| How to check a result? | [certify](range_check.py) returns exact rational costs for the final bounds. Apply its `scale` to the unscaled edges to obtain the rational upper certificate. The rational bounds concern the supplied binary64 inputs. |
| How to solve a narrow game on a small instance? | [reference](range_check.py) with an explicit width creates one separator per pair of labels. It also checks the original fitted gains without using the oscillation lemma. This program grows exponentially. |

A common gain per label leads to a minimum cut on the probe graph.
Independent gains can spread a discrepancy over a path. When δ ≥ 1,
every vector of unit oscillation is realizable. Worst squared separation
then equals reciprocal resistance diameter for connected probe graphs.
The optimal wide design always has such a graph implementation. The
designer's edge energies and the adversary's pair weights are different.

At width 1/2 the **optimum** already has the same cost. On its graph,
effective resistances to a third vertex are ordered by price. For each
required pair, raising the costlier endpoint to one keeps all interior
values at or below 1/2. Hence the adversary can still certify the same
cost. The four-player path in the paper explains why evaluating every
fixed design by resistance needs the stronger width assumption.

## What changes in the examples?

| Input | Equal-energy cost | Optimal cost | Reason |
| --- | ---: | ---: | --- |
| Six homes, two controls | 3.9581 | 3.9581 | Both singleton bounds are attained. |
| Ten homes, four controls | 12.2693 | 12.2693 | The two smallest prices sum to 2.786, above the mean of 2.045. |
| (1,1,1,16), δ = 0 | 19 | 19 | Uniform unit-degree graph. |
| (1,1,1,16), δ = 1/3 | 27 | 27 | Both uniform and tilted edge designs attain the bound. |
| (1,1,1,16), δ = 1 | 28.5 | 27 | Three worst profiles certify cost 27, six edges attain it. |
| (1,1,1,120), δ = 1 | 184.5 | 147 | The same calculation gives threshold 1/7. |

For (1,2,3,16) the equal design loses optimality beyond 3/8. The
wide-design cost is reached later, strictly between 0.45702 and
0.45703. At width 0.45 the three costs are 32.55103 for the full
program, 32.56865 for the wide design, and 32.83582 for equal energy.
The [separate record](results/range_saturation.json) has the rational
threshold enclosure and two extra all-label checks.

The first two rows use relative prices derived from simulated noon
demands with δ = 1. The other prices illustrate the mathematical model.
With three unit prices and one price of 16, the saving at δ = 1 is 5.26%. At fixed budget 19 the
squared separation rises from 2/3 to 19/27. These claims concern the
guaranteed distance. They are separate from the older AC trials.

## Run the experiments

From `comp9602_probe` use Python 3.10.20 and the pinned environment.
The numerical study checks the 19 inputs specified in
[source_lock.json](../source_lock.json). The distribution archive
includes those inputs and a verified `range` record. A full Git clone
can extract the inputs at the pinned revision by running `prepare.py`.

    python -m pip install -r requirements.txt networkx==3.4.2
    python -B prepare.py
    python -B -m pytest -p no:cacheprovider -q tests/test_cutprobe_range.py tests/test_cutprobe_equal.py tests/test_cutprobe_saturation.py
    python -B -m cutprobe.range_study ../recheck
    python -B -m cutprobe.range_study ../recheck --check
    python -B -m cutprobe.range_paper ../recheck
    python -B -m cutprobe.saturation

Use a fresh output directory. In the distributed archive the first
study command can instead use `../recheck --compare ../range` to
repeat all computations and match every numerical record. Wall times
are excluded. The study writes [input prices](results/range_inputs.csv),
[wide runs](results/range_wide.csv), [widths](results/range_widths.csv)
and [recovered conductances](results/range_pairs.csv), as well as
`trace.csv`, `record.json.gz`, settings and timings. The paper generator
requires the four compact tables to match the archived report inputs.
If platforms differ, numerical results can meet tolerances without
reproducing identical digits. The LaTeX archive already includes plots.

The project has 74 tests for the range model, 69 for the optional
sorted-price criterion, 18 for the critical width and 181 regression tests
for earlier controls. The complete check runs all 342 tests.

    python -B -m pytest -p no:cacheprovider -q tests/test_cutprobe.py tests/test_cutprobe_feeder.py tests/test_cutprobe_devices.py tests/test_cutprobe_overlap.py cutprobe/test_review.py tests/test_cutprobe_range.py tests/test_cutprobe_equal.py tests/test_cutprobe_saturation.py

## Build and check

The English report uses IEEEtran and BibTeX. The Chinese derivation
uses XeLaTeX, ctex and Fandol. Optional `report/author.tex` holds the
byline locally. The supplied vector figures are sufficient for both
builds. Generating them uses Matplotlib and, for Chinese labels, DengXian
or an available alternative.

    latexmk -cd -pdf -interaction=nonstopmode -halt-on-error -latexoption=-no-shell-escape cutprobe/report/main.tex
    latexmk -cd -xelatex -interaction=nonstopmode -halt-on-error -latexoption=-no-shell-escape cutprobe/notes/main.tex
    python -m pip install PyMuPDF==1.25.2
    python -B -m cutprobe.check_pdf cutprobe/report --render ../qa/en --save ../qa/en.json
    python -B -m cutprobe.check_pdf cutprobe/notes --render ../qa/zh --save ../qa/zh.json

The [checker](check_pdf.py) verifies both build logs, fonts, margins,
bookmarks, link targets, page counts, the 16 English numbered equations,
13 cited items, the 10 and 15 numerical rows and eight vector figure
inputs. It checks the critical width and both nearby costs, then renders all 22 pages at 144 dpi. The strict layout checks
target the supplied byline, fonts and TeX environment.

## Scope of the older studies

[Overlap budget](OVERLAP.md), [device limits](DEVICE.md) and the
[transfer graph](PROTOCOL.md) have different feasible sets. The
[original binary control](../PROTOCOL.md) uses an action tariff and
historical impedance sets. Its archived `baseline` has two histories,
six designs, 38 exchange iterations and 24,000 scored paths. To reproduce
that control separately in the distribution archive run

    python -B -m probe.run --suite pair --out ../newpair
    python -B verify.py ../newpair --compare ../baseline

The active figures come from `cutprobe.range_paper`. The prior
`overlap_paper` and `paper` scripts remain available at their respective
revisions.
