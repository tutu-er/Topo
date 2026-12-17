# Which Laterals Share a Feeder Line?

[English report](report/main.tex) · [中文推导](notes/main.tex) ·
[Protocol](PROTOCOL.md) · [Prior work and lecture pages](READING.md)

[中文补充审查](REVIEW.md) 从六户与十户解释最小割、树形权限的替代条件、
禁止反送时的可行指令、大规模简化和噪声敏感性。补充结果与下文的原始主表分开记录。

One fast customer meter reports from lateral B, along with the source.
If a line is missing from the drawing, it serves B and some but not all
of the other laterals. The utility can adjust demand on any one lateral.
Only approved pairs can move demand simultaneously in opposite directions.
How much of a fixed adjustment budget should go to each test?

## The answer depends on the transfer graph

On six homes, two of the three laterals have a controllable customer.
The three maps are flat, AB and BC. Opposite changes of $3/\sqrt{2}$ kW
give normalized mean signals $0,r/\sqrt{2},-r/\sqrt{2}$. They remove
the unknown trunk. This single transfer attains the optimum $1/2$ in
squared distance. A line serving A and C alone has no linear signature
at B. We found a fit for it and an indistinguishable flat fit under one
historical score limit. The field restriction on B is essential.

The next question is whether this pure transfer rule ever fails.
Under the common history condition of report (6), if transfers form a
tree and all individual tests are available, **every optimum mixes both
types from four controllable laterals onwards**. For $m\ge4$ the best
transfer-only value is $1/[2(m-1)]$. The best solo-only value is
$(m-1)/m^2$. Combining individual tests with just one tree edge gives
$2(m-2)/(2m^2-2m-3)$, strictly larger than both. For two or three
controls a pure transfer optimum exists. See Proposition 2, p. 4,
and the step-by-step derivation on p. 5 of the Chinese notes.

With two homes per lateral, four controls plus B give ten homes.
There are 15 candidate maps and 105 different pairs. The four-control
path has exact value $h=(\sqrt{2}-1)/2$. Five nonnegative multipliers
certify optimality for asymmetric designs as well. Adding a permissible
1-to-4 transfer leaves the feeder unchanged and gives $1/4$. At the
same distance the ring needs $4h$ of the original squared adjustment.
The 17.2% saving assumes fixed windows and precision. It excludes any cost
of securing that permission.

## From the uncertain feeder to a convex program

A matched pair of windows applies the command $+3u$ and its negative
in kW. Keep reactive demand and the forecast fixed. Each action has a
reserved slot. A solo uses $u=\sqrt{p_i}e_i$ and a transfer uses
$u=\sqrt{w_{ij}}(e_i-e_j)$. Write the spending vector as $x=(p,2w)$,
with nonnegative entries and sum at most one. Counting one sign, this is
9 square kW. Each endpoint of a transfer consumes part of this budget.
The experiment chooses continuous magnitudes. It uses no integer rounds
or tariff conversion.

In units of 4 milliohms, write the disputed-line resistances as $r,r'$
and the change in the fitted trunk as $b$. For two group indicators
$s,t$, set $f=rs-r't$. Maximize $z$ subject to the budget and

$$
z\le \sum_i p_i(f_i-b)^2+\sum_{ij} w_{ij}(f_i-f_j)^2
$$

for every distinct pair of maps and every pair of admissible fits.
The same two fits must explain **all** slots. Each inequality is affine
in the design. The minimum of its right sides, $\Phi$, is concave.
For deterministic Euclidean errors the largest open radius guaranteeing
the nearest set decision is $\sqrt{\Phi}/2$. A midpoint of closest
means gives a tie at the boundary.

Optimizing the common shift produces the weighted variance. Put
$P=\sum p_i$. Add $p_i p_j/P$ to each available or missing transfer
edge, with this term zero at $P=0$. Proposition 1 gives both directions
of an equality. Every pair costs at least the global minimum cut.
A line on its lighter side against a flat junction attains that value
if the historical sets support the fits in (6).

* On the ten-home record, one expanded fit per nonempty group at 16
  milliohms on the trunk and 4 on the additional line, plus two flat
  fits at 16 and 18, suffice. All 16 checks have slack of at least
  23.69 score units. The full gate uses all customers' centered,
  noise-weighted hourly data. Its width is a screening choice.
* For an independent common trunk interval of width $D$ in normalized
  units, add $P[\min\{p(S),P-p(S)\}/P-D]_+^2$ to each cut when $P>0$.
  The correction vanishes for $D\ge1/2$. The narrower-width diagnostic
  checks all 14 sides on four vertices. A history that excludes a map
  or fails the sufficient condition requires separate analysis. No
  ordinary minimum-cut identity is assumed in that situation.

## What the code checks

| File | Role |
| --- | --- |
| [design.py](design.py) | LP master, exact re-evaluation of a spending vector and a probability mixture, integer Stoer–Wagner separation, best bounds and stopping |
| [reference.py](reference.py) | Bounded least squares over every pair without the graph formula, a nominal LP and a separate perspective cone program |
| [feeder.py](feeder.py) | Topo history fits, common anchors, voltage and device checks, matched AC runs, noise and least-squares decoding |
| [study.py](study.py) | Seeds, plans, saved exact fractions, iteration logs, direct subset sums and reproducibility checks |
| [paper.py](paper.py) | Checked data to macros and vector graphics. The allocation diagram uses the symmetric analytic solution of (15) |
| [check_pdf.py](check_pdf.py) | TeX diagnostics, labels, numbering, table rows, selected quantities, embedded fonts, margins, bookmarks and optional rendered-page comparison |

The LP uses SciPy HiGHS dual simplex with $10^{-9}$ feasibility
tolerances. Its floats only suggest two simplexes. Round nonnegative
entries on a $2^{-42}$ grid, normalize each vector by its new sum and
calculate the two bounds using fractions. A feasible spending vector
gives a lower bound after exact separation. A probability mixture gives
the upper bound in (13). Keep the best of each and stop at absolute
gap $10^{-7}$. A repeated row with excessive gap, solver failure or
2,000-round cap raises an error. Generation preserves a failure log.

The four-control path took 35 rounds. Its bounds were
0.2071067207476874 and 0.2071067972685796. The full conic reference
returned 0.207106780937007. This reference uses the independent
engineering boxes. The common history witnesses make its value
applicable to the historical sets too. The rational bracket supplies
the certificate. The analytic solution uses 58.5786% on individual tests.
The actual near-optimal solver plan in [commands.csv](results/commands.csv)
uses 58.5716% with small asymmetries. AC replay uses this latter plan.
A common factor $1-2\cdot10^{-14}$ keeps the floating kW commands inside
the budget.

[Convergence](results/convergence.csv) includes eleven checks. For
$m=8,16$ only the engineering boxes are tested. Direct final evaluation
includes all 65,534 nontrivial subsets at $m=16$. History screening and
decoding still enumerate candidate maps in the two small examples.
[Iteration log](results/bounds.csv) contains cumulative bounds and the
separating side. Its integer mask has bit $i-1$ set for lateral $i$.
Mask zero denotes the flat junction in [AC counts](results/counts.csv).

The ten-home [comparison](results/comparison.csv) uses 2,000 trials for
each of 15 maps. The fitted design scored 0.16847 after refitting and the
robust design scored 0.20711. They made 9,449 and 9,126 errors. Equal
effort across the seven path actions made 8,968 errors. No ties occurred.
The worst distance protects against the first possible confusion. Average
errors also depend on the number and geometry of rival maps. These trials
share one feeder, a single noon forecast and one set of meter gains.
The histories are simulated. The deliberately challenging noise level
does not establish field accuracy.

## Reproduce from the directory containing prepare.py

The reproduction archive includes the locked Topo files. A fresh Git
checkout needs access to commit `65a72617c7cb2cd28b4e9846888ee585bdc62353`.
The first command after installation retrieves or checks the 19 inputs
listed in [source_lock.json](../source_lock.json). Use Python 3.10.20
and a clean environment with the supplied requirements. The study calls
SciPy 1.15.3 with its bundled HiGHS 1.8.0 and CVXPY 1.7.5 with
Clarabel 0.11.1. Gurobi is imported by the archived Topo modules.
Neither the graph LP nor its independent conic check calls Gurobi.

    python -m pip install -r requirements.txt
    python -B prepare.py
    python -B -m pytest -p no:cacheprovider -q tests/test_cutprobe.py tests/test_cutprobe_feeder.py
    python -B -m cutprobe.study ../newrun
    python -B -m cutprobe.study ../newrun --check
    python -B -m cutprobe.paper ../newrun

Use a fresh output path for generation. Inside the ZIP the command below
can replace the generation line. It also compares the complete parsed
record to the original in the sibling `results` directory. Wall times
are separate from this comparison. For byte-level consistency use the
same numerical environment and one thread for BLAS, MKL and OpenMP.

    python -B -m cutprobe.study ../newrun --compare ../results

The `--check` command audits the CSVs and source hashes, rechecks bounds,
recomputes the historical fits, simulation and counts. Generation took
about 5.58 seconds in the recorded run, including the checks during
generation. The four-control path solve took about 0.073 seconds by
itself. `timings.json` stores wall-clock seconds and cumulative times by
LP round. `record.json.gz` stores the fraction certificates, fits,
commands, raw counts, safety and simulation results. `environment.json`
records software versions, Topo hashes and LF-normalized source hashes.

## Typeset and inspect

Use a full TeX Live distribution with IEEEtran and Fandol, plus
PyMuPDF 1.25.2 in the checking environment. From the same directory run

    latexmk -cd -pdf -interaction=nonstopmode -halt-on-error -latexoption=-no-shell-escape cutprobe/report/main.tex
    latexmk -cd -xelatex -interaction=nonstopmode -halt-on-error -latexoption=-no-shell-escape cutprobe/notes/main.tex
    python -B -m cutprobe.check_pdf cutprobe/report --render ../qa/en --save ../qa/en.json
    python -B -m cutprobe.check_pdf cutprobe/notes --render ../qa/zh --save ../qa/zh.json

The Git copy defaults to an anonymous author. The local archives include
the byline and all figures. For Chinese plot labels the generator looks for
DengXian, Noto Sans CJK SC, Source Han Sans CN or SimHei in that order,
falling back to English. The prose uses Fandol. The references are in
[references.bib](report/references.bib). Equation (15) and the two
inactive cuts are checked in the tests.

## Original two-map control

These separate commands retain the earlier tariff, finite budget and
trial-count problem with its own quadratic separation and conic reference.
The inputs for that control come from `config.json` and the original
[protocol](../PROTOCOL.md). The report uses the graph settings in this
module's [protocol](PROTOCOL.md).

    python -B -m probe.run --suite pair --out ../newpair
    python -B verify.py ../newpair

Its two histories, six designs, 38 exchange iterations and 24,000
scored paths are kept separately in `baseline`. No scores from that
control enter the graph tables.
