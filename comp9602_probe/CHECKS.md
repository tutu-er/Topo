# Validation record

## 1. History, units and screening

Run from this folder in the environment in requirements.txt.

    python -B prepare.py
    python -B -m pytest -q tests/test_model.py
    python -B -m probe.audit --legacy --out runs/development/audit.json

The optional --legacy cross-check invokes the original Gurobi-backed
Fitter. Without this flag both constrained fits and old-box fits use SciPy.
The GUI, unversioned working files and remote branch tip are never inputs.
The same 19 inputs were recovered from Git and from the specified checkout
with matching SHA-256 digests after LF normalization.

Development check: four tests passed. The six model settings comprised seed
21 with and without the segment at floors 0 and 4 milliohms, plus N6 seed
61 at 0 and 4 milliohms physical resistance with floor 4. At the original
bounds the largest absolute score difference from Topo over 12 fits was
7.74e-12 or less. The two archived gains agreed within 1.84e-11. The
maximum absolute entry difference from the fitted active sensitivity was
5.56e-17 or less. The active step of 3 kW is 0.015 pu. A 4 milliohm segment
contributes 0.010 to the model coefficient and 0.00015 pu squared to the
cross-lateral contrast. Both zero-floor controls admitted one pair of
parameters giving exactly zero discrepancy at all six terminals on all
four actions.

All 24 individual action checks (six menus, four actions each) passed
at the broad caps. Among 1,536 scalar voltage optimizations, 1,138 had status
Solved and 398 AlmostSolved. An independently checked interval enclosed each
extremum within 1.61e-12 pu squared, so no acceptance relied on that status.
The enclosing band across these six settings was [1.00425, 1.02144] pu.
The tight 4.6 gate rejected the positive-floor small pair. The archive's
N6 seed 61 positive starting union missed the simulated group. Neither
category is counted as a successful discrimination.
