# standalone_opt

The optimal version (OPT) of the study's method as a refined standalone package with ablation switches.

Work in progress. The specification is [DESIGN.md](DESIGN.md); the implementation follows its section 11 step by
step. Setup, run and check instructions and the options table will be written here at step 14.

Layout (DESIGN.md section 3):

- `gen/`: the generator (a profile-parametrised copy of `standalone/make_topo.py`) and its profiles;
- `kernel/`: the generated kernel (do not edit by hand; regenerate with `make_kernel.py`);
- `opt/`: the hand-written driver layer and CLI;
- `checks/`: the equivalence checks;
- `tests/`: fast pytest files (slow ones are marked).
