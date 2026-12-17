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

## Caveats of the checks so far (DEVIATIONS.md 51-58)

- The node price: in check 5 (Algorithm 1 on F12, FL and F28) the node-price switch changes no output (the same tree,
  H and pass logs under general, wide and none, and no narrow-node scan entry), so check 5's node_price verdicts show
  that the two sides' code agrees where the switch is idle, not that the price is ported right. On the PC the general
  and wide rules differ only in check 6's day-end loop ("D3 dual" against "D3 dual wide": the scans differ, the kept
  tree and H do not). The first comparisons on cases where the general price kept a line out are check 8b / 8c on
  the server (the d8 / d6 OPT rows price narrow nodes and keep lines out).
- Checks 6 and 7 on SMOKE and FL (`--feeder FL`): the probing-day forms differ in their climb records and the end
  loops' pass logs, not in the hours, the kept tree or H; the climbs ran and moved nothing, and the L path never won
  (H_L = H_N). So the L path, the ends' choice and the climbs' effect on a day are guarded by the unit tests and the
  code paths' identity until the server's x + 1 rows (check 8) compare them where they act. Each check-6 run lists
  which outputs separate each pair of forms.
- Check 8 is a first version: it compares the x + 0 rows and 5 + 0 against `~/runs/W` and lists every registered row
  or registered file it did not compare (the check is then inconclusive, never a pass).
