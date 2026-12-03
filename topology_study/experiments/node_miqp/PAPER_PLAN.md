# Results program for the paper (2026-12-02)

The user asked for more tests and ablations, a repair of M2p_1, and a plan for the server and this PC that gives a
series of solid results. This file is that plan. Each claim gets its own table. Every table is first made on the
development seeds (81-83) and then confirmed once on registered seeds (91-92).

## 1. Claims and their evidence

| claim | evidence | experiment | status (2026-12-02) |
| --- | --- | --- | --- |
| C1. The node MIQP solves a node exactly: the best union of c children in one solve, with a proved bound for the flip test | same best union and runner-up as enumeration on 54 junctions up to 16 children, 10 times faster at 16 (N1); solver statistics from every run | N1, E6 | N1 done; E6 is a report |
| C2. Algorithm 1 finds the cabinet lines that the builders' trees and the basic method miss | accuracy table: builders, basic (SB), proposed | E1 | seed 81 done for S; 82-83 running |
| C3. Each part of Algorithm 1 is needed | one-part-off ablations | E2 | to run |
| C4. Nothing wrong is certified, and certificates grow with data and probing | wrong certificates over every row; certified share by days and by rung | E1, E3, E4 | 0 wrong so far |
| C5. One probing day verifies more than one passive day, with the same amount of data | 8 + 0 against 7 + 1, and ablations of the day | E4 | earlier ladders ran before the crossing-tree fix: rerun |
| C6. An unmetered load is handled: the gate models it, the meter tree does not suffer, its path is found, and its place is decided only when the data say so | E8 twins, share sweep, generation, noise redraws | E5 | seed 81 done (36 twins) |
| C7. The results hold for less data, more noise and weaker cables, in practical time | sweeps; minutes per case | E3, E6 | to run |

## 2. Fixed for every experiment

- **Cases.** Per seed, 16 evaluations: A (homes) A1, A2s2, A2p, N0 and M (microgrid PCCs) M1, M2s, M2p, M0, two load
  draws each. There are 20 cabinet lines per seed (10 in A, 10 in M). N0 and M0 have none: they are the controls
  for false cabinet lines.
- **Seeds.** Development: 81, 82, 83 (dev pool). Confirmation: 91, 92 (test pool, M set) and 91 (A twins), as in
  `main_cases.CONFIRM`, registered before they run.
- **Measures, in this order.** Meters with the right path, the same behind cabinet lines, cabinet lines found, F1,
  extra lines; then cabinet lines certified, wrong certificates, minutes. Paired one-sided sign tests on cabinet
  lines between arms. Every row is reported.
- **Settings.** `--limits mid`, `--budget 12,2000,30000,20000`, m = 4.6.
- **Rules.** A method change runs on seed 81 first (16 cases), then on 82-83. Nothing is tuned on 91-92. Stage M is
  never run without the user's word. Greedy search appears only as a labelled ablation, never as a baseline.

## 3. The M2p_1 repair (Algorithm 1)

**What is wrong.** On 8 days every arm ends at 21 of 74 right paths on M2p_1. This is a search failure, not missing
evidence (`diagnostics/m2p1_check.txt`). S's tree on 7 days, the truth less one 4-meter line with 70 of 74 right,
scores 4.9 below the truth on 8 days and 5.2 below S's 8-day tree.

**Why.** M2p has two cabinets side by side (31 and 22 meters). On 8 days S's first tree crosses no true line
(`vote_pool.jsonl`). Line generation then adds a compromise across both cabinets, and the compromise blocks both. From
the truth less both cabinet lines, the root's best single new line is a 51-meter line across both. It gains 15.4,
more than the 31-meter cabinet line alone (11.5) or the 22-meter one alone (8.1). The two cabinet lines together gain
35.0 (`diagnostics/m2p1_sibling_check.txt`). They pay more together than apart (the draft's Remark 1), and a
one-line-at-a-time search cannot see that.

**Repairs tested on the server (REVIEW section 9).**
- SP (two sibling lines per node MIQP, `Settings.node_pairs`): changes nothing. Within 60 s the two-line node MIQP
  never beat the single line. Not adopted.
- A second start from the tree's bottom lines: worse (the root then has about 40 children). Not adopted.
- X240 (S with 240 s per node MIQP instead of 60 s): M2p_1 goes from 21 to 43 of 74 right paths and from +0.32 to
  -4.53 against the truth, within 0.37 of the best known tree, with one of the two cabinet lines exact. M2p_0 is
  unchanged. It costs 3 minutes more on M2p_1.

**Wait for the node MIQP to converge (the user, 2026-12-03).** 240 s may not be enough: give the node MIQP time to
converge, above all on the hard cases. Arm XC is S with a limit of 3600 s on every node MIQP (line generation, swaps,
the root swap, and the certificate's flip test). Gurobi stops as soon as it proves the optimum, so the limit binds only
where the solve is hard. Every row now stores each node MIQP's children, seconds, status and gap (`node_solves`), so
the paper can say which solves converged. On the server (2026-12-03, 01:50 UTC):
- `node_converge_check.py`: the root node MIQP of the hard side-by-side cases, given an hour, with Gurobi's log;
- XC on the 8 side-by-side evaluations of seeds 81 and 83 (4 failed with S), end to end.

The 60 s runs of E2, E4 and E5 were stopped (their rows are kept and can resume): with a new node MIQP limit their base
changes. Once XC's cost and effect are known, the proposed limit is fixed and E1 (where trees change), E2, E4 and E5
run with it.

## 4. Experiments

### E1. Identification (Algorithm 1): the main table

- Arms: the nine builders as they are (and with the decided step, `builder_decided.py`); SB, the fair basic (S
  without the node MIQP); the proposed arm (S, or SP if adopted).
- Cases: 48 development evaluations (seeds 81-83), then 24 confirmation evaluations.
- Table: per set (A, M) and pooled. Prediction 1: proposed finds more cabinet lines than basic and than every
  builder (sign test).
- Machine: server. About 1 hour per arm and seed set with 14 workers.

### E2. Ablations of Algorithm 1 (one part off at a time)

On the 48 development evaluations, each row against the proposed arm:

| arm | what is off or changed | settings |
| --- | --- | --- |
| SB | the node MIQP: nodes wider than 9 children skipped (the basic) | `wide_node_miqp=False` |
| SG | the node MIQP replaced by a greedy union search (labelled ablation: what exactness adds) | `wide_node_greedy=True` |
| S | the pair search (if SP is adopted) | `node_pairs=False` |
| S1, S4 | the vote pool: lines with 1 or more votes, or 4 or more, instead of 3 | `first_votes` |
| SF | the first tree's MIQP: local search only | `first_seconds` near 0 |
| SN | the selection after line generation | new switch `select` |
| SW | the swaps | `node_swap=False` |
| SE | the end steps (root swap, polish, prune) | new switch `end_steps` |
| SD | the decided step | new switch `decided_step` |
| S0 | the wide-node price (gamma = 0) | `node_gamma=0` |
| S15, S240 | node MIQP limit 15 s or 240 s instead of 60 s | `node_seconds` |
| S2 | the one-meter polish and prune inside every pass | `loop_prune=True` |

The margin m (2.3, 4.6, 6.9) is done offline from the stored trees and certificate gaps, with no new runs.
Machine: server, about 1 hour per arm (13 arms, about 13 hours).

### E3. Robustness: data, noise, cables

On seeds 81-82 (32 evaluations per setting), proposed and SB, builders in every row:
- days of data: 2, 4, 6, 8 (`--days`). More than 8 is not possible: the EDP profiles hold 481 hours and the latest
  case start is hour 264;
- voltage noise: 0.5, 1, 2 and 4 times the base (`--v-noise`, base 5e-4);
- cabinet cable resistance: 0.5 and 2 times the base of 0.0025 ohm (`--cable-scale`).

The output is a figure of right paths and cabinet lines found against each factor, with the certificate share.
Machine: server, about 6 hours.

### E4. Probing at equal data (Algorithm 2)

- Rungs: 8 + 0 (passive) and 7 + 1 (the frozen day: combined, stakes and end climb), on seeds 81-83 with the proposed
  arm inside the days. Prediction 2: 7 + 1 certifies more cabinet lines than 8 + 0 (sign test).
- Ablations of the day on seeds 81-82: stakes off, end climb off, and 6 + 2 as a stress rung.
- Table: right paths, behind cabinets, cabinet lines certified, verified share, cost (CNY), minutes.
- Machine: server, about 7 hours for the main rungs and 6 for the ablations.

### E5. The unmetered load

- E8 on seed 82: 36 twins (A1, M1, A2p; cabinet bus, lateral end, board; 5% and 10%). Server, about 1 hour.
- Share sweep on seed 81: 2% and 20%. Server, about 1 hour.
- Unmetered generation twins (-5%, -10%), which need a generation kind of hidden load. This PC first, then the
  server.
- How often a copy line wins by chance: noise redraws on the 36 seed-81 twins, to set the place margin. This PC,
  about 3 hours.
- Probing with a load: 7 + 1 on 6 twins. Server, about 1 hour.

### E6. Solver and certificate statistics (no new runs)

From every row: node MIQP calls by number of children, the share proved, solve times, passes per case, minutes per
case, and certificate gaps. Script on this PC.

### Optional, not scheduled

- **Scale.** Layouts with twice the children per cabinet (24-30) and about 150 meters, to show the node MIQP's time
  and proof rate where enumeration is out of reach. Needs new layouts in `main_cases.MAIN`.
- **Real network shapes.** The revised method on the EU LV test feeders (the earlier whole-network result, 81% of
  near-root lines against 17-38% for the builders) as a check outside the synthetic layouts. Needs the old runner
  checked against the revised Algorithm 1.

### E7. Registered confirmation (seeds 91-92)

When development is frozen: update `CONFIRM` and `PREDICTIONS` for the proposed arm, SB and the frozen day, and
commit them before any run. It needs the user's go-ahead. Server, about 4 hours.

## 5. Order of work

| phase | server (16 cores) | this PC | gate to the next phase |
| --- | --- | --- | --- |
| 0 (running 2026-12-02) | SB on seed 81; S and SB on seeds 82-83 (14 workers); the M2p repair test, SP and X240 (2) | M2p_1 diagnosis; E5 copy calibration; the shortlist check | the M2p test |
| 1-2 (queued behind phase 0, `~/runs/queue_ablation.sh`) | E2 ablations on 81-83 (9 workers: XG, XW, X240 / X1, XF / XN, XE / X0, X4, X15); E4 8 + 0 against 7 + 1 on 81-83 from the stored S trees (3); E5 E8 on seed 82 and pv twins on seed 81 (2) | E6 report; margin check; notes | E1, E2, E4 tables complete on 81-83 |
| 2b (if SP is adopted) | SP on all 16 seed-81 cases, then 82-83; E4 again on the side-by-side cases (A2p, M2p) | | the proposed arm fixed |
| 3 | E3 sweeps; E4 ablations of the day | standalone code regenerated and checked | development frozen |
| 4 | E7 confirmation (after the user's go-ahead) | paper tables and figures | done |

About 300 core-hours in all: roughly 20 hours of the 16-core server. This PC has 8 cores and 13.6 GB: at most
about 4 workers on the 68-74 meter cases.

## 6. Code

Done on 2026-12-02: the ablation switches `select`, `end_steps`, `decided_step` and the arms X* (ablation base
`main_cases.ABLATION_BASE`); `--days`, `--v-noise`, `--cable-scale`; certificate gaps and the passes' trace in the
rows; the hidden kind `pv` and `--hidden-kind`; `run_stats.py` (E6); `load_copy_calibration.py` (E5).

Still needed: the m-sensitivity script (decided step and certificate at 2.3 and 6.9, from the stored trees and gaps);
the standalone code regenerated (`make_topo.py`, `check_equivalence.py`) once the proposed arm is fixed.
