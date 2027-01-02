# Equivalence of the three codes

Two checks. `trace.py` and `compare.py` run one probing day with DUAL by three codes from the same stored start tree and compare
every step at full precision. `stored.py` takes the days that the server ran, and checks the package against them.

## One day, three codes

| code | what runs |
| --- | --- |
| `study` | the code that made the stored results, as it ran them: `day_replay.py --arm VAL0` with the adopted settings, then `leader_fixed.py --dual --loop-arm WG --dual-limits WGT --certs --whole-tree` |
| `ptid.prop` | the production package |
| `prop` | the standalone copy, with only its own directory on the path |

```
python -B trace.py study     ROWS.jsonl main_edp_dev_A1_0_n52_s81 a.json          # 20 minutes (A1_0) to 2 hours or more (M2p_1)
python -B trace.py ptid.prop ROWS.jsonl main_edp_dev_A1_0_n52_s81 b.json
python -B trace.py prop      ROWS.jsonl main_edp_dev_A1_0_n52_s81 c.json          # from standalone/, PYTHONPATH=.
python -B compare.py a.json b.json
```

ROWS: the start rows of the adopted runs (`from.jsonl` of a job in the run archive, not in the repository): the five-day tree
that Algorithm 1 found. `--start` compares Algorithm 1 on the five days. `--method NOORD`, or `RAND-H`, `RAND-F`, `EXC` with
`--plan` (the `plan` field of PROP's trace), compares the other days.

**What is compared,** for each hour: the noise, gamma, eta and the line price; the leader, every score, every question's tree,
target and kappa; the offers made and the offers kept; the weights; the order, its objective, bound and status; its cost, the predicted
evidence, the settled money, the energy, the devices' states and the change that the meters see (a digest of all bits). For the
day: the readings before and after, the cap, the leader and its name. For DUAL: both starts, every pass of both searches, both
scores, the choice and the tree. Then the accuracy counts and every certificate.

Equal means equal to the last bit. The study's log says a few things in less detail (the energy to 4 decimals, the number of a
pass's new lines and not the lines, the gaps at the end to 0.01), and there both sides are compared in that detail; the list
is at the top of `compare.py`. The traces of the three codes carry a digest of the source that made them.

**Why it is deterministic.** In both codes a solve with a time limit stops after a fixed amount of Gurobi work instead
(`--work`, 10 units, about 10 s), and every clock stands still. In production the limits are seconds. Where a limit binds, two
computers, or one computer under a different load, can return different trees from the same code; that is a property of the time
limits, and the same for all three codes. The order of the hour has such a limit too (20 s, or 1% of its bound).

These are checks of equality, not results: the work limit differs from production, so their trees are not the stored ones.

**Done on 2027-01-01** (seed 81, the stored five-day start trees, 24 hours and DUAL, every field identical):

| Case | Method | Codes | What the day exercises |
| --- | --- | --- | --- |
| A1_0 (homes) | PROP | study, `ptid.prop`, `prop` | 50 orders in 10 hours; DUAL takes the new path |
| M1_0 (microgrids) | PROP | study, `ptid.prop`, `prop` | 67 orders in 24 hours, batteries, questions built 5 times; DUAL takes the new path, the two searches end apart |
| M2p_1 (microgrids, 74 customers, two cabinets) | PROP | study, `ptid.prop`, `prop` | 86 orders in 24 hours, 7,401 offers, questions built 6 times; DUAL takes the new path |
| A1_1 (homes) | PROP | study, `ptid.prop`, `prop` (2027-01-02) | 144 orders in 17 hours; DUAL takes the leader's path: H 3734.69550005103 from new trees, 3729.1096814848775 from the leader |
| A1_0 | NOORD, RAND-H, RAND-F, EXC | study, `ptid.prop` | the other methods |
| A1_0, M2p_1 | Algorithm 1 on five days | study, `ptid.prop` | 2 passes and 17 lines; 3 passes and 26 lines |

## The stored days

```
python -B stored.py GROUP_DIR [GROUP_DIR ...] --workers 2 [--match new_A1] [--search]
```

For each stored day the package draws the case again, offers its menus, delivers the stored orders, reads the meters, builds the
model and scores both of DUAL's stored trees. Compared with the server's record: every order is one of the offers, the
committed and settled money, the energy, the cap, eta, the line price, both scores, DUAL's choice, the accuracy. No search is run,
so the time limits play no part. `--search` also runs DUAL's two searches with the production limits; every node MIQP of
the stored days was proved, so their trees are the stored ones on any computer (5 to 40 minutes a day).
