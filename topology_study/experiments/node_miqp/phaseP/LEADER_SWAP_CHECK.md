# The previous leader's root swap on fixed day data: VAL, VAS and VAS-M (48 VAS day ends, seeds 81-83, 5 + 1)

Rebuilt day data: the new tree's and the refined leader's H match the logged values (within 0.01) and VAS's final tree is the logged one in 48 of 48 cases. m = [4.6]; the leader's polish margin [4.6].

The root swap changed the previous leader in 5 of 48 cases.

| case | H original leader | H swapped leader | fall in H | reaches m? | H new tree | new tree beats original by | swapped = new tree? | VAL's polish moves |
| --- | ---: | ---: | ---: | --- | ---: | ---: | --- | ---: |
| A2p_1 s81 | 5434.520 | 5431.439 | 3.081 | no | 5431.439 | 3.081 | yes | 0 |
| M2p_1 s81 | 5436.176 | 5435.681 | 0.495 | no | 5435.681 | 0.495 | yes | 0 |
| M1_1 s83 | 3826.572 | 3826.249 | 0.323 | no | 3826.249 | 0.323 | yes | 0 |
| M1_0 s82 | 3720.168 | 3717.075 | 3.093 | no | 3717.075 | 3.093 | yes | 0 |
| M2p_0 s83 | 5365.614 | 5362.093 | 3.521 | no | 5361.592 | 4.022 | no | 0 |

The day's final tree in these cases (MAST: meters kept of all; cabinet lines exact of the case's):

| case | VAL: MAST | VAL: cabinet lines | VAL: false lines | VAS: MAST | VAS: cabinet lines | VAS: false lines | VAS-M: MAST | VAS-M: cabinet lines | VAS-M: false lines |
| --- | --- | --- | ---: | --- | --- | ---: | --- | --- | ---: |
| A2p_1 s81 | 73 / 74 | 1 of 2 | 1 | 74 / 74 | 2 of 2 | 0 | 73 / 74 | 1 of 2 | 1 |
| M2p_1 s81 | 73 / 74 | 1 of 2 | 1 | 74 / 74 | 2 of 2 | 0 | 73 / 74 | 1 of 2 | 1 |
| M1_1 s83 | 52 / 52 | 1 of 1 | 0 | 51 / 52 | 0 of 1 | 1 | 52 / 52 | 1 of 1 | 0 |
| M1_0 s82 | 51 / 52 | 0 of 1 | 1 | 52 / 52 | 1 of 1 | 0 | 51 / 52 | 0 of 1 | 1 |
| M2p_0 s83 | 69 / 74 | 0 of 2 | 2 | 73 / 74 | 0 of 2 | 2 | 69 / 74 | 0 of 2 | 2 |

All 48 cases (only the 5 above differ between the rules):

| rule | MAST % (kept / meters) | right paths % | behind cabinets % | cabinet lines exact | false lines | exact trees |
| --- | --- | ---: | ---: | --- | ---: | ---: |
| VAL | 99.13 (2962 / 2988) | 90.5 | 83.2 | 51 of 60 | 10 | 38 |
| VAS | 99.33 (2968 / 2988) | 92.7 | 87.0 | 53 of 60 | 8 | 40 |
| VAS-M | 99.13 (2962 / 2988) | 90.5 | 83.2 | 51 of 60 | 10 | 38 |

## How it was made

- Rows: phase O's follow-up (O4), `phaseO/o_x5_VAS_s81.jsonl` and `phaseO/o_x5_VAS_s8283.jsonl`, the 48 VAS day ends
  at 5 + 1 (seeds 81-83).
- Fixed per case: the full day's data, rebuilt from VAS's own logged hourly orders as `probed_baselines.probed_data`
  rebuilds a rung (the world each row ran in); the previous leader going into the day's end
  (`end_trace.prev.before`); the new tree (`end_trace.new.final`). The rebuild reproduces the logged H of the new tree
  and of the refined leader within 0.001, and VAS's final tree is the logged one in 48 of 48.
- The rules, on the same model, leader and new tree:
  - VAL: the leader refined by the polish at m alone.
  - VAS: as logged, the leader's root swap (kept when H falls at all), then the polish at m.
  - VAS-M: the root swap's change kept only when H falls by at least m from the original leader, else VAL's leader.
  - Each then keeps the refined leader unless the new tree beats it by m.
- No new solve: VAS's swapped leaders are the logged ones. Solver: all 48 of the leader's root-swap node MIQPs ended
  proved (status 2).
- The table generator stays in the owner's scratchpad (`leader_fixed.py`, `leader_report.py`).

## Reading

- The root swap changed the leader in 5 of 48 day ends. In all 5 the fall in H was below m (0.32 to 3.52 against
  4.6), so VAS-M = VAL in 48 of 48: under one decision principle the leader's root swap changes nothing here, and its
  node MIQP (up to 240 s a day end) is cost without effect.
- In 4 of the 5 the swapped leader is exactly the new tree that the keep rule had just refused (it beat the leader by
  less than m). In the fifth (M2p_0 s83) it is a near copy (H 0.50 above the new tree's).
- VAS's whole lead over VAL at 5 + 1 (+6 meters, 99.33 against 99.13% MAST; +2 cabinet lines, 53 against 51 of 60;
  -2 false lines; +2 exact trees) comes from these 5 changes below m: 4 right (A2p_1 s81, M2p_1 s81, M1_0 s82:
  +1 meter and +1 cabinet line each; M2p_0 s83: +4 meters), 1 wrong (M1_1 s83: -1 meter, the cabinet line lost).
- The same numbers came out of phase O's separately run days (VAL against VA: -6 meters, -2 cabinet lines), whose
  hours differed in 29 of 48 cases by solver noise; on fixed data the difference is exactly these 5 cases.
- At x + 0 nothing changes: the leader's steps act only at a probing day's end, so VAL, VAS and VAS-M give the same
  8 + 0, 6 + 0 and 5 + 0 trees.
