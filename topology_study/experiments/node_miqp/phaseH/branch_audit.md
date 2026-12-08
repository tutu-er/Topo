# Why some true branches are never found: the branch audit (2026-12-07)

The user (2026-12-07): "You should first investigate why some branches have not been searched, the cabinet lines,
the terminal lines, consider it", then "Think twice, and give me a comprehensive report then test".

Offline, on the trees the proposed arm (X240, Algorithm 1 at the tag freeze-20261206) delivered. The method, its rows
and every reported result are unchanged. E7's cases (seeds 91-92) are diagnosed here but never used to choose or tune
a change: any change is developed and tested on the development seeds only, seed 81 first (section 6).

Code: `diagnostics/branch_audit.py` (the census), `diagnostics/false_origin.py` (where the false lines come from, and
the meters lost by class), `diagnostics/near_copy_check.py` (missing lines with a false near copy). Rows and tables:
`phaseH/branch_audit_x0.jsonl` (x + 0 trees), `phaseH/branch_audit_x5.jsonl` (5-day starts and 5 + 1 end trees),
`phaseH/branch_audit_near_copy.jsonl`, `phaseH/branch_audit.txt` (every table).

## 1. The answer in short

- **After one probing day, no tree has a search failure.** 288 delivered trees (E7 96, seeds 81-83 192). The meters
  lost (n - MAST meters), each tree by the worst class among its missing lines:

  | trees | meters lost | search: a tree better by m or more under the method's own rules exists | margin: better by less than m | data or price only |
  | --- | ---: | ---: | ---: | ---: |
  | E7 5-day start (24) | 97 | 6 (1 tree) | 31 (2) | 60 (14) |
  | E7 5 + 1 end (24) | 19 | 0 | 0 | 19 (10) |
  | E7 6 + 0 (24) | 103 | 51 (4) | 25 (2) | 27 (11) |
  | E7 8 + 0 (24) | 20 | 0 | 1 (1) | 19 (11) |
  | seeds 81-83 5-day start (48) | 171 | 58 (7) | 10 (2) | 103 (26) |
  | seeds 81-83 5 + 1 end (48) | 18 | 0 | 3 (1) | 15 (7) |
  | seeds 81-83 6 + 0 (48) | 71 | 0 | 15 (3) | 56 (21) |
  | seeds 81-83 8 + 0 (48) | 45 | 28 (1: M2p_1 s81) | 0 | 17 (11) |

  The search failures sit in trees made from passive data alone (5 or 6 days, and one 8-day case). At 5 + 1, the
  method's deliverable, every remaining error is data or margin.
- **Cabinet lines are where the search fails.** All 76 missing cabinet lines (32 at x + 0, 44 in the rungs) have 0
  builder votes, and most are crossed or held by a false line. The side-by-side cabinet trap (M2p, A2p) is 114 of the
  143 search meters.
- **Terminal lines are a data limit.** Of the 75 missing at x + 0, 54 are open (no false line in their way), so line
  generation evaluates them at every pass, and the method's own rules reject them: no gain on the data (22), below m
  (21), or the wide-node price (11). 34 of the 75 even stood in the vote pool. The probing day recovers most of them:
  E7 31 missing at the 5-day start and 8 after the day; seeds 81-83 57 and 5.
- **Two search mechanisms** (section 3): (1) the compromise line, one line at a time at the root, across two
  side-by-side cabinets, after which neither cabinet line can be generated and the two-line node MIQP that could
  propose both does not converge; (2) a false line across two true sibling lines (a merge, 17 meters) or a true line
  with one home of a sibling (7), which one-line moves cannot split. A third, smaller one: the end steps open a move
  that no pass follows (5).
- **What to change, ranked** (section 5): EP (passes after the end steps), RS (an exact re-selection over a pool with
  crossing lines, whose two-line proposals split merges), and for the cabinet trap a two-line proposal that works at
  the root. Tests T1 and T2 are running on seed 81 (section 6).

## 2. What the audit does

Trees: the proposed arm's delivered trees in E7 (seeds 91-92: `phaseH/e7_{M,A}_{6d,8d,x5}`) and on the development
seeds (81: `G2/g1_6d_s81`, `H/d_8d_s81`, `G2/g1_x5_s81`; 82-83: `H/d_{6d,8d}_s8x`, `H/x5_s8x`), at 6 + 0, 8 + 0,
the 5-day start and 5 + 1 end. For every true line L missing from a delivered tree X, on the model X was made from:

- **kind**: cabinet (a root line of the case), terminal (no true line inside it: its children are homes), middle;
- **history**: the builders' votes for L (the vote pool takes 3 or more), and whether the passes ever added it,
  swapped it in, pruned it or left it undecided;
- **position**: blocked (a line of X crosses L, so line generation, which adds unions of a node's current children,
  can never propose L while that line stands), or L's node in X is a false line;
- **judged by the method's own end steps**: a move is applied to X, then prune (a line must raise H by its wide-node
  price 0.5 ln(2^c - c - 2) at a node of c > 9 children) and the decided step (m = 4.6), as at the end of
  Algorithm 1; g = H(X) - H(after them).
  - Open line (no false line in its way): the move is X + L. Classes: *no gain*, *stopped by the price* (prune drops
    L), *below m* (the decided step drops L), *missed* (L kept, g >= m), *missed, < m* (L kept, 0 < g < m).
  - A false line in its way: the joint move takes those false lines out and puts in every missing true line that
    meets them (closed under the same rule). Classes: *joint pays* (L kept, g >= m), *joint pays, < m*, *joint: L
    stopped by the price*, *joint: L below m*, *joint does not pay*.
- "Search" = missed or joint pays: a tree that the method's own objective and end steps prefer by m or more exists,
  and the search did not reach it. "Margin" = the same by less than m. The rest: the data (or the price) do not carry
  L at this depth.

Two limits, checked:
- The joint move uses the truth (it is an oracle). It shows that a better tree exists, not how to find it.
- An open line is judged by X + L. When X holds a false near copy of L (one or two homes off), the fixing move is the
  swap. `near_copy_check.py` applies it on all x + 0 trees: 17 such swaps, 16 lose on the data (-0.1 to -20.7), and
  the one that pays (+6.1) is inside the M2p_0 s92 trap. A home on the wrong side of a 0.0025 ohm cabinet cable is a
  data limit at these depths, as the E7 census found (A2p: the true place loses by 0.1-2.3).

## 3. Cabinet lines

Missing cabinet lines by class (search / margin / a false line in the way and the data reject the joint move / open
and the data reject L):

| | missing | search | margin | blocked, data | open, data |
| --- | ---: | ---: | ---: | ---: | ---: |
| E7 5-day start | 13 | 1 | 2 | 5 | 5 |
| E7 5 + 1 end | 5 | 0 | 0 | 2 | 3 |
| E7 6 + 0 | 13 | 5 | 2 | 2 | 4 |
| E7 8 + 0 | 4 | 0 | 1 | 0 | 3 |
| seeds 81-83 5-day start | 20 | 7 | 0 | 6 | 7 |
| seeds 81-83 5 + 1 end | 6 | 0 | 0 | 1 | 5 |
| seeds 81-83 6 + 0 | 11 | 0 | 5 | 3 | 3 |
| seeds 81-83 8 + 0 | 4 | 2 | 0 | 2 | 0 |

Why they are never proposed:
1. **No builder votes.** 76 of 76 missing cabinet lines have 0 of the nine builders' votes (the builders read voltage
   correlations; across a 0.0025 ohm cabinet cable the voltages barely differ). So no cabinet line is in the vote
   pool or the first tree; in the replayed cases the first tree misses both cabinet lines
   (`e7_end_steps_trace.txt`). A cabinet line can only come from line generation.
2. **One line at a time builds a compromise.** At the root, line generation adds the best single union of the root's
   children. With two cabinets side by side, that line takes most of both: on M2p_1 s81 (8 days) the best single line
   (51 meters) gains 15.4 against 11.5 and 8.1 for each cabinet alone, while both together gain 35
   (`diagnostics/m2p1_sibling_check.txt`). Every large false line at x + 0 has 0 votes and was built by the passes'
   line generation in pass 0 (directly, by a swap, or then shifted one or two homes by the end steps' polish;
   `false_origin.py`, table in `branch_audit.txt`).
3. **Once it stands, neither cabinet line can be generated.** Both cross it. The one-line swap replaces it by the
   best single union again (the compromise or a near copy). The pair swap (two lines in one solve) could propose both,
   but the two-line node MIQP at the root (20-25 children) does not converge: at 302 s it returned a pair worse than no
   line at all (`m2p1_sibling_check.txt`), and started from splits of the compromise it does not improve
   (`m2p1_pair_start_check.txt`). Rebuilding from the bottom lines is far worse (`m2p1_rebuild_check.txt`).
4. **A false line across two true siblings (a merge).** At the 5-day starts: seed 81 A2s2_0 (a 5-home line for the
   true 3- and 4-home lines, +8.1), seed 82 M0_0 (4 for 3 + 3, +11.2), seed 83 M0_0 (4 + 4 for 3 + 3 + 5, +11.3); at
   6 + 0 E7 M1_0 s92 (6 for 3 + 4, +4.8). One-line moves cannot split it; a two-line move at a narrow node can. A
   related kind: a true line plus one home of a sibling lateral (E7 M2s_0 s91's start: 37 for 36 + 3, +16.6; seed 81
   A2p_0's start: 23 for 22 + 4, +4.8).
5. **The end steps open moves that no pass follows.** The root swap and the one-meter polish run after the last pass.
   On E7 M2s_0 s91 6 + 0 the true 36-meter cabinet line gains +10.1 after the end steps but was never re-evaluated
   (class *missed*); on M2p_0 s92 6 + 0 the polish shifted the compromise by two homes, after which the swap to the
   true 31-meter cabinet line gains +5.5.

The trees where a better tree exists (meters lost; g of the joint move, or of X + L after the end steps):

| rows | case | depth | meters lost | g | class, mechanism |
| --- | --- | --- | ---: | ---: | --- |
| E7 | M2p_1 s92 | 6 + 0 | 26 | +11.9 | search, cabinet trap |
| E7 | M2p_0 s92 | 6 + 0 | 13 | +12.5, +22.4 | search, cabinet trap |
| E7 | M1_0 s92 | 6 + 0 | 7 | +4.8 | search, merge |
| E7 | M2s_0 s91 | 6 + 0 | 5 | +10.1 | search, opened by the end steps |
| E7 | M2s_0 s91 | 5-day start | 6 | +16.6 | search, a home across a lateral |
| E7 | M2p_1 s91 | 6 + 0 | 20 | +4.2 | margin, cabinet trap |
| E7 | M2p_1 s91 | 5-day start | 20 | +1.0 | margin, cabinet trap |
| E7 | M2p_0 s92 | 5-day start | 11 | +0.2 | margin, cabinet trap |
| E7 | M1_1 s92 | 6 + 0 | 5 | +3.2 | margin |
| E7 | M2p_1 s92 | 8 + 0 | 1 | +1.3 | margin, a home on the wrong side of a cabinet cable |
| s81 | M2p_1 | 8 + 0 | 28 | +28.9 | search, cabinet trap |
| s81 | M2p_1 | 5-day start | 26 | +14.9 | search, cabinet trap |
| s81 | A2s2_0 | 5-day start | 2 | +8.1 | search, merge |
| s81 | A2p_0 | 5-day start | 1 | +4.8 | search, a home across a lateral |
| s81 | M2p_1 | 6 + 0 | 7 | +4.1 | margin, cabinet trap |
| s81 | M2p_0 | 6 + 0 | 1 | +0.1 | margin, a home on the wrong side of a cabinet cable |
| s82 | A2p_1 | 5-day start | 17 | +12.7 | search, cabinet trap |
| s82 | M2p_1 | 5-day start | 4 | +9.6 | search, cabinet trap |
| s82 | M0_0 | 5-day start | 4 | +11.2 | search, merge |
| s82 | M0_1 | 5-day start | 7 | +1.9 | margin |
| s82 | A1_0 | 5-day start, 5 + 1 end | 3, 3 | +0.2, +1.3 | margin |
| s83 | M0_0 | 5-day start | 4 | +11.3 | search, merge |
| s83 | M2p_0 | 6 + 0 | 7 | +1.5 | margin, cabinet trap |

In meters, the cabinet trap is 114 of the 143 search meters; merges 17; a home across a lateral 7; the end steps' opening 5.
With more data the trap mostly goes, and one probing day
removes it in every case here (5 + 1: none), but seed 81's M2p_1 keeps it at 8 + 0 (the case of E3's open
question 1).

## 4. Terminal lines

| | missing | open: no gain | open: below m | open: price | blocked, data | margin | search |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| E7 5-day start | 31 | 9 | 9 | 2 | 9 | 1 | 1 |
| E7 5 + 1 end | 8 | 4 | 3 | 1 | 0 | 0 | 0 |
| E7 6 + 0 | 28 | 5 | 8 | 5 | 4 | 2 | 4 |
| E7 8 + 0 | 11 | 4 | 2 | 3 | 2 | 0 | 0 |
| seeds 81-83 5-day start | 57 | 5 | 24 | 5 | 15 | 2 | 6 |
| seeds 81-83 5 + 1 end | 5 | 1 | 1 | 0 | 1 | 2 | 0 |
| seeds 81-83 6 + 0 | 25 | 8 | 9 | 2 | 5 | 1 | 0 |
| seeds 81-83 8 + 0 | 11 | 5 | 3 | 1 | 3 | 0 | 0 |

- They are searched. An open terminal line is a union of its node's children; at a node of 9 or fewer children every
  union is fitted at every pass, and at a wider node the node MIQP finds the best union with a bound. At x + 0, 34 of
  the 75 were in the vote pool (3 or more builder votes) and 30 were a line at some step (added, swapped in, pruned
  or left undecided). The method's rules then reject them because the data do not carry them at this depth: 3- and
  4-home laterals with cable r 0.03-0.05 ohm, gaining less than 0, less than m, or less than the wide-node price at a
  flat root of 17-23 children (M0, N0 cases).
- The search failures among them are lines inside a cabinet trap or a merge (they come back with the joint move).
- The probing day is the remedy the method already has: missing terminal lines fall from 31 to 8 (E7) and from 57 to
  5 (seeds 81-83) between the 5-day start and the 5 + 1 end.

## 5. What could change, ranked

Each is a change of Algorithm 1, so a new version (section 7). The audit and the E7 search check
(`e7_search_check.txt`) give what each could recover at most; the tests (section 6) measure it on seed 81.

| | change | what it addresses | cost per case | risk |
| --- | --- | --- | --- | --- |
| 1 | **EP: whole passes after the end steps** (line generation and the selection, the swaps, until a pass changes nothing; then the end steps again; at most 3 rounds) | the end steps' openings: E7 M2s_0 s91 6 + 0 (+10.1), M2p_0 s92's 31-meter swap (+5.5) and 5-meter line (+6.1) | one more pass loop, minutes | low: the method's own moves |
| 2 | **SW: the swap pass alone after the end steps** | a subset of EP | minutes | low; the user's rule: drop it if it has no effect |
| 3 | **RS: an exact re-selection over a pool with crossing lines** (the tree, the vote pool, the lines the passes made, and each line's drop-one lines: the best one or two lines at its parent with it taken out, by the two-line node MIQP), then the passes and the end steps | merges and a home across a lateral (24 search meters: two true lines for one false line, at nodes narrow enough for the two-line solve) | 10-40 min | the two-line solve at wide nodes (point 4) limits it |
| 4 | **A two-line proposal that works at the root** | the cabinet trap (114 of the 143 search meters) | (a) 2-8 more root solves per pass; (b) about 1 h per root solve | (a) d is a new setting; (b) may still not converge |
| - | not proposed: a lower wide-node price or m | would add the open data-limited lines, and false lines with them | | the margin guards against false lines |
| - | not proposed: greedy moves | the standing rule | | |

Point 4's two candidates: (a) diverse exact single lines: the one-line node MIQP with the compromise, and every line
found before, excluded together with every union within d children of it (one linear constraint each), so the next
lines differ from it by more than d children; all of them go into the exact selection, which can take both cabinet
lines; (b) more time and threads for the root's two-line node MIQP (on 64 vCPUs). A tighter two-line formulation is
research.

## 6. Tests (development seed 81 first)

- **T1 (running since 19:32 UTC, PC):** EP, SW and RS (`diagnostics/end_strategies.py`) on seed 81's 13 imperfect
  x + 0 trees (8 at 6 + 0, 5 at 8 + 0). Rows `phaseH/es_s81_imp.jsonl`. So far EP leaves M2p_0, M2p_1 and M2s_0 at
  6 + 0 unchanged (the first two are margin cases, the third is data).
- **T1b (running since 20:19 UTC, server):** the same on seed 81's 5-day start trees, the three search-failure starts
  first (M2p_1: cabinet trap; A2s2_0: merge; A2p_0), RS first, then every imperfect start and 5 + 1 end tree. Rows
  `~/runs/H/es_s81_rung.jsonl`.
- **T2 (running since 20:19 UTC, server):** the root's two-line proposal on M2p_1 s81 at 8 + 0 and 6 + 0
  (`diagnostics/root_pair_probe.py`): the two-line node MIQP at 240 s and 1 thread and at 960 s and 4 threads; the
  diverse single lines for d = 2 and 3; then the exact selection over all of them. Does any return both cabinet lines?
- **Decision rule, set before the runs:** MAST accuracy first, case by case against the delivered tree; then wrong and
  missing lines; then the meters lost against the truth after the decided step. A strategy that changes no tree's MAST
  on seed 81 is dropped. One that gains meters and loses none goes on to seeds 82-83 (where 4 search-failure starts
  wait: s82 A2p_1, M2p_1, M0_0; s83 M0_0). One that loses meters on any case is reported and goes no further without
  the user's word. E7's cases are never used.
- **Results (2026-12-08; details in EXPERIMENTS.md, "Seeds 82-83, the day-end trees and the split question"):** SW
  and T2 dropped on seed 81. SP: 3 gains on passive trees (M2p_1 s81 8 + 0 46 -> 69 and start 48 -> 66, A2p_1 s82
  start 57 -> 74), no tree worse in any test. RS and EP: gains on starts with losses where the 5-day data prefer a
  wrong tree; on the 48 day-end trees of seeds 81-83 RS +9 and EP +6 meters, no loss, no perfect tree changed. The
  split pair as a probing question: no gain on the 16 seed-81 rungs, one run-dependent loss (M2p_1); not adopted.

## 7. What adopting a change would mean

- A changed search is a new Algorithm 1: developed on seeds 81-83, frozen again (a new tag), and tested on new seeds
  (for example 93-94), since E7's seeds have now been examined.
- The gain is where the method reports least. At 5 + 1, the method's deliverable, no tree has a search failure (E7 and
  seeds 81-83), and E7 8 + 0 has none. The losses sit in the passive trees: 5-day starts (E7 6 meters, seeds 58),
  6 + 0 (E7 51) and seed 81's 8 + 0 M2p_1 (28). A better start tree could still change what the probing day asks, so
  5 + 1 is not certain to stay as it is. So the choice is between reporting the frozen version with this audit as its
  known limit (search fails only on passive data, in the cabinet trap and merges), or a new version with new runs.
  Phase H's remaining stage-4 groups run the frozen version; they stay valid for it either way.
- Compute: the server is at 32 vCPUs (phase H's queue fills 30 of them; T1b and T2 use the rest). The resize to 64
  waits for the AWS login on this PC (`aws login`; the CLI says the session has expired).
