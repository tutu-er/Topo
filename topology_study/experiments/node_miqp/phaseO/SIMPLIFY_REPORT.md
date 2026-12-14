# Phase O report: can XD be simpler?

Written 2026-12-14 after the last row (queue `phaseO/phaseO.sh`, code `exp/xd_simplify_20261214` at 49e9c13; launched
03:50 UTC, all 58 run groups exit 0, the wrong-certificate check done 16:37 UTC; rows copied, checksums equal). The
reading and the screen were recorded in EXPERIMENTS.md ("Phase O") before any row. XD stays frozen (freeze-20261213)
as the reference. Nothing is adopted and no confirmation starts until the user has reviewed this. Seeds 93-94 untouched.

## The answer in short

- **By the recorded reading, two variants are comparable to XD: VR and VA.** The rule prefers the one with more steps
  removed, so it points to **VA**. VA drops the final root swap and the final prune where a **new tree** is finished.
  - Algorithm 1's tree (8 + 0, 6 + 0) and a rung's start (5 + 0) become: search, single-meter polish, certificate.
  - At a probing day's end, the previous leader is still refined as in XD.
- **On new trees the two steps do nothing useful.** The root swap changed none of XD's 144 new trees (48 cases at
  each of 8 + 0, 6 + 0 and 5 + 0). Prune cut 8 lines, net -6 meters, no cabinet line.
- **The root swap in the previous leader's refinement is needed.**
  - VA and VAL differ only there. They enter the day end with the same leader in 48 of 48 cases, and their final
    trees differ in 5.
  - In 4 of the 5 the leader's root swap found the cabinet line; in 1 it lost one. Net +6 meters, +3 cabinet lines.
  - All 48 of those root-swap MIQPs were proved.
- **The rest is needed, or works as a substitute that fails when tested alone:**
  - pass swaps: B, C and WR fail;
  - re-selection: NR fails;
  - removing the leader's steps too: VAL and VNRL fail.
- **Reliability:** 0 wrong certificates in the full check, at every point, for every arm.
- **Computation:** VA saves about 3% of the time per tree, the root swap's node MIQP, 20-25 s a tree. So the gain is
  a shorter algorithm, not speed.

## The variants at a glance (seeds 81-83, 48 cases a point, 2988 meters; MAST accuracy first)

| arm | removed | 8 + 0 MAST % (net vs XD, better / worse) | 6 + 0 | 5 + 0 | 5 + 1 | cabinet lines 8+0 / 6+0 / 5+0 / 5+1 | verdict |
| --- | --- | --- | --- | --- | --- | --- | --- |
| XD | (reference) | 98.6 | 98.3 | 96.0 | 99.3 | 56 / 49 / 40 / 53 | - |
| VR | final root swap | 98.6 (+0, 0/0) | 98.3 (+0, 0/0) | 96.0 (+0, 0/0) | 99.2 (-4, 0/1) | 56 / 49 / 40 / 53 | comparable |
| VP | final prune | 98.7 (+4, 2/0) | 98.4 (+2, 1/0) | 96.0 (+0, 4/1) | 99.2 (-4, 0/1) | 56 / 49 / 40 / 53 | fails one criterion: 3 more search-stopped trees at 5 + 1 (load, see below) |
| **VA** | final root swap and prune | 98.7 (+4, 2/0) | 98.4 (+2, 1/0) | 96.0 (+0, 4/1) | 99.3 (+0, 0/0) | 56 / 49 / 40 / 54 | **comparable; the simplest** |
| VAL | as VA, also the leader's | = VA | = VA | = VA | 99.1 (-6, 1/4) | 56 / 49 / 40 / 51 | not comparable (5 + 1) |
| VNR | re-selection, final root swap | 98.3 (-9, 0/1) | 98.4 (+3, 1/2) | 96.4 (+12, 5/0) | 99.2 (-5, 0/2) | 56 / 48 / 40 / 52 | not comparable (behind cabinets -2.2 pt at 6 + 0; paths, behind cabinets at 5 + 1) |
| VNRL | as VNR, also the leader's | = VNR | = VNR | = VNR | 99.1 (-6, 1/4) | 56 / 48 / 40 / 51 | not comparable |
| VB | pass swaps, final prune | 98.6 (+1, 2/1) | - | 95.3 (-21, 6/6) | - | 55 / - / 38 / - | not comparable (screen) |
| VC | pass swaps, final root swap and prune | 98.6 (+1, 2/1) | - | 94.9 (-32, 6/8) | - | 54 / - / 36 / - | not comparable (screen) |
| VWR | pass swaps, final root swap | 98.5 (-3, 0/1) | - | 95.2 (-24, 4/7) | - | 54 / - / 36 / - | not comparable (screen) |
| XDN | re-selection | 98.2 (-12, 0/2) | 98.5 (+5, 1/0) | 96.2 (+6, 3/0) | - | 55 / 49 / 40 / - | search reference |
| XDW | pass swaps | 98.5 (-3, 0/1) | - | 95.4 (-16, 5/5) | - | 55 / - / 38 / - | search reference |
| XDG | greedy at wide nodes | 98.6 (+0, 1/1) | 91.7 (-199, 0/6) | 92.1 (-115, 5/9) | 99.4 (+2, 3/2) | 54 / 44 / 41 / 54 | labelled baseline; fails badly at 6 + 0 and 5 + 0 |

At 5 + 1 against its own 6 + 0 (better / worse): XD 14 / 1, VR 14 / 1, VP 13 / 1, VA 13 / 1, VAL 14 / 2, VNR 14 / 2,
VNRL 15 / 3, XDG 17 / 0. Exact trees, right paths, behind cabinets, false lines, certificates, minutes and the solver
check are in section 1; each criterion at each point in section 2.

## Reading the differences: what is noise and what is a step

- **The noise floor.** XD here reproduces phases N and M exactly at 8 + 0 and 6 + 0 (48 of 48 trees). At 5 + 0, 46 of
  48 trees are identical (+8 meters); at 5 + 1, 47 of 48 (-2). The stopped node MIQPs of the search move a few trees.
  At 5 + 1 the probing hours also depend on time-limited solves: the questions asked, and hence the day's data.
- **XD, VR, VP, VA at 5 + 1** enter the day end with the same leader in 48 of 48 cases. Their finals differ in one
  case, M2p_0 s83 (73, 69, 69 and 73 meters). The arms' H values there differ, which shows different probing data:
  noise in the hours, not an end step.
- **VA against VAL** shows the leader's root swap at work on the same leader. So does VNR against VNRL (3 cases: +1,
  +1, -1).
- **Load.** The 5 + 1 days of XD and XDG ran before the picker; the variants' days ran later, all together.
  - Their day-end solves took about 40% longer per solve. Generation MIQPs stopped 15-18 times against XD's 10.
  - So minutes and stopped trees at 5 + 1 are not comparable with XD's. VP's failing criterion (11 stopped trees
    against XD's 8, limit +2) sits in the day-end search, which VP does not change. VA has +2 (at the limit).
  - Reported as measured; the rule makes VP not comparable.

## Each step: what it did, and why it stays or can go

What each step did is measured inside one run: the tree before and after it, on the same data (section 5b).

| step | where | what it did here | verdict |
| --- | --- | --- | --- |
| node generation with the wide-node price | search | phase N: the vote pool holds 0 of 60 cabinet lines without it; without the price, 8 false wide lines | needed (phase N) |
| re-selection (tree MIQP) | search | XDN and VNR fail. Without it, false lines of 40-45 meters reach the end steps. Prune then cuts 19-25 false lines (+126 to +172 meters at 8 + 0), and with prune it still loses behind cabinets at 6 + 0 and 5 + 1 | needed |
| pass swaps | search | B, C and WR fail at 5 + 0 (-21 to -32 meters, -2 to -4 cabinet lines); C and WR also at 8 + 0 (-2 cabinet lines). The root swap makes up only part of it (+1 cabinet line at 8 + 0, +2 at 5 + 0); prune none | needed |
| single-meter polish | new tree | the only end step that changed XD's new trees: +5 meters / +8 cabinet lines at 8 + 0, +11 / +5 at 6 + 0, +21 / +10 at 5 + 0, never worse | needed (and phase N: exact cabinet lines) |
| root swap | new tree | changed 0 of XD's 144 new trees; VR = XD tree for tree at 8 + 0, 6 + 0 and 5 + 0 | **can go** (VR, VA) |
| prune | new tree | cut 2, 1 and 5 lines at 8 + 0, 6 + 0, 5 + 0: net -4, -2, 0 meters, no cabinet line (small true lines; and 2 false lines at 5 + 0) | **can go** (VA) |
| root swap | previous leader (probing) | VA vs VAL: same leader, 5 finals differ; 4 cabinet lines found, 1 lost; net +6 meters, +3 cabinet lines; 48 of 48 proved | needed |
| prune | previous leader (probing) | cut 1 line in VA's 48 days (-2 meters), 0 in XD's; never helped | kept in VA; not tested alone (see below) |
| polish at m | previous leader (probing) | moved no meter in any arm's 48 days | kept (the user: polish unchanged) |
| certificate | output | 0 wrong of every false cabinet line tested | needed |

## How the steps make up for each other

- **Root swap and pass swaps:** with pass swaps on, the root swap never changes a tree. With them off it changes 3 trees at 8 + 0
  (each adding the cabinet line) and 9 at 5 + 0 (each taking out a false line, 2 adding a true one). It cannot
  replace them: B, which keeps it, still fails.
- **Root swap and polish:** on M1_1 s81 (and others), without the root swap the polish moves one meter and reaches the
  same tree (C, WR: polish alone +13 meters / +12 cabinet lines at 8 + 0 against XDW's +13 / +13).
- **Root swap, prune and re-selection:** without re-selection, the root swap removes big false lines (XDN: 6 trees at
  8 + 0, 5 of them taking out a false line). With the root swap off as well, prune takes them instead (VNR's prune +172 meters against XDN's +126). Both
  end steps stand in for re-selection, but only partly: NR fails.
- **New tree and previous leader:** at a probing day's end the leader is kept in 45-46 of 48 days. So the leader's
  refinement, not the new tree's end steps, sets the 5 + 1 tree. That is why the root swap is worth keeping there,
  and only there.

## Not tested, and what it would take

- **The leader's prune and polish.** In the leader's refinement only the root swap did any work here. A further form,
  "VA, the leader refined by the root swap alone", was not an arm. It would need one more 5 + 1 run on seeds 81-83
  from VA's starts: 48 probing days, about 2-3 h on the server.
- **Wrong certificates at 5 + 0 for XDW's group and XDN.** The full check reads only rungs with a probing day, and
  these were not carried to 5 + 1. Their rows' own fields show 0. They are not candidates.

## What is the user's to decide

- **The method.** Adopt VA as a new version (it needs its own freeze and amendment before any seed 93-94 run), or keep
  XD.
- **One more test.** Whether to run the one further test above first.
- **The confirmation.** Phase N's `PART=rest` stays on hold either way until the method is settled.

---

# The tables (generated by the scratchpad's phaseO_report.py from the rows in this folder)

# Phase O: can XD be simpler? Results (seeds 81-83, 48 cases a point)

MAST accuracy = meters kept in the root-preserving MAST with the truth / meters (pooled; A = homes, M = microgrid PCCs). 'vs XD' counts cases where the arm keeps more / fewer / the same meters than XD; p (worse) is the one-sided sign test that the arm is worse. Exact tree = the whole tree equals the truth. False lines = lines not in the truth. Minutes include the shared search (end-step branches reuse their group's search). A search-stopped tree had a tree or node MIQP of the search or the root swap stopped at its limit. Node MIQPs = node MIQPs of the search and the root swap (the certificate apart). 5 + 1 = the tree after one probing day from the 5 + 0 start; its minutes are the day's.

## 1. The four points

### 8 + 0

| arm | removed from XD | cases | MAST acc. A / M / all % | vs XD: kept meters net | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) | minutes mean / max | search-stopped trees | node MIQPs |
| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: |
| XD | (the reference) | 48 | 99.8 / 97.4 / 98.6 | - | - | - | 37 | 95.4 | 92.5 | 56 / 60 | 6 | 27 | 0 | 13.1 / 54.9 | 6 | 1393 |
| VR | final root swap | 48 | 99.8 / 97.4 / 98.6 | +0 | 0 / 0 / 48 | 1 | 37 | 95.4 | 92.5 | 56 / 60 | 6 | 27 | 0 | 12.7 / 50.9 | 6 | 1345 |
| VP | final prune | 48 | 99.9 / 97.5 / 98.7 | +4 | 2 / 0 / 46 | 1 | 38 | 95.5 | 92.5 | 56 / 60 | 6 | 27 | 0 | 13.1 / 54.8 | 6 | 1393 |
| VA | final root swap and prune | 48 | 99.9 / 97.5 / 98.7 | +4 | 2 / 0 / 46 | 1 | 38 | 95.5 | 92.5 | 56 / 60 | 6 | 27 | 0 | 12.7 / 50.8 | 6 | 1345 |
| VNR | re-selection, final root swap | 48 | 99.8 / 96.8 / 98.3 | -9 | 0 / 1 / 47 | 0.5 | 37 | 95.0 | 91.6 | 56 / 60 | 7 | 27 | 0 | 13.9 / 53.3 | 5 | 1376 |
| XDN | re-selection (search) | 48 | 99.6 / 96.8 / 98.2 | -12 | 0 / 2 / 46 | 0.25 | 36 | 93.9 | 89.7 | 55 / 60 | 8 | 27 | 0 | 14.2 / 57.5 | 6 | 1424 |
| XDW | pass swaps (search) | 48 | 99.8 / 97.2 / 98.5 | -3 | 0 / 1 / 47 | 0.5 | 36 | 94.7 | 91.1 | 55 / 60 | 7 | 27 | 0 | 8.4 / 27.0 | 5 | 214 |
| VB | pass swaps, final prune | 48 | 99.9 / 97.3 / 98.6 | +1 | 2 / 1 / 45 | 0.875 | 37 | 94.8 | 91.1 | 55 / 60 | 7 | 27 | 0 | 8.4 / 26.9 | 5 | 214 |
| VC | pass swaps, final root swap and prune | 48 | 99.9 / 97.3 / 98.6 | +1 | 2 / 1 / 45 | 0.875 | 37 | 93.8 | 89.3 | 54 / 60 | 8 | 27 | 0 | 8.0 / 23.0 | 5 | 166 |
| VWR | pass swaps, final root swap | 48 | 99.8 / 97.2 / 98.5 | -3 | 0 / 1 / 47 | 0.5 | 36 | 93.7 | 89.3 | 54 / 60 | 8 | 27 | 0 | 8.0 / 23.0 | 5 | 166 |
| XDG | greedy at wide nodes (labelled baseline) | 48 | 99.8 / 97.4 / 98.6 | +0 | 1 / 1 / 46 | 0.75 | 37 | 93.8 | 89.4 | 54 / 60 | 8 | 27 | 0 | 7.0 / 16.3 | 1 | 48 |

### 6 + 0

| arm | removed from XD | cases | MAST acc. A / M / all % | vs XD: kept meters net | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) | minutes mean / max | search-stopped trees | node MIQPs |
| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: |
| XD | (the reference) | 48 | 99.2 / 97.5 / 98.3 | - | - | - | 29 | 87.4 | 79.3 | 49 / 60 | 15 | 14 | 0 | 17.3 / 51.9 | 15 | 1732 |
| VR | final root swap | 48 | 99.2 / 97.5 / 98.3 | +0 | 0 / 0 / 48 | 1 | 29 | 87.4 | 79.3 | 49 / 60 | 15 | 14 | 0 | 16.9 / 50.9 | 15 | 1684 |
| VP | final prune | 48 | 99.2 / 97.6 / 98.4 | +2 | 1 / 0 / 47 | 1 | 30 | 87.6 | 79.3 | 49 / 60 | 15 | 14 | 0 | 17.3 / 51.8 | 15 | 1732 |
| VA | final root swap and prune | 48 | 99.2 / 97.6 / 98.4 | +2 | 1 / 0 / 47 | 1 | 30 | 87.6 | 79.3 | 49 / 60 | 15 | 14 | 0 | 16.9 / 50.8 | 15 | 1684 |
| VNR | re-selection, final root swap | 48 | 99.2 / 97.7 / 98.4 | +3 | 1 / 2 / 45 | 0.5 | 28 | 86.5 | 77.1 | 48 / 60 | 16 | 14 | 0 | 18.6 / 61.2 | 12 | 1703 |
| XDN | re-selection (search) | 48 | 99.2 / 97.8 / 98.5 | +5 | 1 / 0 / 47 | 1 | 29 | 87.7 | 79.3 | 49 / 60 | 15 | 14 | 0 | 18.9 / 61.9 | 12 | 1751 |
| XDG | greedy at wide nodes (labelled baseline) | 48 | 94.2 / 89.2 / 91.7 | -199 | 0 / 6 / 42 | 0.0156 | 29 | 82.5 | 70.4 | 44 / 60 | 12 | 13 | 0 | 6.9 / 13.9 | 0 | 48 |

### 5 + 0

| arm | removed from XD | cases | MAST acc. A / M / all % | vs XD: kept meters net | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) | minutes mean / max | search-stopped trees | node MIQPs |
| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: |
| XD | (the reference) | 48 | 97.9 / 94.1 / 96.0 | - | - | - | 20 | 78.0 | 64.4 | 40 / 60 | 32 | 11 | 0 | 29.5 / 103.9 | 19 | 2058 |
| VR | final root swap | 48 | 97.9 / 94.1 / 96.0 | +0 | 0 / 0 / 48 | 1 | 20 | 78.0 | 64.4 | 40 / 60 | 32 | 11 | 0 | 28.8 / 100.0 | 19 | 2010 |
| VP | final prune | 48 | 98.1 / 93.8 / 96.0 | +0 | 4 / 1 / 43 | 0.969 | 21 | 78.0 | 64.6 | 40 / 60 | 34 | 11 | 0 | 29.5 / 103.7 | 19 | 2058 |
| VA | final root swap and prune | 48 | 98.1 / 93.8 / 96.0 | +0 | 4 / 1 / 43 | 0.969 | 21 | 78.0 | 64.6 | 40 / 60 | 34 | 11 | 0 | 28.9 / 100.0 | 19 | 2010 |
| VNR | re-selection, final root swap | 48 | 98.0 / 94.8 / 96.4 | +12 | 5 / 0 / 43 | 1 | 22 | 79.1 | 64.9 | 40 / 60 | 25 | 11 | 0 | 27.7 / 86.6 | 20 | 2056 |
| XDN | re-selection (search) | 48 | 98.0 / 94.4 / 96.2 | +6 | 3 / 0 / 45 | 1 | 22 | 78.9 | 64.9 | 40 / 60 | 26 | 11 | 0 | 28.6 / 91.3 | 20 | 2104 |
| XDW | pass swaps (search) | 48 | 96.5 / 94.4 / 95.4 | -16 | 5 / 5 / 38 | 0.623 | 20 | 77.0 | 61.5 | 38 / 60 | 27 | 11 | 0 | 19.9 / 76.0 | 20 | 380 |
| VB | pass swaps, final prune | 48 | 96.9 / 93.6 / 95.3 | -21 | 6 / 6 / 36 | 0.613 | 21 | 76.6 | 61.7 | 38 / 60 | 29 | 11 | 0 | 19.8 / 72.7 | 20 | 380 |
| VC | pass swaps, final root swap and prune | 48 | 96.7 / 93.1 / 94.9 | -32 | 6 / 8 / 34 | 0.395 | 21 | 74.3 | 57.9 | 36 / 60 | 31 | 11 | 0 | 19.4 / 67.2 | 20 | 332 |
| VWR | pass swaps, final root swap | 48 | 96.5 / 93.9 / 95.2 | -24 | 4 / 7 / 37 | 0.274 | 20 | 74.7 | 57.7 | 36 / 60 | 29 | 11 | 0 | 19.5 / 66.6 | 20 | 332 |
| XDG | greedy at wide nodes (labelled baseline) | 48 | 94.0 / 90.2 / 92.1 | -115 | 5 / 9 / 34 | 0.212 | 22 | 79.6 | 65.8 | 41 / 60 | 21 | 11 | 0 | 13.9 / 29.4 | 3 | 48 |

### 5 + 1

| arm | removed from XD | cases | MAST acc. A / M / all % | vs XD: kept meters net | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) | minutes mean / max | search-stopped trees | node MIQPs |
| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: |
| XD | (the reference) | 48 | 99.3 / 99.3 / 99.3 | - | - | - | 40 | 92.7 | 87.0 | 53 / 60 | 8 | 25 | 0 | 43.8 / 109.3 | 8 | 1380 |
| VR | final root swap | 48 | 99.3 / 99.1 / 99.2 | -4 | 0 / 1 / 47 | 0.5 | 40 | 92.5 | 87.0 | 53 / 60 | 8 | 25 | 0 | 54.6 / 134.5 | 8 | 1400 |
| VP | final prune | 48 | 99.3 / 99.1 / 99.2 | -4 | 0 / 1 / 47 | 0.5 | 40 | 92.5 | 87.0 | 53 / 60 | 8 | 24 | 0 | 53.8 / 122.1 | 11 | 1513 |
| VA | final root swap and prune | 48 | 99.3 / 99.3 / 99.3 | +0 | 0 / 0 / 48 | 1 | 40 | 93.7 | 88.8 | 54 / 60 | 7 | 24 | 0 | 53.7 / 131.4 | 10 | 1421 |
| VAL | as VA, also in the leader's refinement | 48 | 99.3 / 99.0 / 99.1 | -6 | 1 / 4 / 43 | 0.188 | 38 | 90.5 | 83.2 | 51 / 60 | 10 | 25 | 0 | 52.5 / 127.6 | 9 | 1428 |
| VNR | re-selection, final root swap | 48 | 99.3 / 99.0 / 99.2 | -5 | 0 / 2 / 46 | 0.25 | 39 | 91.5 | 85.1 | 52 / 60 | 9 | 24 | 0 | 52.7 / 143.6 | 10 | 1410 |
| VNRL | as VNR, also in the leader's refinement | 48 | 99.3 / 99.0 / 99.1 | -6 | 1 / 4 / 43 | 0.188 | 38 | 90.5 | 83.2 | 51 / 60 | 10 | 25 | 0 | 49.9 / 122.4 | 8 | 1435 |
| XDG | greedy at wide nodes (labelled baseline) | 48 | 99.5 / 99.3 / 99.4 | +2 | 3 / 2 / 43 | 0.812 | 41 | 93.4 | 88.6 | 54 / 60 | 7 | 25 | 0 | 44.7 / 115.8 | 0 | 48 |

## 2. The recorded reading: each variant against XD, each criterion, each point

A variant is comparable when every criterion holds at every point it was run at. 'stopped' at the screen = not promising (not carried to 6 + 0 and 5 + 1).

**VR** (final root swap; steps removed 1)

| criterion | 8 + 0 | 6 + 0 | 5 + 0 | 5 + 1 |
| --- | --- | --- | --- | --- |
| MAST | pass (+0 of 2988, 0/0) | pass (+0 of 2988, 0/0) | pass (+0 of 2988, 0/0) | pass (-4 of 2988, 0/1) |
| right paths | pass (+0.0 pt) | pass (+0.0 pt) | pass (+0.0 pt) | pass (-0.1 pt) |
| behind cabinets | pass (+0.0 pt) | pass (+0.0 pt) | pass (+0.0 pt) | pass (+0.0 pt) |
| exact trees | pass (+0) | pass (+0) | pass (+0) | pass (+0) |
| false lines | pass (+0) | pass (+0) | pass (+0) | pass (+0) |
| cabinet lines | pass (+0) | pass (+0) | pass (+0) | pass (+0) |
| certified | pass (+0) | pass (+0) | pass (+0) | pass (+0) |
| wrong cert. (full) | pass (+0) | pass (+0) | pass (+0) | pass (+0) |
| search-stopped | pass (+0) | pass (+0) | pass (+0) | pass (+0) |
| complete | pass (48 of 48) | pass (48 of 48) | pass (48 of 48) | pass (48 of 48) |

Verdict: COMPARABLE

**VP** (final prune; steps removed 1)

| criterion | 8 + 0 | 6 + 0 | 5 + 0 | 5 + 1 |
| --- | --- | --- | --- | --- |
| MAST | pass (+4 of 2988, 2/0) | pass (+2 of 2988, 1/0) | pass (+0 of 2988, 4/1) | pass (-4 of 2988, 0/1) |
| right paths | pass (+0.1 pt) | pass (+0.1 pt) | pass (+0.0 pt) | pass (-0.1 pt) |
| behind cabinets | pass (+0.0 pt) | pass (+0.0 pt) | pass (+0.2 pt) | pass (+0.0 pt) |
| exact trees | pass (+1) | pass (+1) | pass (+1) | pass (+0) |
| false lines | pass (+0) | pass (+0) | pass (+2) | pass (+0) |
| cabinet lines | pass (+0) | pass (+0) | pass (+0) | pass (+0) |
| certified | pass (+0) | pass (+0) | pass (+0) | pass (-1) |
| wrong cert. (full) | pass (+0) | pass (+0) | pass (+0) | pass (+0) |
| search-stopped | pass (+0) | pass (+0) | pass (+0) | **FAIL** (+3) |
| complete | pass (48 of 48) | pass (48 of 48) | pass (48 of 48) | pass (48 of 48) |

Verdict: not comparable

**VA** (final root swap and prune; steps removed 2)

| criterion | 8 + 0 | 6 + 0 | 5 + 0 | 5 + 1 |
| --- | --- | --- | --- | --- |
| MAST | pass (+4 of 2988, 2/0) | pass (+2 of 2988, 1/0) | pass (+0 of 2988, 4/1) | pass (+0 of 2988, 0/0) |
| right paths | pass (+0.1 pt) | pass (+0.1 pt) | pass (+0.0 pt) | pass (+1.0 pt) |
| behind cabinets | pass (+0.0 pt) | pass (+0.0 pt) | pass (+0.2 pt) | pass (+1.9 pt) |
| exact trees | pass (+1) | pass (+1) | pass (+1) | pass (+0) |
| false lines | pass (+0) | pass (+0) | pass (+2) | pass (-1) |
| cabinet lines | pass (+0) | pass (+0) | pass (+0) | pass (+1) |
| certified | pass (+0) | pass (+0) | pass (+0) | pass (-1) |
| wrong cert. (full) | pass (+0) | pass (+0) | pass (+0) | pass (+0) |
| search-stopped | pass (+0) | pass (+0) | pass (+0) | pass (+2) |
| complete | pass (48 of 48) | pass (48 of 48) | pass (48 of 48) | pass (48 of 48) |

Verdict: COMPARABLE

**VAL** (as VA, also in the leader's refinement; steps removed 2)

| criterion | 8 + 0 | 6 + 0 | 5 + 0 | 5 + 1 |
| --- | --- | --- | --- | --- |
| MAST | pass (+4 of 2988, 2/0) | pass (+2 of 2988, 1/0) | pass (+0 of 2988, 4/1) | **FAIL** (-6 of 2988, 1/4) |
| right paths | pass (+0.1 pt) | pass (+0.1 pt) | pass (+0.0 pt) | **FAIL** (-2.2 pt) |
| behind cabinets | pass (+0.0 pt) | pass (+0.0 pt) | pass (+0.2 pt) | **FAIL** (-3.7 pt) |
| exact trees | pass (+1) | pass (+1) | pass (+1) | pass (-2) |
| false lines | pass (+0) | pass (+0) | pass (+2) | pass (+2) |
| cabinet lines | pass (+0) | pass (+0) | pass (+0) | **FAIL** (-2) |
| certified | pass (+0) | pass (+0) | pass (+0) | pass (+0) |
| wrong cert. (full) | pass (+0) | pass (+0) | pass (+0) | pass (+0) |
| search-stopped | pass (+0) | pass (+0) | pass (+0) | pass (+1) |
| complete | pass (48 of 48) | pass (48 of 48) | pass (48 of 48) | pass (48 of 48) |

Verdict: not comparable

**VNR** (re-selection, final root swap; steps removed 2)

| criterion | 8 + 0 | 6 + 0 | 5 + 0 | 5 + 1 |
| --- | --- | --- | --- | --- |
| MAST | pass (-9 of 2988, 0/1) | pass (+3 of 2988, 1/2) | pass (+12 of 2988, 5/0) | pass (-5 of 2988, 0/2) |
| right paths | pass (-0.5 pt) | pass (-1.0 pt) | pass (+1.1 pt) | **FAIL** (-1.2 pt) |
| behind cabinets | pass (-0.8 pt) | **FAIL** (-2.2 pt) | pass (+0.4 pt) | **FAIL** (-1.9 pt) |
| exact trees | pass (+0) | pass (-1) | pass (+2) | pass (-1) |
| false lines | pass (+1) | pass (+1) | pass (-7) | pass (+1) |
| cabinet lines | pass (+0) | pass (-1) | pass (+0) | pass (-1) |
| certified | pass (+0) | pass (+0) | pass (+0) | pass (-1) |
| wrong cert. (full) | pass (+0) | pass (+0) | pass (+0) | pass (+0) |
| search-stopped | pass (-1) | pass (-3) | pass (+1) | pass (+2) |
| complete | pass (48 of 48) | pass (48 of 48) | pass (48 of 48) | pass (48 of 48) |

Verdict: not comparable

**VNRL** (as VNR, also in the leader's refinement; steps removed 2)

| criterion | 8 + 0 | 6 + 0 | 5 + 0 | 5 + 1 |
| --- | --- | --- | --- | --- |
| MAST | pass (-9 of 2988, 0/1) | pass (+3 of 2988, 1/2) | pass (+12 of 2988, 5/0) | **FAIL** (-6 of 2988, 1/4) |
| right paths | pass (-0.5 pt) | pass (-1.0 pt) | pass (+1.1 pt) | **FAIL** (-2.2 pt) |
| behind cabinets | pass (-0.8 pt) | **FAIL** (-2.2 pt) | pass (+0.4 pt) | **FAIL** (-3.7 pt) |
| exact trees | pass (+0) | pass (-1) | pass (+2) | pass (-2) |
| false lines | pass (+1) | pass (+1) | pass (-7) | pass (+2) |
| cabinet lines | pass (+0) | pass (-1) | pass (+0) | **FAIL** (-2) |
| certified | pass (+0) | pass (+0) | pass (+0) | pass (+0) |
| wrong cert. (full) | pass (+0) | pass (+0) | pass (+0) | pass (+0) |
| search-stopped | pass (-1) | pass (-3) | pass (+1) | pass (+0) |
| complete | pass (48 of 48) | pass (48 of 48) | pass (48 of 48) | pass (48 of 48) |

Verdict: not comparable

**VB** (pass swaps, final prune; steps removed 2)

| criterion | 8 + 0 | 6 + 0 | 5 + 0 | 5 + 1 |
| --- | --- | --- | --- | --- |
| MAST | pass (+1 of 2988, 2/1) | not run | **FAIL** (-21 of 2988, 6/6) | not run |
| right paths | pass (-0.6 pt) | not run | **FAIL** (-1.4 pt) | not run |
| behind cabinets | **FAIL** (-1.3 pt) | not run | **FAIL** (-2.8 pt) | not run |
| exact trees | pass (+0) | not run | pass (+1) | not run |
| false lines | pass (+1) | not run | pass (-3) | not run |
| cabinet lines | pass (-1) | not run | **FAIL** (-2) | not run |
| certified | pass (+0) | not run | pass (+0) | not run |
| wrong cert. (full) | pass (+0) | not run | - | not run |
| search-stopped | pass (-1) | not run | pass (+1) | not run |
| complete | pass (48 of 48) | not run | pass (48 of 48) | not run |

Verdict: not comparable

**VC** (pass swaps, final root swap and prune; steps removed 3)

| criterion | 8 + 0 | 6 + 0 | 5 + 0 | 5 + 1 |
| --- | --- | --- | --- | --- |
| MAST | pass (+1 of 2988, 2/1) | not run | **FAIL** (-32 of 2988, 6/8) | not run |
| right paths | **FAIL** (-1.7 pt) | not run | **FAIL** (-3.7 pt) | not run |
| behind cabinets | **FAIL** (-3.2 pt) | not run | **FAIL** (-6.5 pt) | not run |
| exact trees | pass (+0) | not run | pass (+1) | not run |
| false lines | pass (+2) | not run | pass (-1) | not run |
| cabinet lines | **FAIL** (-2) | not run | **FAIL** (-4) | not run |
| certified | pass (+0) | not run | pass (+0) | not run |
| wrong cert. (full) | pass (+0) | not run | - | not run |
| search-stopped | pass (-1) | not run | pass (+1) | not run |
| complete | pass (48 of 48) | not run | pass (48 of 48) | not run |

Verdict: not comparable

**VWR** (pass swaps, final root swap; steps removed 2)

| criterion | 8 + 0 | 6 + 0 | 5 + 0 | 5 + 1 |
| --- | --- | --- | --- | --- |
| MAST | pass (-3 of 2988, 0/1) | not run | **FAIL** (-24 of 2988, 4/7) | not run |
| right paths | **FAIL** (-1.8 pt) | not run | **FAIL** (-3.3 pt) | not run |
| behind cabinets | **FAIL** (-3.2 pt) | not run | **FAIL** (-6.7 pt) | not run |
| exact trees | pass (-1) | not run | pass (+0) | not run |
| false lines | pass (+2) | not run | pass (-3) | not run |
| cabinet lines | **FAIL** (-2) | not run | **FAIL** (-4) | not run |
| certified | pass (+0) | not run | pass (+0) | not run |
| wrong cert. (full) | pass (+0) | not run | - | not run |
| search-stopped | pass (-1) | not run | pass (+1) | not run |
| complete | pass (48 of 48) | not run | pass (48 of 48) | not run |

Verdict: not comparable

## 3. 5 + 1 against its own 6 + 0 (x + 1 against (x + 1) + 0, the same arm)

| arm | own 6 + 0 | cases | better / worse / equal | net kept | questions asked (sum) | CNY a day (mean) | prev leader kept (days) |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: |
| XD | XD | 48 | 14 / 1 / 33 | +30 | 479 | 571.5 | 46 |
| VR | VR | 48 | 14 / 1 / 33 | +26 | 479 | 548.6 | 46 |
| VP | VP | 48 | 13 / 1 / 34 | +24 | 480 | 551.8 | 45 |
| VA | VA | 48 | 13 / 1 / 34 | +28 | 480 | 557.1 | 45 |
| VAL | VA | 48 | 14 / 2 / 32 | +22 | 480 | 558.5 | 46 |
| VNR | VNR | 48 | 14 / 2 / 32 | +22 | 462 | 556.4 | 46 |
| VNRL | VNR | 48 | 15 / 3 / 30 | +21 | 462 | 560.1 | 46 |
| XDG | XDG | 48 | 17 / 0 / 31 | +231 | 455 | 528.0 | 46 |

## 4. The solver check per step and kind (solve_log)

The search is shared within a group, so its solves are listed once (under the searching arm); the end steps (root swap) and the certificate per arm. 5 + 1: the day end's solves.

### 8 + 0

| arm | step | kind | solves | proved (2) | stopped (9) | other | stopped gap in H: median / max | stopped with gap >= m | seconds |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| XD | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 315 |
| XD | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4718 |
| XD | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 595 |
| XD | generation | node | 163 | 155 | 8 | 0 | 95.33 / 156.35 | 8 | 6790 |
| XD | reselect | bounds | 41 | 41 | 0 | 0 | - | 0 | 137 |
| XD | reselect | local | 41 | 18 | 23 | 0 | - | 0 | 357 |
| XD | reselect | tree | 41 | 41 | 0 | 0 | - | 0 | 35 |
| XD | root_swap | node | 48 | 47 | 1 | 0 | 72.76 / 72.76 | 1 | 1030 |
| XD | swap | node | 1182 | 1178 | 4 | 0 | 69.80 / 116.69 | 4 | 10422 |
| XD | certificate | node | 57 | 56 | 1 | 0 | 396.16 / 396.16 | 1 | 751 |
| VR | certificate | node | 57 | 56 | 1 | 0 | 396.16 / 396.16 | 1 | 730 |
| VP | root_swap | node | 48 | 47 | 1 | 0 | 76.90 / 76.90 | 1 | 1033 |
| VP | certificate | node | 57 | 56 | 1 | 0 | 268.65 / 268.65 | 1 | 744 |
| VA | certificate | node | 57 | 56 | 1 | 0 | 263.95 / 263.95 | 1 | 765 |
| XDW | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 323 |
| XDW | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4720 |
| XDW | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 608 |
| XDW | generation | node | 166 | 159 | 7 | 0 | 95.33 / 180.25 | 7 | 7191 |
| XDW | reselect | bounds | 44 | 44 | 0 | 0 | - | 0 | 157 |
| XDW | reselect | local | 44 | 19 | 25 | 0 | - | 0 | 396 |
| XDW | reselect | tree | 44 | 44 | 0 | 0 | - | 0 | 40 |
| XDW | root_swap | node | 48 | 47 | 1 | 0 | 108.37 / 108.37 | 1 | 1107 |
| XDW | certificate | node | 56 | 55 | 1 | 0 | 396.16 / 396.16 | 1 | 770 |
| VB | root_swap | node | 48 | 47 | 1 | 0 | 109.22 / 109.22 | 1 | 1103 |
| VB | certificate | node | 56 | 55 | 1 | 0 | 263.95 / 263.95 | 1 | 764 |
| VC | certificate | node | 55 | 54 | 1 | 0 | 270.50 / 270.50 | 1 | 744 |
| VWR | certificate | node | 55 | 54 | 1 | 0 | 396.16 / 396.16 | 1 | 739 |
| XDN | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 322 |
| XDN | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4732 |
| XDN | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 594 |
| XDN | generation | node | 157 | 150 | 7 | 0 | 95.33 / 196.95 | 7 | 6793 |
| XDN | root_swap | node | 48 | 46 | 2 | 0 | 75.44 / 75.44 | 2 | 970 |
| XDN | swap | node | 1219 | 1216 | 3 | 0 | 74.60 / 90.23 | 3 | 10918 |
| XDN | certificate | node | 56 | 55 | 1 | 0 | 346.28 / 346.28 | 1 | 749 |
| VNR | certificate | node | 57 | 56 | 1 | 0 | 396.16 / 396.16 | 1 | 751 |
| XDG | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 326 |
| XDG | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4704 |
| XDG | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 607 |
| XDG | reselect | bounds | 40 | 40 | 0 | 0 | - | 0 | 137 |
| XDG | reselect | local | 40 | 15 | 25 | 0 | - | 0 | 357 |
| XDG | reselect | tree | 40 | 40 | 0 | 0 | - | 0 | 33 |
| XDG | root_swap | node | 48 | 47 | 1 | 0 | 94.85 / 94.85 | 1 | 989 |
| XDG | certificate | node | 54 | 54 | 0 | 0 | - | 0 | 644 |

### 6 + 0

| arm | step | kind | solves | proved (2) | stopped (9) | other | stopped gap in H: median / max | stopped with gap >= m | seconds |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| XD | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 302 |
| XD | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4697 |
| XD | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 752 |
| XD | generation | node | 224 | 196 | 28 | 0 | 91.93 / 428.28 | 26 | 12865 |
| XD | reselect | bounds | 51 | 51 | 0 | 0 | - | 0 | 174 |
| XD | reselect | local | 51 | 23 | 28 | 0 | - | 0 | 435 |
| XD | reselect | tree | 51 | 51 | 0 | 0 | - | 0 | 54 |
| XD | root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 1156 |
| XD | swap | node | 1460 | 1456 | 4 | 0 | 22.54 / 34.38 | 4 | 15392 |
| XD | certificate | node | 52 | 51 | 1 | 0 | 27.41 / 27.41 | 1 | 754 |
| VR | certificate | node | 52 | 51 | 1 | 0 | 29.31 / 29.31 | 1 | 757 |
| VP | root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 1155 |
| VP | certificate | node | 52 | 51 | 1 | 0 | 27.64 / 27.64 | 1 | 748 |
| VA | certificate | node | 52 | 51 | 1 | 0 | 27.41 / 27.41 | 1 | 768 |
| XDN | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 307 |
| XDN | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4648 |
| XDN | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 778 |
| XDN | generation | node | 206 | 179 | 27 | 0 | 96.10 / 414.42 | 27 | 13034 |
| XDN | root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 1079 |
| XDN | swap | node | 1497 | 1495 | 2 | 0 | 11.18 / 11.18 | 2 | 15826 |
| XDN | certificate | node | 52 | 51 | 1 | 0 | 26.64 / 26.64 | 1 | 807 |
| VNR | certificate | node | 52 | 51 | 1 | 0 | 38.85 / 38.85 | 1 | 815 |
| XDG | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 297 |
| XDG | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4688 |
| XDG | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 718 |
| XDG | reselect | bounds | 49 | 49 | 0 | 0 | - | 0 | 172 |
| XDG | reselect | local | 49 | 23 | 26 | 0 | - | 0 | 414 |
| XDG | reselect | tree | 49 | 49 | 0 | 0 | - | 0 | 46 |
| XDG | root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 1464 |
| XDG | certificate | node | 46 | 44 | 2 | 0 | 292.60 / 292.60 | 2 | 656 |

### 5 + 0

| arm | step | kind | solves | proved (2) | stopped (9) | other | stopped gap in H: median / max | stopped with gap >= m | seconds |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| XD | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 336 |
| XD | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4731 |
| XD | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 970 |
| XD | generation | node | 294 | 258 | 36 | 0 | 133.22 / 1016.68 | 36 | 18476 |
| XD | reselect | bounds | 54 | 54 | 0 | 0 | - | 0 | 208 |
| XD | reselect | local | 54 | 26 | 28 | 0 | - | 0 | 467 |
| XD | reselect | tree | 54 | 54 | 0 | 0 | - | 0 | 80 |
| XD | root_swap | node | 48 | 46 | 2 | 0 | 76.31 / 76.31 | 2 | 1864 |
| XD | swap | node | 1716 | 1694 | 22 | 0 | 40.53 / 161.53 | 22 | 27093 |
| XD | certificate | node | 45 | 40 | 5 | 0 | 27.04 / 246.47 | 5 | 880 |
| XD | questions | node | 171 | 155 | 16 | 0 | 14.07 / 246.47 | 15 | 2277 |
| VR | certificate | node | 45 | 41 | 4 | 0 | 29.57 / 246.47 | 4 | 886 |
| VR | questions | node | 171 | 156 | 15 | 0 | 14.07 / 246.47 | 14 | 2298 |
| VP | root_swap | node | 48 | 46 | 2 | 0 | 86.85 / 86.85 | 2 | 1887 |
| VP | certificate | node | 45 | 41 | 4 | 0 | 32.65 / 246.55 | 4 | 867 |
| VP | questions | node | 173 | 158 | 15 | 0 | 13.95 / 244.86 | 14 | 2256 |
| VA | certificate | node | 45 | 41 | 4 | 0 | 32.65 / 246.47 | 4 | 872 |
| VA | questions | node | 173 | 157 | 16 | 0 | 14.59 / 300.16 | 15 | 2279 |
| XDW | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 334 |
| XDW | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4728 |
| XDW | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 1004 |
| XDW | generation | node | 332 | 294 | 38 | 0 | 124.10 / 1016.68 | 38 | 18983 |
| XDW | reselect | bounds | 65 | 65 | 0 | 0 | - | 0 | 238 |
| XDW | reselect | local | 65 | 29 | 36 | 0 | - | 0 | 575 |
| XDW | reselect | tree | 65 | 65 | 0 | 0 | - | 0 | 100 |
| XDW | root_swap | node | 48 | 45 | 3 | 0 | 80.38 / 124.94 | 3 | 2487 |
| XDW | certificate | node | 43 | 38 | 5 | 0 | 27.22 / 379.29 | 5 | 942 |
| XDW | questions | node | 189 | 170 | 19 | 0 | 19.60 / 379.29 | 17 | 2632 |
| VB | root_swap | node | 48 | 45 | 3 | 0 | 74.37 / 106.07 | 3 | 2470 |
| VB | certificate | node | 44 | 37 | 7 | 0 | 26.34 / 379.29 | 6 | 986 |
| VB | questions | node | 191 | 172 | 19 | 0 | 14.25 / 379.29 | 17 | 2588 |
| VC | certificate | node | 40 | 36 | 4 | 0 | 27.86 / 28.45 | 4 | 788 |
| VC | questions | node | 212 | 192 | 20 | 0 | 15.59 / 379.29 | 19 | 2808 |
| VWR | certificate | node | 40 | 35 | 5 | 0 | 20.77 / 27.86 | 4 | 829 |
| VWR | questions | node | 210 | 189 | 21 | 0 | 14.25 / 379.29 | 19 | 2851 |
| XDN | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 340 |
| XDN | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4709 |
| XDN | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 983 |
| XDN | generation | node | 277 | 240 | 37 | 0 | 122.89 / 1016.68 | 37 | 17099 |
| XDN | root_swap | node | 48 | 47 | 1 | 0 | 80.27 / 80.27 | 1 | 1905 |
| XDN | swap | node | 1779 | 1767 | 12 | 0 | 80.77 / 146.61 | 12 | 21822 |
| XDN | certificate | node | 45 | 41 | 4 | 0 | 25.79 / 246.47 | 4 | 853 |
| XDN | questions | node | 172 | 155 | 17 | 0 | 13.42 / 246.47 | 14 | 2225 |
| VNR | certificate | node | 45 | 41 | 4 | 0 | 30.48 / 246.47 | 4 | 841 |
| VNR | questions | node | 172 | 158 | 14 | 0 | 15.86 / 246.47 | 12 | 2160 |
| XDG | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 331 |
| XDG | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4715 |
| XDG | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 957 |
| XDG | reselect | bounds | 53 | 53 | 0 | 0 | - | 0 | 204 |
| XDG | reselect | local | 53 | 22 | 31 | 0 | - | 0 | 478 |
| XDG | reselect | tree | 53 | 53 | 0 | 0 | - | 0 | 69 |
| XDG | root_swap | node | 48 | 45 | 3 | 0 | 37.70 / 80.98 | 3 | 2056 |
| XDG | certificate | node | 42 | 40 | 2 | 0 | 222.93 / 222.93 | 2 | 747 |
| XDG | questions | node | 181 | 158 | 23 | 0 | 17.61 / 318.53 | 21 | 2708 |

### 5 + 1

| arm | step | kind | solves | proved (2) | stopped (9) | other | stopped gap in H: median / max | stopped with gap >= m | seconds |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| XD | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 285 |
| XD | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4633 |
| XD | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 657 |
| XD | generation | node | 171 | 161 | 10 | 0 | 79.33 / 211.21 | 9 | 6894 |
| XD | reselect | bounds | 42 | 42 | 0 | 0 | - | 0 | 142 |
| XD | reselect | local | 42 | 16 | 26 | 0 | - | 0 | 372 |
| XD | reselect | tree | 42 | 42 | 0 | 0 | - | 0 | 41 |
| XD | root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 591 |
| XD | swap | node | 1161 | 1161 | 0 | 0 | - | 0 | 7249 |
| XD | other | node | 181 | 169 | 12 | 0 | 10.91 / 15.91 | 11 | 1784 |
| XD | prev_root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 612 |
| VR | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 361 |
| VR | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4766 |
| VR | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 811 |
| VR | generation | node | 175 | 160 | 15 | 0 | 80.51 / 407.49 | 14 | 9416 |
| VR | reselect | bounds | 44 | 44 | 0 | 0 | - | 0 | 176 |
| VR | reselect | local | 44 | 16 | 28 | 0 | - | 0 | 425 |
| VR | reselect | tree | 44 | 44 | 0 | 0 | - | 0 | 66 |
| VR | swap | node | 1225 | 1224 | 1 | 0 | 39.10 / 39.10 | 1 | 9959 |
| VR | other | node | 181 | 169 | 12 | 0 | 14.23 / 18.59 | 12 | 2008 |
| VR | prev_root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 843 |
| VP | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 382 |
| VP | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4756 |
| VP | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 842 |
| VP | generation | node | 180 | 165 | 15 | 0 | 61.20 / 442.29 | 12 | 9080 |
| VP | reselect | bounds | 47 | 47 | 0 | 0 | - | 0 | 185 |
| VP | reselect | local | 47 | 19 | 28 | 0 | - | 0 | 437 |
| VP | reselect | tree | 47 | 47 | 0 | 0 | - | 0 | 64 |
| VP | root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 815 |
| VP | swap | node | 1285 | 1285 | 0 | 0 | - | 0 | 10819 |
| VP | other | node | 181 | 169 | 12 | 0 | 12.84 / 18.13 | 11 | 2014 |
| VP | prev_root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 872 |
| VA | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 385 |
| VA | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4771 |
| VA | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 900 |
| VA | generation | node | 169 | 152 | 17 | 0 | 80.69 / 282.77 | 15 | 9395 |
| VA | reselect | bounds | 44 | 44 | 0 | 0 | - | 0 | 180 |
| VA | reselect | local | 44 | 17 | 27 | 0 | - | 0 | 421 |
| VA | reselect | tree | 44 | 44 | 0 | 0 | - | 0 | 59 |
| VA | swap | node | 1252 | 1252 | 0 | 0 | - | 0 | 10375 |
| VA | other | node | 181 | 169 | 12 | 0 | 15.19 / 18.30 | 12 | 2044 |
| VA | prev_root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 852 |
| VAL | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 366 |
| VAL | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4734 |
| VAL | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 788 |
| VAL | generation | node | 170 | 152 | 18 | 0 | 59.98 / 285.32 | 16 | 9810 |
| VAL | reselect | bounds | 48 | 48 | 0 | 0 | - | 0 | 177 |
| VAL | reselect | local | 48 | 19 | 29 | 0 | - | 0 | 437 |
| VAL | reselect | tree | 48 | 48 | 0 | 0 | - | 0 | 56 |
| VAL | swap | node | 1258 | 1258 | 0 | 0 | - | 0 | 10090 |
| VAL | other | node | 181 | 169 | 12 | 0 | 13.70 / 18.23 | 11 | 2010 |
| VNR | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 326 |
| VNR | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4701 |
| VNR | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 811 |
| VNR | generation | node | 167 | 152 | 15 | 0 | 51.15 / 80.97 | 12 | 8305 |
| VNR | swap | node | 1243 | 1243 | 0 | 0 | - | 0 | 9671 |
| VNR | other | node | 181 | 169 | 12 | 0 | 13.74 / 18.70 | 12 | 1927 |
| VNR | prev_root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 716 |
| VNRL | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 309 |
| VNRL | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4668 |
| VNRL | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 817 |
| VNRL | generation | node | 159 | 143 | 16 | 0 | 56.25 / 131.54 | 13 | 8220 |
| VNRL | swap | node | 1276 | 1276 | 0 | 0 | - | 0 | 8859 |
| VNRL | other | node | 186 | 174 | 12 | 0 | 12.19 / 18.05 | 10 | 1928 |
| XDG | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 326 |
| XDG | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4731 |
| XDG | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 804 |
| XDG | reselect | bounds | 43 | 43 | 0 | 0 | - | 0 | 163 |
| XDG | reselect | local | 43 | 17 | 26 | 0 | - | 0 | 395 |
| XDG | reselect | tree | 43 | 43 | 0 | 0 | - | 0 | 52 |
| XDG | root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 762 |
| XDG | other | node | 178 | 166 | 12 | 0 | 13.76 / 23.57 | 12 | 1854 |
| XDG | prev_root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 764 |

## 5. What each end step did (the traces)

Root swap: trees it changed (the largest line out, the root's best union in when that lowers H by more than its price); with what it took out and put in, true or false, and the gain. Prune: lines cut, true or false and their sizes. Polish: single-meter moves (count of trees with any).

### 8 + 0

| arm | trees | root swap changed | of them: added a true line / removed a false line | root swap stopped | prune cuts (true / false) | sizes cut (true) | sizes cut (false) | polish: trees moved / moves |
| --- | ---: | ---: | --- | ---: | --- | --- | --- | --- |
| XD | 48 | 0 | 0 / 0 | 1 | 2 / 0 | [3, 3] | [] | 6 / 9 |
| VR | 48 | 0 | 0 / 0 | 0 | 2 / 0 | [3, 3] | [] | 6 / 9 |
| VP | 48 | 0 | 0 / 0 | 1 | 0 / 0 | [] | [] | 6 / 9 |
| VA | 48 | 0 | 0 / 0 | 0 | 0 / 0 | [] | [] | 6 / 9 |
| XDW | 48 | 3 | 3 / 3 | 1 | 2 / 0 | [3, 3] | [] | 11 / 15 |
| VB | 48 | 3 | 3 / 3 | 1 | 0 / 0 | [] | [] | 11 / 15 |
| VC | 48 | 0 | 0 / 0 | 0 | 0 / 0 | [] | [] | 12 / 17 |
| VWR | 48 | 0 | 0 / 0 | 0 | 2 / 0 | [3, 3] | [] | 12 / 17 |
| XDN | 48 | 6 | 0 / 5 | 2 | 3 / 19 | [3, 3, 3] | [7, 10, 10, 13, 13, 14, 15, 15, 16, 17, 17, 39, 40, 40, 43, 43, 44, 44, 45] | 24 / 39 |
| VNR | 48 | 0 | 0 / 0 | 0 | 3 / 25 | [3, 3, 3] | [7, 10, 10, 13, 13, 14, 15, 15, 16, 17, 17, 19, 27, 39, 40, 40, 43, 43, 44, 44, 44, 44, 44, 44, 45] | 24 / 38 |
| XDG | 48 | 0 | 0 / 0 | 1 | 2 / 0 | [3, 3] | [] | 5 / 6 |

### 6 + 0

| arm | trees | root swap changed | of them: added a true line / removed a false line | root swap stopped | prune cuts (true / false) | sizes cut (true) | sizes cut (false) | polish: trees moved / moves |
| --- | ---: | ---: | --- | ---: | --- | --- | --- | --- |
| XD | 48 | 0 | 0 / 0 | 0 | 1 / 0 | [3] | [] | 10 / 14 |
| VR | 48 | 0 | 0 / 0 | 0 | 1 / 0 | [3] | [] | 10 / 14 |
| VP | 48 | 0 | 0 / 0 | 0 | 0 / 0 | [] | [] | 10 / 14 |
| VA | 48 | 0 | 0 / 0 | 0 | 0 / 0 | [] | [] | 10 / 14 |
| XDN | 48 | 4 | 0 / 4 | 0 | 3 / 13 | [3, 3, 3] | [6, 7, 9, 9, 12, 13, 14, 16, 16, 23, 27, 43, 44] | 32 / 61 |
| VNR | 48 | 0 | 0 / 0 | 0 | 3 / 17 | [3, 3, 3] | [6, 7, 9, 9, 12, 13, 14, 16, 16, 23, 27, 43, 44, 44, 44, 44, 47] | 31 / 59 |
| XDG | 48 | 1 | 0 / 1 | 0 | 2 / 1 | [3, 3] | [27] | 8 / 10 |

### 5 + 0

| arm | trees | root swap changed | of them: added a true line / removed a false line | root swap stopped | prune cuts (true / false) | sizes cut (true) | sizes cut (false) | polish: trees moved / moves |
| --- | ---: | ---: | --- | ---: | --- | --- | --- | --- |
| XD | 48 | 0 | 0 / 0 | 2 | 3 / 2 | [3, 3, 5] | [3, 15] | 20 / 37 |
| VR | 48 | 0 | 0 / 0 | 0 | 3 / 2 | [3, 3, 5] | [3, 15] | 20 / 37 |
| VP | 48 | 0 | 0 / 0 | 2 | 0 / 0 | [] | [] | 20 / 37 |
| VA | 48 | 0 | 0 / 0 | 0 | 0 / 0 | [] | [] | 20 / 37 |
| XDW | 48 | 9 | 2 / 9 | 3 | 2 / 2 | [3, 3] | [3, 21] | 26 / 53 |
| VB | 48 | 10 | 2 / 10 | 3 | 0 / 0 | [] | [] | 26 / 53 |
| VC | 48 | 0 | 0 / 0 | 0 | 0 / 0 | [] | [] | 27 / 55 |
| VWR | 48 | 0 | 0 / 0 | 0 | 2 / 2 | [3, 3] | [3, 21] | 27 / 55 |
| XDN | 48 | 6 | 0 / 6 | 1 | 7 / 14 | [3, 3, 3, 3, 3, 4, 5] | [3, 7, 7, 9, 10, 13, 14, 14, 14, 21, 28, 39, 41, 44] | 39 / 103 |
| VNR | 48 | 0 | 0 / 0 | 0 | 7 / 19 | [3, 3, 3, 3, 3, 4, 5] | [3, 7, 7, 9, 10, 13, 14, 14, 14, 21, 22, 28, 39, 41, 44, 44, 47, 49, 49] | 39 / 102 |
| XDG | 48 | 2 | 1 / 2 | 3 | 3 / 3 | [3, 3, 5] | [4, 21, 26] | 14 / 23 |

## 5b. Each end step's own effect inside one run (the tree before and after the step, the same data)

finish = the root swap and then the polish (the polish alone where the root swap is off; at the leader the polish takes moves of at least m). Trees changed; of them better / worse in kept meters; the net kept meters and cabinet lines. At 5 + 1 the leader was kept in 45-46 of 48 days, so the leader's steps set the final tree.

| point | arm | place | step | trees changed | better / worse | net kept meters | net cabinet lines |
| --- | --- | --- | --- | ---: | --- | ---: | ---: |
| 8 + 0 | XD | new | finish | 6 | 5 / 0 | +5 | +8 |
| 8 + 0 | XD | new | prune | 2 | 0 / 2 | -4 | +0 |
| 8 + 0 | VR | new | finish | 6 | 5 / 0 | +5 | +8 |
| 8 + 0 | VR | new | prune | 2 | 0 / 2 | -4 | +0 |
| 8 + 0 | VP | new | finish | 6 | 5 / 0 | +5 | +8 |
| 8 + 0 | VA | new | finish | 6 | 5 / 0 | +5 | +8 |
| 8 + 0 | XDW | new | finish | 13 | 12 / 0 | +13 | +13 |
| 8 + 0 | XDW | new | prune | 2 | 0 / 2 | -4 | +0 |
| 8 + 0 | VB | new | finish | 13 | 12 / 0 | +13 | +13 |
| 8 + 0 | VC | new | finish | 12 | 12 / 0 | +13 | +12 |
| 8 + 0 | VWR | new | finish | 12 | 12 / 0 | +13 | +12 |
| 8 + 0 | VWR | new | prune | 2 | 0 / 2 | -4 | +0 |
| 8 + 0 | XDN | new | finish | 27 | 25 / 0 | +71 | +7 |
| 8 + 0 | XDN | new | prune | 18 | 15 / 3 | +126 | +0 |
| 8 + 0 | VNR | new | finish | 24 | 21 / 0 | +28 | +8 |
| 8 + 0 | VNR | new | prune | 23 | 20 / 3 | +172 | +0 |
| 8 + 0 | XDG | new | finish | 5 | 4 / 0 | +4 | +6 |
| 8 + 0 | XDG | new | prune | 2 | 0 / 2 | -4 | +0 |
| 6 + 0 | XD | new | finish | 10 | 10 / 0 | +11 | +5 |
| 6 + 0 | XD | new | prune | 1 | 0 / 1 | -2 | +0 |
| 6 + 0 | VR | new | finish | 10 | 10 / 0 | +11 | +5 |
| 6 + 0 | VR | new | prune | 1 | 0 / 1 | -2 | +0 |
| 6 + 0 | VP | new | finish | 10 | 10 / 0 | +11 | +5 |
| 6 + 0 | VA | new | finish | 10 | 10 / 0 | +11 | +5 |
| 6 + 0 | XDN | new | finish | 33 | 30 / 0 | +81 | +6 |
| 6 + 0 | XDN | new | prune | 15 | 12 / 3 | +86 | +0 |
| 6 + 0 | VNR | new | finish | 31 | 28 / 0 | +48 | +5 |
| 6 + 0 | VNR | new | prune | 19 | 16 / 3 | +117 | +0 |
| 6 + 0 | XDG | new | finish | 8 | 4 / 1 | -14 | +0 |
| 6 + 0 | XDG | new | prune | 3 | 1 / 1 | +20 | +0 |
| 5 + 0 | XD | new | finish | 20 | 18 / 0 | +21 | +10 |
| 5 + 0 | XD | new | prune | 5 | 1 / 4 | +0 | +0 |
| 5 + 0 | VR | new | finish | 20 | 18 / 0 | +21 | +10 |
| 5 + 0 | VR | new | prune | 5 | 1 / 4 | +0 | +0 |
| 5 + 0 | VP | new | finish | 20 | 18 / 0 | +21 | +10 |
| 5 + 0 | VA | new | finish | 20 | 18 / 0 | +21 | +10 |
| 5 + 0 | XDW | new | finish | 28 | 22 / 2 | +39 | +10 |
| 5 + 0 | XDW | new | prune | 4 | 1 / 3 | +8 | +0 |
| 5 + 0 | VB | new | finish | 28 | 22 / 2 | +42 | +10 |
| 5 + 0 | VC | new | finish | 27 | 21 / 1 | +31 | +8 |
| 5 + 0 | VWR | new | finish | 27 | 21 / 1 | +31 | +8 |
| 5 + 0 | VWR | new | prune | 4 | 1 / 3 | +8 | +0 |
| 5 + 0 | XDN | new | finish | 40 | 36 / 1 | +132 | +10 |
| 5 + 0 | XDN | new | prune | 17 | 12 / 5 | +89 | +0 |
| 5 + 0 | VNR | new | finish | 39 | 35 / 0 | +80 | +10 |
| 5 + 0 | VNR | new | prune | 20 | 16 / 4 | +147 | +0 |
| 5 + 0 | XDG | new | finish | 15 | 12 / 1 | +21 | +6 |
| 5 + 0 | XDG | new | prune | 6 | 2 / 4 | +17 | +0 |
| 5 + 1 | XD | leader | finish | 5 | 4 / 1 | +6 | +2 |
| 5 + 1 | XD | new | finish | 8 | 8 / 0 | +9 | +8 |
| 5 + 1 | XD | new | prune | 1 | 1 / 0 | +12 | +0 |
| 5 + 1 | VR | leader | finish | 4 | 3 / 1 | +2 | +2 |
| 5 + 1 | VR | new | finish | 8 | 8 / 0 | +9 | +7 |
| 5 + 1 | VR | new | prune | 2 | 2 / 0 | +16 | +0 |
| 5 + 1 | VP | leader | finish | 4 | 3 / 1 | +2 | +2 |
| 5 + 1 | VP | leader | prune | 1 | 0 / 1 | -2 | +0 |
| 5 + 1 | VP | new | finish | 10 | 10 / 0 | +13 | +7 |
| 5 + 1 | VA | leader | finish | 5 | 4 / 1 | +6 | +3 |
| 5 + 1 | VA | leader | prune | 1 | 0 / 1 | -2 | +0 |
| 5 + 1 | VA | new | finish | 9 | 8 / 0 | +8 | +7 |
| 5 + 1 | VAL | new | finish | 8 | 8 / 0 | +8 | +8 |
| 5 + 1 | VNR | leader | finish | 3 | 2 / 1 | +1 | +1 |
| 5 + 1 | VNR | new | finish | 27 | 24 / 0 | +71 | +4 |
| 5 + 1 | VNR | new | prune | 20 | 20 / 0 | +167 | +0 |
| 5 + 1 | VNRL | new | finish | 25 | 25 / 0 | +65 | +4 |
| 5 + 1 | VNRL | new | prune | 20 | 20 / 0 | +159 | -1 |
| 5 + 1 | XDG | leader | finish | 3 | 2 / 1 | +1 | +1 |
| 5 + 1 | XDG | leader | prune | 1 | 0 / 0 | +0 | +0 |
| 5 + 1 | XDG | new | finish | 7 | 7 / 0 | +7 | +4 |
| 5 + 1 | XDG | new | prune | 2 | 2 / 0 | +19 | +0 |

The changes case by case (kept meters, cabinet lines):
- 8 + 0 XD new finish: M2s_1_s82 +1/+1; A2s2_1_s83 +1/+1; A2p_0_s83 +1/+2; A2p_1_s83 +1/+2; M2p_0_s83 +0/+0; M2p_1_s83 +1/+2
- 8 + 0 XD new prune: M2p_1_s81 -2/+0; N0_0_s83 -2/+0
- 8 + 0 VR new finish: M2s_1_s82 +1/+1; A2s2_1_s83 +1/+1; A2p_0_s83 +1/+2; A2p_1_s83 +1/+2; M2p_0_s83 +0/+0; M2p_1_s83 +1/+2
- 8 + 0 VR new prune: M2p_1_s81 -2/+0; N0_0_s83 -2/+0
- 8 + 0 VP new finish: M2s_1_s82 +1/+1; A2s2_1_s83 +1/+1; A2p_0_s83 +1/+2; A2p_1_s83 +1/+2; M2p_0_s83 +0/+0; M2p_1_s83 +1/+2
- 8 + 0 VA new finish: M2s_1_s82 +1/+1; A2s2_1_s83 +1/+1; A2p_0_s83 +1/+2; A2p_1_s83 +1/+2; M2p_0_s83 +0/+0; M2p_1_s83 +1/+2
- 8 + 0 XDW new finish: M1_1_s81 +1/+1; A2s2_1_s81 +1/+1; M2p_0_s81 +0/+1; M2s_0_s81 +2/+1; M2p_1_s81 +1/+0; M0_0_s82 +1/+0; M2s_1_s82 +1/+1; A2s2_1_s83 +1/+2; M2p_0_s82 +1/+0; A2p_0_s83 +1/+2; A2p_1_s83 +1/+2; M2p_0_s83 +1/+0; M2p_1_s83 +1/+2
- 8 + 0 XDW new prune: M2p_1_s81 -2/+0; N0_0_s83 -2/+0
- 8 + 0 VB new finish: M1_1_s81 +1/+1; A2s2_1_s81 +1/+1; M2p_0_s81 +0/+1; M2s_0_s81 +2/+1; M2p_1_s81 +1/+0; M0_0_s82 +1/+0; M2s_1_s82 +1/+1; A2s2_1_s83 +1/+2; M2p_0_s82 +1/+0; A2p_0_s83 +1/+2; A2p_1_s83 +1/+2; M2p_0_s83 +1/+0; M2p_1_s83 +1/+2
- 8 + 0 VC new finish: M1_1_s81 +1/+1; A2s2_1_s81 +1/+1; M2s_0_s81 +2/+1; M2p_1_s81 +1/+0; M0_0_s82 +1/+0; M2s_1_s82 +1/+1; A2s2_1_s83 +1/+2; M2p_0_s82 +1/+0; A2p_0_s83 +1/+2; A2p_1_s83 +1/+2; M2p_0_s83 +1/+0; M2p_1_s83 +1/+2
- 8 + 0 VWR new finish: M1_1_s81 +1/+1; A2s2_1_s81 +1/+1; M2s_0_s81 +2/+1; M2p_1_s81 +1/+0; M0_0_s82 +1/+0; M2s_1_s82 +1/+1; A2s2_1_s83 +1/+2; M2p_0_s82 +1/+0; A2p_0_s83 +1/+2; A2p_1_s83 +1/+2; M2p_0_s83 +1/+0; M2p_1_s83 +1/+2
- 8 + 0 VWR new prune: M2p_1_s81 -2/+0; N0_0_s83 -2/+0
- 8 + 0 XDN new finish: A1_0_s81 +0/+0; A1_1_s81 +7/+0; M1_0_s81 +1/+0; M1_1_s81 +9/+0; M2s_1_s81 +1/+0; M2s_0_s81 +1/+0; A2s2_1_s81 +1/+0; M0_0_s81 +2/+0; M2p_0_s81 +1/+0; A2p_1_s81 +2/-1; M2p_1_s81 +0/+0; M1_0_s82 +7/+0; A1_1_s82 +7/+0; M2s_1_s82 +1/+1; N0_1_s82 +1/+0; A2s2_0_s82 +1/+0; M0_1_s82 +14/+0; M2s_0_s82 +4/+0; A2s2_0_s83 +1/+0; A2p_1_s82 +1/+0; A2s2_1_s83 +1/+1; A2p_0_s83 +2/+2; M2s_1_s83 +1/+0; A2p_1_s83 +1/+2; M0_0_s83 +1/+0; M2p_0_s83 +1/+0; M2p_1_s83 +2/+2
- 8 + 0 XDN new prune: A1_0_s81 +16/+0; M1_0_s81 +10/+0; M2s_0_s81 -2/+0; A2s2_1_s81 +15/+0; M2p_0_s81 +7/+0; M2p_1_s81 -2/+0; M1_0_s82 +10/+0; A1_0_s82 +13/+0; A1_1_s83 +13/+0; M2s_1_s82 +5/+0; A2s2_1_s82 +8/+0; A2s2_0_s82 +5/+0; N0_0_s83 -2/+0; M2p_0_s82 +8/+0; A2s2_0_s83 +3/+0; A2p_1_s82 +11/+0; A2s2_1_s83 +4/+0; M2s_1_s83 +4/+0
- 8 + 0 VNR new finish: A1_0_s81 +0/+0; M1_0_s81 +1/+0; M1_1_s81 +2/+0; M2s_1_s81 +1/+0; M2s_0_s81 +1/+0; A2s2_1_s81 +1/+0; M0_0_s81 +2/+0; M2p_0_s81 +1/+0; A2p_1_s81 +1/+0; M2p_1_s81 +0/+0; M2s_1_s82 +1/+1; N0_1_s82 +1/+0; A2s2_0_s82 +1/+0; M0_1_s82 +0/+0; M2s_0_s82 +4/+0; A2s2_0_s83 +1/+0; A2p_1_s82 +1/+0; A2s2_1_s83 +1/+1; A2p_0_s83 +2/+2; M2s_1_s83 +1/+0; A2p_1_s83 +1/+2; M0_0_s83 +1/+0; M2p_0_s83 +1/+0; M2p_1_s83 +2/+2
- 8 + 0 VNR new prune: A1_0_s81 +16/+0; A1_1_s81 +7/+0; M1_0_s81 +10/+0; M1_1_s81 +7/+0; M2s_0_s81 -2/+0; A2s2_1_s81 +15/+0; M2p_0_s81 +7/+0; A2p_1_s81 +4/+0; M2p_1_s81 -2/+0; M1_0_s82 +17/+0; A1_1_s82 +7/+0; A1_0_s82 +13/+0; A1_1_s83 +13/+0; M2s_1_s82 +5/+0; A2s2_1_s82 +8/+0; A2s2_0_s82 +5/+0; N0_0_s83 -2/+0; M2p_0_s82 +8/+0; M0_1_s82 +14/+0; A2s2_0_s83 +3/+0; A2p_1_s82 +11/+0; A2s2_1_s83 +4/+0; M2s_1_s83 +4/+0
- 8 + 0 XDG new finish: M2s_1_s82 +1/+1; A2s2_1_s83 +1/+1; A2p_0_s83 +1/+2; A2p_1_s83 +1/+2; M2p_0_s83 +0/+0
- 8 + 0 XDG new prune: M2p_1_s81 -2/+0; N0_0_s83 -2/+0
- 6 + 0 XD new finish: A1_1_s81 +1/+0; M1_1_s81 +1/+0; A2p_1_s81 +1/+2; M0_0_s81 +1/+0; M2p_0_s81 +2/+1; M2s_1_s82 +1/+0; M0_0_s82 +1/+0; A2p_0_s83 +1/+0; M0_0_s83 +1/+0; M2p_1_s83 +1/+2
- 6 + 0 XD new prune: M0_0_s81 -2/+0
- 6 + 0 VR new finish: A1_1_s81 +1/+0; M1_1_s81 +1/+0; A2p_1_s81 +1/+2; M0_0_s81 +1/+0; M2p_0_s81 +2/+1; M2s_1_s82 +1/+0; M0_0_s82 +1/+0; A2p_0_s83 +1/+0; M0_0_s83 +1/+0; M2p_1_s83 +1/+2
- 6 + 0 VR new prune: M0_0_s81 -2/+0
- 6 + 0 VP new finish: A1_1_s81 +1/+0; M1_1_s81 +1/+0; A2p_1_s81 +1/+2; M0_0_s81 +1/+0; M2p_0_s81 +2/+1; M2s_1_s82 +1/+0; M0_0_s82 +1/+0; A2p_0_s83 +1/+0; M0_0_s83 +1/+0; M2p_1_s83 +1/+2
- 6 + 0 VA new finish: A1_1_s81 +1/+0; M1_1_s81 +1/+0; A2p_1_s81 +1/+2; M0_0_s81 +1/+0; M2p_0_s81 +2/+1; M2s_1_s82 +1/+0; M0_0_s82 +1/+0; A2p_0_s83 +1/+0; M0_0_s83 +1/+0; M2p_1_s83 +1/+2
- 6 + 0 XDN new finish: A1_1_s81 +8/+0; M1_1_s81 +9/+1; A1_0_s81 +1/+0; M1_0_s81 +1/+0; A2s2_1_s81 +1/+0; M2s_0_s81 +2/+0; M0_1_s81 +1/+0; M2s_1_s81 +3/+0; A2p_1_s81 +1/+2; M2p_0_s81 +4/+1; M2p_1_s81 +0/+0; M0_0_s81 +1/+0; A1_0_s82 +10/+0; M1_0_s82 +8/+0; A2s2_1_s82 +1/+0; A1_1_s83 +2/+0; A2s2_0_s82 +1/+0; A2p_1_s82 +2/+0; M1_0_s83 +1/+0; M2s_0_s82 +4/+0; A2s2_0_s83 +1/+0; M1_1_s83 +1/+0; M2s_1_s82 +0/+0; M2p_0_s82 +1/+0; M0_0_s82 +3/+0; M0_1_s82 +1/+0; M2s_1_s83 +1/+0; A2p_1_s83 +2/+0; A2p_0_s83 +2/+0; M2s_0_s83 +4/+0; M2p_0_s83 +1/+0; M0_0_s83 +0/+0; M2p_1_s83 +3/+2
- 6 + 0 XDN new prune: A2p_0_s81 +11/+0; M2s_0_s81 +3/+0; M0_0_s81 -2/+0; M1_1_s82 -2/+0; A2s2_1_s82 +5/+0; A1_1_s83 +14/+0; A2s2_0_s82 +4/+0; A2s2_1_s83 +5/+0; A2p_1_s82 +7/+0; M1_0_s83 +10/+0; A2s2_0_s83 +12/+0; M2s_1_s82 +4/+0; N0_0_s83 -2/+0; M0_0_s83 +9/+0; M2p_1_s83 +8/+0
- 6 + 0 VNR new finish: A1_1_s81 +1/+0; M1_1_s81 +1/+0; A1_0_s81 +1/+0; M1_0_s81 +1/+0; A2s2_1_s81 +1/+0; M2s_0_s81 +2/+0; M0_1_s81 +1/+0; M2s_1_s81 +3/+0; A2p_1_s81 +1/+2; M2p_0_s81 +4/+1; M2p_1_s81 +0/+0; M0_0_s81 +1/+0; A2s2_1_s82 +1/+0; A1_1_s83 +2/+0; A2s2_0_s82 +1/+0; A2p_1_s82 +2/+0; M1_0_s83 +1/+0; M2s_0_s82 +4/+0; A2s2_0_s83 +1/+0; M1_1_s83 +1/+0; M2s_1_s82 +0/+0; M2p_0_s82 +1/+0; M0_0_s82 +3/+0; M0_1_s82 +1/+0; M2s_1_s83 +1/+0; A2p_1_s83 +2/+0; A2p_0_s83 +2/+0; M2s_0_s83 +4/+0; M2p_0_s83 +1/+0; M0_0_s83 +0/+0; M2p_1_s83 +3/+2
- 6 + 0 VNR new prune: A1_1_s81 +7/+0; M1_1_s81 +7/+0; A2p_0_s81 +11/+0; M2s_0_s81 +3/+0; M0_0_s81 -2/+0; A1_0_s82 +10/+0; M1_0_s82 +7/+0; M1_1_s82 -2/+0; A2s2_1_s82 +5/+0; A1_1_s83 +14/+0; A2s2_0_s82 +4/+0; A2s2_1_s83 +5/+0; A2p_1_s82 +7/+0; M1_0_s83 +10/+0; A2s2_0_s83 +12/+0; M2s_1_s82 +4/+0; N0_0_s83 -2/+0; M0_0_s83 +9/+0; M2p_1_s83 +8/+0
- 6 + 0 XDG new finish: A1_0_s81 +0/+0; A1_1_s81 +1/+0; M1_1_s81 +1/+0; M0_0_s82 +1/+0; M2s_1_s82 +1/+0; M0_0_s83 -18/+0; M2p_1_s83 +0/+0; M2p_0_s83 +0/+0
- 6 + 0 XDG new prune: M0_0_s81 -2/+0; M2s_1_s81 +0/+0; M0_0_s83 +22/+0
- 5 + 0 XD new finish: A2s2_0_s81 +1/+0; M0_1_s81 +1/+0; A2p_1_s81 +0/+0; A2p_0_s81 +1/+1; M0_0_s81 +1/+0; M2p_0_s81 +1/+1; M2s_0_s81 +1/+1; M2s_1_s82 +1/+0; M2s_0_s82 +1/+0; A2p_1_s82 +1/+0; M2p_0_s82 +1/+2; A2p_0_s82 +1/+2; M2p_1_s82 +0/+0; A1_0_s82 +1/+1; M1_0_s82 +1/+0; M1_1_s83 +1/+0; M2p_0_s83 +1/+0; A2p_1_s83 +2/+1; M0_0_s83 +2/+0; M2p_1_s83 +2/+1
- 5 + 0 XD new prune: A1_0_s81 -2/+0; N0_0_s83 -2/+0; M0_0_s82 +8/+0; M0_1_s82 -2/+0; M2p_0_s83 -2/+0
- 5 + 0 VR new finish: A2s2_0_s81 +1/+0; M0_1_s81 +1/+0; A2p_1_s81 +0/+0; A2p_0_s81 +1/+1; M0_0_s81 +1/+0; M2p_0_s81 +1/+1; M2s_0_s81 +1/+1; M2s_1_s82 +1/+0; M2s_0_s82 +1/+0; A2p_1_s82 +1/+0; M2p_0_s82 +1/+2; A2p_0_s82 +1/+2; M2p_1_s82 +0/+0; A1_0_s82 +1/+1; M1_0_s82 +1/+0; M1_1_s83 +1/+0; M2p_0_s83 +1/+0; A2p_1_s83 +2/+1; M0_0_s83 +2/+0; M2p_1_s83 +2/+1
- 5 + 0 VR new prune: A1_0_s81 -2/+0; N0_0_s83 -2/+0; M0_0_s82 +8/+0; M0_1_s82 -2/+0; M2p_0_s83 -2/+0
- 5 + 0 VP new finish: A2s2_0_s81 +1/+0; M0_1_s81 +1/+0; A2p_1_s81 +0/+0; A2p_0_s81 +1/+1; M0_0_s81 +1/+0; M2p_0_s81 +1/+1; M2s_0_s81 +1/+1; M2s_1_s82 +1/+0; M2s_0_s82 +1/+0; A2p_1_s82 +1/+0; M2p_0_s82 +1/+2; A2p_0_s82 +1/+2; M2p_1_s82 +0/+0; A1_0_s82 +1/+1; M1_0_s82 +1/+0; M1_1_s83 +1/+0; M2p_0_s83 +1/+0; A2p_1_s83 +2/+1; M0_0_s83 +2/+0; M2p_1_s83 +2/+1
- 5 + 0 VA new finish: A2s2_0_s81 +1/+0; M0_1_s81 +1/+0; A2p_1_s81 +0/+0; A2p_0_s81 +1/+1; M0_0_s81 +1/+0; M2p_0_s81 +1/+1; M2s_0_s81 +1/+1; M2s_1_s82 +1/+0; M2s_0_s82 +1/+0; A2p_1_s82 +1/+0; M2p_0_s82 +1/+2; A2p_0_s82 +1/+2; M2p_1_s82 +0/+0; A1_0_s82 +1/+1; M1_0_s82 +1/+0; M1_1_s83 +1/+0; M2p_0_s83 +1/+0; A2p_1_s83 +2/+1; M0_0_s83 +2/+0; M2p_1_s83 +2/+1
- 5 + 0 XDW new finish: N0_0_s81 +1/+0; M1_1_s81 +0/+1; M1_0_s81 -3/+0; M0_0_s81 +1/+0; M0_1_s81 +1/+0; A2s2_1_s81 +1/+0; A2s2_0_s81 +2/+1; M2s_0_s81 +1/+1; A2p_1_s81 +0/+0; M2p_0_s81 +1/+1; A2p_0_s81 +2/+1; M2p_1_s81 +9/+0; M2s_0_s82 +1/+0; A2p_1_s82 +1/+0; M2p_0_s82 +1/+2; N0_0_s83 +1/+0; M0_0_s82 +1/+0; M2s_1_s82 +2/+0; A1_0_s82 +1/+1; M2p_1_s82 +1/+0; M0_1_s82 +0/+0; M0_1_s83 -1/+0; A2p_1_s83 +2/+0; M2p_0_s83 +5/+0; M1_0_s82 +3/+0; A2p_0_s82 +0/+1; M0_0_s83 +2/+0; M2p_1_s83 +3/+1
- 5 + 0 XDW new prune: A1_0_s81 -2/+0; N0_0_s83 -2/+0; M2p_0_s83 -2/+0; M0_0_s83 +14/+0
- 5 + 0 VB new finish: N0_0_s81 +1/+0; M1_1_s81 +0/+1; M1_0_s81 -3/+0; M0_0_s81 +1/+0; M0_1_s81 +1/+0; A2s2_1_s81 +1/+0; A2s2_0_s81 +2/+1; M2s_0_s81 +1/+1; A2p_1_s81 +0/+0; M2p_0_s81 +1/+1; A2p_0_s81 +2/+1; M2p_1_s81 +9/+0; M2s_0_s82 +1/+0; A2p_1_s82 +1/+0; M2p_0_s82 +1/+2; N0_0_s83 +1/+0; M0_0_s82 +1/+0; M2s_1_s82 +2/+0; A1_0_s82 +1/+1; M2p_1_s82 +1/+0; M0_1_s82 +0/+0; M0_1_s83 -1/+0; A2p_1_s83 +5/+0; M2p_0_s83 +5/+0; M1_0_s82 +3/+0; A2p_0_s82 +0/+1; M0_0_s83 +2/+0; M2p_1_s83 +3/+1
- 5 + 0 VC new finish: N0_0_s81 +1/+0; M1_1_s81 +0/+1; M0_0_s81 +1/+0; M0_1_s81 +1/+0; A2s2_1_s81 +1/+0; A2s2_0_s81 +2/+1; M2s_0_s81 +1/+1; A2p_1_s81 +0/+0; M2p_0_s81 +1/+1; A2p_0_s81 +2/+0; M2p_1_s81 +5/+0; M2s_0_s82 +1/+0; A2p_1_s82 +1/+0; M2p_0_s82 +1/+2; N0_0_s83 +1/+0; M0_0_s82 +1/+0; M2s_1_s82 +2/+0; A1_0_s82 +1/+1; M2p_1_s82 +1/+0; M0_1_s82 +0/+0; M0_1_s83 -1/+0; A2p_1_s83 +2/+0; M2p_0_s83 +1/+0; M1_0_s82 +0/+0; A2p_0_s82 +0/+0; M0_0_s83 +2/+0; M2p_1_s83 +3/+1
- 5 + 0 VWR new finish: N0_0_s81 +1/+0; M1_1_s81 +0/+1; M0_0_s81 +1/+0; M0_1_s81 +1/+0; A2s2_1_s81 +1/+0; A2s2_0_s81 +2/+1; M2s_0_s81 +1/+1; A2p_1_s81 +0/+0; M2p_0_s81 +1/+1; A2p_0_s81 +2/+0; M2p_1_s81 +5/+0; M2s_0_s82 +1/+0; A2p_1_s82 +1/+0; M2p_0_s82 +1/+2; N0_0_s83 +1/+0; M0_0_s82 +1/+0; M2s_1_s82 +2/+0; A1_0_s82 +1/+1; M2p_1_s82 +1/+0; M0_1_s82 +0/+0; M0_1_s83 -1/+0; A2p_1_s83 +2/+0; M2p_0_s83 +1/+0; M1_0_s82 +0/+0; A2p_0_s82 +0/+0; M0_0_s83 +2/+0; M2p_1_s83 +3/+1
- 5 + 0 VWR new prune: A1_0_s81 -2/+0; N0_0_s83 -2/+0; M2p_0_s83 -2/+0; M0_0_s83 +14/+0
- 5 + 0 XDN new finish: A1_1_s81 +8/+0; A1_0_s81 +1/+0; N0_1_s81 +1/+0; A2s2_1_s81 +1/+0; A2s2_0_s81 +2/+0; M1_0_s81 +0/+0; M2s_1_s81 +2/+0; A2p_1_s81 +0/+0; A2p_0_s81 +2/+1; M0_1_s81 +2/+0; M2p_0_s81 +1/+1; M0_0_s81 +2/+0; M2s_0_s81 +5/+1; M2p_1_s81 -4/+0; A2s2_0_s83 +1/+0; A2s2_0_s82 +1/+0; M2s_0_s83 +1/+0; A2s2_1_s82 +2/+0; M2s_1_s82 +1/+0; A2s2_1_s83 +3/+0; M2s_1_s83 +4/+0; A2p_1_s82 +3/+0; M2p_0_s82 +1/+2; M2s_0_s82 +5/+0; A2p_0_s83 +2/+0; A2p_0_s82 +4/+2; A1_0_s82 +10/+1; N0_0_s83 +0/+0; M2p_1_s82 +4/+0; M0_0_s82 +1/+0; A1_0_s83 +12/+0; A1_1_s83 +2/+0; M0_1_s83 +1/+0; M1_0_s82 +2/+0; M1_1_s83 +15/+0; M0_1_s82 +17/+0; M2p_0_s83 +4/+0; M0_0_s83 +2/+0; A2p_1_s83 +5/+1; M2p_1_s83 +6/+1
- 5 + 0 XDN new prune: A1_1_s81 +4/+0; A1_0_s81 -2/+0; M1_1_s81 +3/+0; M2p_0_s81 +6/+0; M2s_0_s81 -1/+0; A2s2_0_s83 +18/+0; A2s2_0_s82 +4/+0; A2s2_1_s82 +5/+0; M2p_0_s82 -2/+0; M2s_0_s82 +3/+0; A2p_0_s83 +9/+0; A1_1_s82 +10/+0; N0_0_s83 +21/+0; M0_0_s82 +8/+0; M0_1_s82 -2/+0; M2p_0_s83 -2/+0; M0_0_s83 +7/+0
- 5 + 0 VNR new finish: A1_1_s81 +1/+0; A1_0_s81 +1/+0; N0_1_s81 +1/+0; A2s2_1_s81 +1/+0; A2s2_0_s81 +2/+0; M1_0_s81 +0/+0; M2s_1_s81 +2/+0; A2p_1_s81 +0/+0; A2p_0_s81 +2/+1; M0_1_s81 +2/+0; M2p_0_s81 +1/+1; M0_0_s81 +2/+0; M2s_0_s81 +5/+1; M2p_1_s81 +1/+0; A2s2_0_s83 +1/+0; A2s2_0_s82 +1/+0; M2s_0_s83 +1/+0; A2s2_1_s82 +2/+0; M2s_1_s82 +1/+0; A2s2_1_s83 +3/+0; M2s_1_s83 +4/+0; A2p_1_s82 +3/+0; M2p_0_s82 +1/+2; M2s_0_s82 +5/+0; A2p_0_s83 +2/+0; A2p_0_s82 +4/+2; A1_0_s82 +0/+1; N0_0_s83 +0/+0; M2p_1_s82 +4/+0; M0_0_s82 +1/+0; A1_1_s83 +2/+0; M0_1_s83 +1/+0; M1_0_s82 +2/+0; M1_1_s83 +3/+0; M0_1_s82 +1/+0; M2p_0_s83 +4/+0; M0_0_s83 +2/+0; A2p_1_s83 +5/+1; M2p_1_s83 +6/+1
- 5 + 0 VNR new prune: A1_1_s81 +11/+0; A1_0_s81 -2/+0; M1_1_s81 +3/+0; M2p_0_s81 +6/+0; M2s_0_s81 -1/+0; A2s2_0_s83 +18/+0; A2s2_0_s82 +4/+0; A2s2_1_s82 +5/+0; M2p_0_s82 -2/+0; M2s_0_s82 +3/+0; A2p_0_s83 +9/+0; A1_0_s82 +10/+0; A1_1_s82 +10/+0; N0_0_s83 +21/+0; M0_0_s82 +8/+0; A1_0_s83 +12/+0; M1_1_s83 +12/+0; M0_1_s82 +15/+0; M2p_0_s83 -2/+0; M0_0_s83 +7/+0
- 5 + 0 XDG new finish: M0_0_s81 +1/+0; M0_1_s81 +1/+0; A2p_1_s81 +0/+0; M2s_0_s81 +1/+1; M2p_1_s81 -1/-1; M2s_0_s82 +1/+0; M2s_1_s82 +1/+0; M0_0_s82 +1/+0; A2p_0_s82 +1/+2; A2p_1_s82 +1/+2; M2p_0_s83 +0/+0; A1_0_s82 +1/+1; M0_0_s83 +1/+0; A2p_1_s83 +2/+1; A2p_0_s83 +10/+0
- 5 + 0 XDG new prune: A1_0_s81 -2/+0; N0_0_s83 -2/+0; M0_1_s82 -2/+0; M2p_0_s83 -2/+0; M0_0_s83 +14/+0; M1_1_s83 +11/+0
- 5 + 1 XD leader finish: A2p_1_s81 +1/+1; M2p_1_s81 +1/+1; M2p_0_s83 +4/+0; M1_1_s83 -1/-1; M1_0_s82 +1/+1
- 5 + 1 XD new finish: A1_1_s81 +1/+0; M2p_0_s81 +1/+2; M2p_1_s81 +2/+2; M2s_1_s82 +1/+0; A2p_1_s83 +1/+0; A1_1_s83 +1/+0; M2p_0_s83 +1/+2; M2p_1_s83 +1/+2
- 5 + 1 XD new prune: M2p_1_s83 +12/+0
- 5 + 1 VR leader finish: A2p_1_s81 +1/+1; M2p_1_s81 +1/+1; M1_1_s83 -1/-1; M1_0_s82 +1/+1
- 5 + 1 VR new finish: A1_1_s81 +1/+0; A2p_1_s81 +2/+2; M2p_0_s81 +1/+2; A1_1_s83 +1/+0; A2p_0_s83 +1/+1; M2p_0_s83 +1/+0; M2p_1_s82 +1/+0; M2p_1_s83 +1/+2
- 5 + 1 VR new prune: A2s2_0_s81 +4/+0; M2p_1_s83 +12/+0
- 5 + 1 VP leader finish: A2p_1_s81 +1/+1; M2p_1_s81 +1/+1; M1_1_s83 -1/-1; M1_0_s82 +1/+1
- 5 + 1 VP leader prune: N0_0_s83 -2/+0
- 5 + 1 VP new finish: A1_1_s81 +1/+0; A2s2_0_s81 +4/+0; M2p_0_s81 +1/+2; M2s_1_s82 +1/+0; A2p_0_s83 +1/+1; M2p_0_s83 +1/+1; A1_1_s83 +1/+0; A2p_1_s83 +1/+1; M2p_1_s82 +1/+0; M2p_1_s83 +1/+2
- 5 + 1 VA leader finish: A2p_1_s81 +1/+1; M2p_1_s81 +1/+1; M2p_0_s83 +4/+1; M1_0_s82 +1/+1; M1_1_s83 -1/-1
- 5 + 1 VA leader prune: N0_0_s83 -2/+0
- 5 + 1 VA new finish: A1_1_s81 +1/+0; M2p_0_s81 +1/+2; A2p_1_s81 +1/+2; M2p_1_s81 +0/+0; A2s2_1_s83 +1/+1; A1_1_s83 +1/+0; A2p_0_s83 +1/+0; M2p_1_s82 +1/+0; M2p_1_s83 +1/+2
- 5 + 1 VAL new finish: A1_1_s81 +1/+0; M2p_0_s81 +1/+2; A2p_1_s83 +1/+1; A2p_0_s83 +1/+1; A1_1_s83 +1/+0; M2p_0_s83 +1/+2; M2p_1_s82 +1/+0; M2p_1_s83 +1/+2
- 5 + 1 VNR leader finish: A2p_1_s81 +1/+1; M1_1_s83 -1/-1; M1_0_s82 +1/+1
- 5 + 1 VNR new finish: A1_1_s81 +2/+0; M1_0_s81 +4/+0; M0_0_s81 +1/+0; A2s2_0_s81 +2/+0; A2s2_1_s81 +19/+0; M2s_1_s81 +2/+0; M2s_0_s81 +2/+0; M2p_0_s81 +0/+2; A2p_1_s81 +2/+0; M2p_1_s81 +3/+0; A2s2_0_s82 +0/+0; A2s2_1_s82 +2/+0; A2s2_0_s83 +1/+0; M2s_1_s82 +2/+0; M2s_0_s82 +5/+0; A2p_1_s82 +1/+0; A1_1_s83 +3/+0; M2p_0_s82 +0/+0; A2p_1_s83 +3/+2; N0_0_s83 +1/+0; M2p_0_s83 +1/+0; M0_0_s82 +2/+0; A2p_0_s83 +3/+0; M1_0_s83 +1/+0; M2p_1_s82 +2/+0; M0_0_s83 +2/+0; M2p_1_s83 +5/+0
- 5 + 1 VNR new prune: A1_1_s81 +7/+0; M1_1_s81 +7/+0; A2s2_0_s81 +4/+0; A2s2_1_s81 +8/+0; A2p_0_s81 +6/+0; M2p_0_s81 +7/+0; A2s2_0_s82 +10/+0; A2s2_1_s83 +5/+0; A2s2_1_s82 +3/+0; M2s_1_s83 +5/+0; A2s2_0_s83 +30/+0; M2s_1_s82 +5/+0; M2s_0_s82 +5/+0; A2p_1_s82 +4/+0; A1_0_s82 +10/+0; A1_1_s83 +10/+0; M2p_0_s82 +9/+0; A2p_1_s83 +9/+0; M1_0_s83 +13/+0; M1_0_s82 +10/+0
- 5 + 1 VNRL new finish: A1_1_s81 +2/+0; M1_0_s81 +4/+0; M0_0_s81 +1/+0; M2s_1_s81 +2/+0; A2s2_0_s81 +1/+0; A2s2_1_s81 +20/+0; M2s_0_s81 +2/+0; A2p_1_s81 +2/+0; M2p_0_s81 +1/+2; M2p_1_s81 +1/+0; A2s2_0_s83 +1/+0; A2s2_1_s82 +2/+0; A2s2_0_s82 +1/+0; M2s_1_s82 +1/+0; M2s_0_s82 +1/+0; A2p_1_s82 +1/+0; M2p_0_s83 +2/+0; M2p_0_s82 +1/+0; A1_1_s83 +3/+0; A2p_1_s83 +2/+0; A2p_0_s83 +4/+2; M0_0_s82 +2/+0; M1_0_s83 +1/+0; M0_0_s83 +2/+0; M2p_1_s83 +5/+0
- 5 + 1 VNRL new prune: A1_1_s81 +7/+0; M1_1_s81 +7/+0; A2s2_0_s81 +4/+0; A2s2_1_s81 +7/+0; A2p_0_s81 +6/+0; A2p_1_s81 +6/+0; M2p_0_s81 +7/+0; A2s2_0_s83 +12/+0; A2s2_1_s82 +3/+0; A2s2_1_s83 +5/+0; M2s_1_s83 +18/+0; A2s2_0_s82 +4/+0; M2s_1_s82 +5/+0; M2s_0_s82 +16/+0; A2p_1_s82 +4/+0; M2p_0_s83 +5/-1; A1_1_s83 +10/+0; A1_0_s82 +10/+0; M1_0_s83 +13/+0; M1_0_s82 +10/+0
- 5 + 1 XDG leader finish: A2p_1_s81 +1/+1; M1_0_s82 +1/+1; M1_1_s83 -1/-1
- 5 + 1 XDG leader prune: A2p_1_s82 +0/+0
- 5 + 1 XDG new finish: A1_1_s81 +1/+0; M2p_1_s81 +1/+0; M2s_0_s82 +1/+0; M2s_1_s82 +1/+0; A1_1_s83 +1/+0; M2p_0_s83 +1/+2; M2p_1_s83 +1/+2
- 5 + 1 XDG new prune: A2p_1_s82 +7/+0; M2p_1_s83 +12/+0

## 6. The factorial cells: kept meters and cabinet lines, and what each step adds with the others on or off

Within a search group (XD, VR, VP, VA; XDW, VWR, VB, VC; XDN, VNR) trees differ by the end steps alone. Pass swaps and re-selection change the search, so their effect includes the search's.

### 2 x 2 x 2 (pass swaps x root swap x prune), 8 + 0

| arm | pass swaps | root swap | prune | kept meters | cabinet lines | exact trees | false lines |
| --- | :---: | :---: | :---: | ---: | ---: | ---: | ---: |
| XD | on | on | on | 2946 | 56 | 37 | 6 |
| VR | on | off | on | 2946 | 56 | 37 | 6 |
| VP | on | on | off | 2950 | 56 | 38 | 6 |
| VA | on | off | off | 2950 | 56 | 38 | 6 |
| XDW | off | on | on | 2943 | 55 | 36 | 7 |
| VWR | off | off | on | 2943 | 54 | 36 | 8 |
| VB | off | on | off | 2947 | 55 | 37 | 7 |
| VC | off | off | off | 2947 | 54 | 37 | 8 |

- kept meters: root swap adds +0 with pass swaps on, +0 with them off (prune on); +0 / +0 with prune off. Prune adds -4 with pass swaps on, -4 off (root swap on). Pass swaps (search included) add +3 with both end steps on, +3 with both off.

- cabinet lines: root swap adds +0 with pass swaps on, +1 with them off (prune on); +0 / +1 with prune off. Prune adds +0 with pass swaps on, +0 off (root swap on). Pass swaps (search included) add +1 with both end steps on, +2 with both off.

### 2 x 2 x 2 (pass swaps x root swap x prune), 5 + 0

| arm | pass swaps | root swap | prune | kept meters | cabinet lines | exact trees | false lines |
| --- | :---: | :---: | :---: | ---: | ---: | ---: | ---: |
| XD | on | on | on | 2868 | 40 | 20 | 32 |
| VR | on | off | on | 2868 | 40 | 20 | 32 |
| VP | on | on | off | 2868 | 40 | 21 | 34 |
| VA | on | off | off | 2868 | 40 | 21 | 34 |
| XDW | off | on | on | 2852 | 38 | 20 | 27 |
| VWR | off | off | on | 2844 | 36 | 20 | 29 |
| VB | off | on | off | 2847 | 38 | 21 | 29 |
| VC | off | off | off | 2836 | 36 | 21 | 31 |

- kept meters: root swap adds +0 with pass swaps on, +8 with them off (prune on); +0 / +11 with prune off. Prune adds +0 with pass swaps on, +5 off (root swap on). Pass swaps (search included) add +16 with both end steps on, +32 with both off.

- cabinet lines: root swap adds +0 with pass swaps on, +2 with them off (prune on); +0 / +2 with prune off. Prune adds +0 with pass swaps on, +0 off (root swap on). Pass swaps (search included) add +2 with both end steps on, +4 with both off.

### 2 x 2 (re-selection x root swap), 8 + 0

| arm | re-selection | root swap | kept meters | cabinet lines | exact trees | false lines |
| --- | :---: | :---: | ---: | ---: | ---: | ---: |
| XD | on | on | 2946 | 56 | 37 | 6 |
| VR | on | off | 2946 | 56 | 37 | 6 |
| XDN | off | on | 2934 | 55 | 36 | 8 |
| VNR | off | off | 2937 | 56 | 37 | 7 |

### 2 x 2 (re-selection x root swap), 6 + 0

| arm | re-selection | root swap | kept meters | cabinet lines | exact trees | false lines |
| --- | :---: | :---: | ---: | ---: | ---: | ---: |
| XD | on | on | 2938 | 49 | 29 | 15 |
| VR | on | off | 2938 | 49 | 29 | 15 |
| XDN | off | on | 2943 | 49 | 29 | 15 |
| VNR | off | off | 2941 | 48 | 28 | 16 |

### 2 x 2 (re-selection x root swap), 5 + 0

| arm | re-selection | root swap | kept meters | cabinet lines | exact trees | false lines |
| --- | :---: | :---: | ---: | ---: | ---: | ---: |
| XD | on | on | 2868 | 40 | 20 | 32 |
| VR | on | off | 2868 | 40 | 20 | 32 |
| XDN | off | on | 2874 | 40 | 22 | 26 |
| VNR | off | off | 2880 | 40 | 22 | 25 |

### 2 x 2 (re-selection x root swap), 5 + 1

| arm | re-selection | root swap | kept meters | cabinet lines | exact trees | false lines |
| --- | :---: | :---: | ---: | ---: | ---: | ---: |
| XD | on | on | 2968 | 53 | 40 | 8 |
| VR | on | off | 2964 | 53 | 40 | 8 |
| VNR | off | off | 2963 | 52 | 39 | 9 |

## 7. Probing (5 + 1): the new tree's end steps against the previous leader's refinement

At a probing day's end the tree identified on all data gets the end steps (new tree), and the day's leader is refined on the updated data (polish with moves of at least m, root swap and prune as the arm has them); the leader is kept unless the new tree beats it by m. V removes its steps from the new tree only; VL also from the leader's refinement.

| arm | days | new tree: root swap changed / prune cuts (true / false) / polish moves | leader: root swap changed / prune cuts (true / false) / polish moves | leader kept | final kept meters vs the 5 + 0 start: better / worse / equal |
| --- | ---: | --- | --- | ---: | --- |
| XD | 48 | 0 / 1 / 9 | 5 / 0 / 0 | 46 | 26 / 1 / 21 |
| VR | 48 | 0 / 2 / 9 | 4 / 0 / 0 | 46 | 26 / 1 / 21 |
| VP | 48 | 1 / 0 / 9 | 4 / 1 / 0 | 45 | 24 / 1 / 23 |
| VA | 48 | 0 / 0 / 10 | 5 / 1 / 0 | 45 | 24 / 1 / 23 |
| VAL | 48 | 0 / 0 / 8 | 0 / 0 / 0 | 46 | 24 / 0 / 24 |
| VNR | 48 | 0 / 23 / 59 | 3 / 0 / 0 | 46 | 24 / 1 / 23 |
| VNRL | 48 | 0 / 23 / 51 | 0 / 0 / 0 | 46 | 24 / 0 / 24 |
| XDG | 48 | 0 / 2 / 7 | 3 / 1 / 0 | 46 | 25 / 1 / 22 |

Pairs that differ at the day's end only (same starts):

- VA vs VAL: trees differ in 5 of 48 cases.
  - A2p_1_s81: kept 74 vs 73 of 74, cabinets 2 vs 1; hours identical: False; leader kept True vs True; leader's root swap changed True vs False, prune cuts 0 vs 0
  - M2p_1_s81: kept 74 vs 73 of 74, cabinets 2 vs 1; hours identical: False; leader kept True vs True; leader's root swap changed True vs False, prune cuts 0 vs 0
  - M2p_0_s83: kept 73 vs 69 of 74, cabinets 1 vs 0; hours identical: False; leader kept True vs True; leader's root swap changed True vs False, prune cuts 0 vs 0
  - M1_0_s82: kept 52 vs 51 of 52, cabinets 1 vs 0; hours identical: True; leader kept True vs True; leader's root swap changed True vs False, prune cuts 0 vs 0
  - M1_1_s83: kept 51 vs 52 of 52, cabinets 0 vs 1; hours identical: True; leader kept True vs True; leader's root swap changed True vs False, prune cuts 0 vs 0

- VNR vs VNRL: trees differ in 3 of 48 cases.
  - A2p_1_s81: kept 74 vs 73 of 74, cabinets 2 vs 1; hours identical: False; leader kept True vs True; leader's root swap changed True vs False, prune cuts 0 vs 0
  - M1_1_s83: kept 51 vs 52 of 52, cabinets 0 vs 1; hours identical: True; leader kept True vs True; leader's root swap changed True vs False, prune cuts 0 vs 0
  - M1_0_s82: kept 52 vs 51 of 52, cabinets 1 vs 0; hours identical: True; leader kept True vs True; leader's root swap changed True vs False, prune cuts 0 vs 0

The leader entering the day end (targets.lead_tree) and the final tree, pair by pair:
- XD vs VR: same start 48, same leader into the day end 48, same final tree 47 of 48
- XD vs VP: same start 43, same leader into the day end 48, same final tree 47 of 48
- XD vs VA: same start 43, same leader into the day end 48, same final tree 47 of 48
- VA vs VAL: same start 48, same leader into the day end 48, same final tree 43 of 48
- VNR vs VNRL: same start 48, same leader into the day end 47, same final tree 45 of 48
- VAL vs VNRL: same start 40, same leader into the day end 47, same final tree 48 of 48

## 8. Reproduction: XD here against XD in phases N and M (same code path, the same cases)

| point | against | cases | identical trees | kept: here better / worse / equal | net kept |
| --- | --- | ---: | ---: | --- | ---: |
| 8 + 0 | N (XDrep) | 48 | 48 | 0 / 0 / 48 | +0 |
| 8 + 0 | M | 48 | 48 | 0 / 0 / 48 | +0 |
| 6 + 0 | M | 48 | 48 | 0 / 0 / 48 | +0 |
| 5 + 0 | M | 48 | 46 | 1 / 1 / 46 | +8 |
| 5 + 1 | M | 48 | 47 | 0 / 1 / 47 | -2 |

## 9. Wrong certificates: the full check (every false cabinet line, wrong_cert_check.py)

| point | XD | VR | VP | VA | VAL | VNR | VNRL | XDN | XDW | VB | VC | VWR | XDG |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 + 0 | 0 of 3 false | 0 of 3 false | 0 of 3 false | 0 of 3 false | - | 0 of 4 false | - | 0 of 5 false | 0 of 4 false | 0 of 4 false | 0 of 5 false | 0 of 5 false | 0 of 5 false |
| 6 + 0 | 0 of 11 false | 0 of 11 false | 0 of 11 false | 0 of 11 false | - | 0 of 12 false | - | 0 of 11 false | - | - | - | - | 0 of 7 false |
| 5 + 0 | 0 of 19 false | 0 of 19 false | 0 of 20 false | 0 of 20 false | (= VA / VNR) | 0 of 19 false | (= VA / VNR) | not in the check | not in the check | not in the check | not in the check | not in the check | 0 of 12 false |
| 5 + 1 | 0 of 7 false | 0 of 7 false | 0 of 7 false | 0 of 6 false | 0 of 9 false | 0 of 8 false | 0 of 9 false | - | - | - | - | - | 0 of 6 false |

Cells: wrong certificates of the false cabinet lines tested (every false cabinet line of every tree that carries certificates). Files with trees tested: 30 of 52 (o_wrong_part1.log: 13 files, wrong_par.sh: 39; the 22 starts files hold no rung with a probing day, and the check reads only those). 'not in the check': the check reads only rungs with a probing day, so the 5 + 0 starts of arms not carried to 5 + 1 were not tested (their rows' own fields: 0 wrong).

## 10. Every case where an arm's kept meters differ from XD's


### 8 + 0

| case | XD | VR | VP | VA | XDW | VB | VC | VWR | XDN | VNR | XDG |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| A2p_1_s81 | 74/74, cab 2/2 | = | = | = | = | = | = | = | **71**, cab 1 | = | = |
| M2p_0_s81 | 74/74, cab 2/2 | = | = | = | **71**, cab 1 | **71**, cab 1 | **71**, cab 0 | **71**, cab 0 | = | = | = |
| M2p_1_s81 | 46/74, cab 0/2 | = | **48**, cab 0 | **48**, cab 0 | = | **48**, cab 0 | **48**, cab 0 | = | = | = | **65**, cab 0 |
| M2p_1_s83 | 72/74, cab 2/2 | = | = | = | = | = | = | = | **63**, cab 2 | **63**, cab 2 | **53**, cab 0 |
| N0_0_s83 | 53/55, cab 0/0 | = | **55**, cab 0 | **55**, cab 0 | = | **55**, cab 0 | **55**, cab 0 | = | = | = | = |

### 6 + 0

| case | XD | VR | VP | VA | XDN | VNR | XDG |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A1_0_s81 | 51/52, cab 1/1 | = | = | = | = | = | **19**, cab 0 |
| A2p_0_s83 | 73/74, cab 0/2 | = | = | = | = | = | **30**, cab 0 |
| M0_0_s81 | 53/55, cab 0/0 | = | **55**, cab 0 | **55**, cab 0 | = | = | = |
| M1_0_s81 | 48/52, cab 0/1 | = | = | = | = | = | **19**, cab 0 |
| M1_0_s82 | 49/52, cab 0/1 | = | = | = | = | **48**, cab 0 | = |
| M1_1_s81 | 52/52, cab 1/1 | = | = | = | = | **51**, cab 0 | = |
| M2p_0_s81 | 73/74, cab 1/2 | = | = | = | = | = | **30**, cab 0 |
| M2p_0_s83 | 67/74, cab 0/2 | = | = | = | **72**, cab 0 | **72**, cab 0 | = |
| M2p_1_s83 | 70/74, cab 2/2 | = | = | = | = | = | **30**, cab 0 |
| M2s_1_s81 | 67/68, cab 2/2 | = | = | = | = | = | **55**, cab 1 |

### 5 + 0

| case | XD | VR | VP | VA | XDW | VB | VC | VWR | XDN | VNR | XDG |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| A1_0_s81 | 49/52, cab 1/1 | = | **51**, cab 1 | **51**, cab 1 | = | **51**, cab 1 | **51**, cab 1 | = | = | = | = |
| A2p_0_s81 | 73/74, cab 1/2 | = | = | = | **70**, cab 1 | **70**, cab 1 | **70**, cab 0 | **70**, cab 0 | = | = | **30**, cab 0 |
| A2p_0_s82 | 74/74, cab 2/2 | = | = | = | **70**, cab 1 | **70**, cab 1 | **70**, cab 0 | **70**, cab 0 | = | = | = |
| A2p_0_s83 | 73/74, cab 0/2 | = | = | = | = | = | = | = | = | = | **56**, cab 0 |
| A2p_1_s82 | 68/74, cab 0/2 | = | = | = | = | = | = | = | = | = | **72**, cab 2 |
| A2p_1_s83 | 68/74, cab 1/2 | = | = | = | **52**, cab 0 | **55**, cab 0 | **52**, cab 0 | **52**, cab 0 | = | = | **65**, cab 1 |
| A2s2_0_s81 | 66/68, cab 2/2 | = | = | = | **68**, cab 2 | **68**, cab 2 | **68**, cab 2 | **68**, cab 2 | **68**, cab 2 | **68**, cab 2 | **68**, cab 2 |
| M0_0_s82 | 53/55, cab 0/0 | = | **45**, cab 0 | **45**, cab 0 | **55**, cab 0 | **55**, cab 0 | **55**, cab 0 | **55**, cab 0 | **55**, cab 0 | **55**, cab 0 | **55**, cab 0 |
| M0_0_s83 | 51/55, cab 0/0 | = | = | = | **53**, cab 0 | **39**, cab 0 | **39**, cab 0 | **53**, cab 0 | **53**, cab 0 | **53**, cab 0 | **53**, cab 0 |
| M0_1_s82 | 52/55, cab 0/0 | = | **54**, cab 0 | **54**, cab 0 | = | = | = | = | = | **53**, cab 0 | = |
| M1_0_s81 | 43/52, cab 0/1 | = | = | = | = | = | **46**, cab 0 | **46**, cab 0 | = | = | **19**, cab 0 |
| M1_0_s82 | 45/52, cab 0/1 | = | = | = | = | = | **42**, cab 0 | **42**, cab 0 | = | = | = |
| M1_1_s81 | 52/52, cab 1/1 | = | = | = | **50**, cab 1 | **50**, cab 1 | **50**, cab 1 | **50**, cab 1 | = | = | = |
| M1_1_s82 | 50/52, cab 0/1 | = | = | = | = | = | = | = | = | = | **19**, cab 0 |
| M2p_0_s83 | 66/74, cab 0/2 | = | **68**, cab 0 | **68**, cab 0 | **70**, cab 0 | **72**, cab 0 | **68**, cab 0 | = | = | = | **65**, cab 0 |
| M2p_1_s81 | 48/74, cab 0/2 | = | = | = | **49**, cab 0 | **49**, cab 0 | **45**, cab 0 | **45**, cab 0 | = | **53**, cab 0 | **69**, cab 0 |
| M2p_1_s82 | 70/74, cab 0/2 | = | = | = | = | = | = | = | = | = | **57**, cab 0 |
| M2p_1_s83 | 66/74, cab 1/2 | = | = | = | = | = | = | = | = | = | **63**, cab 1 |
| M2s_0_s81 | 64/68, cab 1/2 | = | = | = | = | = | = | = | = | = | **53**, cab 1 |
| M2s_1_s82 | 67/68, cab 2/2 | = | = | = | **65**, cab 2 | **65**, cab 2 | **65**, cab 2 | **65**, cab 2 | = | = | = |
| N0_0_s83 | 53/55, cab 0/0 | = | **55**, cab 0 | **55**, cab 0 | = | **55**, cab 0 | **55**, cab 0 | = | = | = | = |

### 5 + 1

| case | XD | VR | VP | VA | VAL | VNR | VNRL | XDG |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| A2p_1_s81 | 74/74, cab 2/2 | = | = | = | **73**, cab 1 | = | **73**, cab 1 | = |
| A2p_1_s83 | 68/74, cab 1/2 | = | = | = | = | = | = | **70**, cab 1 |
| M1_0_s82 | 52/52, cab 1/1 | = | = | = | **51**, cab 0 | = | **51**, cab 0 | = |
| M1_1_s83 | 51/52, cab 0/1 | = | = | = | **52**, cab 1 | = | **52**, cab 1 | = |
| M2p_0_s83 | 73/74, cab 0/2 | **69**, cab 0 | **69**, cab 0 | **73**, cab 1 | **69**, cab 0 | **69**, cab 0 | **69**, cab 0 | **69**, cab 0 |
| M2p_1_s81 | 74/74, cab 2/2 | = | = | = | **73**, cab 1 | **73**, cab 1 | **73**, cab 1 | **73**, cab 1 |
| M2p_1_s83 | 70/74, cab 1/2 | = | = | = | = | = | = | **74**, cab 2 |
| M2s_0_s81 | 67/68, cab 1/2 | = | = | = | = | = | = | **68**, cab 2 |
