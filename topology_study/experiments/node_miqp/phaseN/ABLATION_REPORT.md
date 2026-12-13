# Phase N: why each part of XD works or fails

The ablation of XD (the third freeze, `freeze-20261213` on 7eed1a4) on development seeds 81-83 (48 cases) at 8 + 0,
with the wide-node price also at 6 + 0 and 5 + 0. Rows: this folder (box run 2026-12-13 12:02-16:17 UTC, 22 groups,
all exit 0). Tables: `n_ablation_tables.md` (full and solver-controlled, solver per step, repeats, traces, every
differing case) and `n_8d_all_compare.md` (the standard comparison with the builders and the proved split). The
reading was fixed in EXPERIMENTS.md (phase N, "Refinements") before any row existed. Seeds 93-94 are untouched.

**MAST accuracy** = meters kept in the root-preserving maximum agreement subtree with the truth, over all meters
(pooled). **Right paths** = meters whose whole set of lines to the transformer is right. **Behind cabinets** = the
same for meters behind a cabinet line. A **cabinet line** is a true line that groups several laterals (the "root
lines"). A tree is **search-stopped** if a tree or node MIQP of the topology search (first tree, generation,
re-selection, swaps, root swap) stopped at its time limit. The certificate's own solves are counted apart.

## 1. The answer in one table

| part | what it is for | what the rows show at 8 + 0 | verdict |
| --- | --- | --- | --- |
| node search (generation's node MIQP; SBD has none) | create lines no candidate pool holds: unions of a node's children, cabinet lines above all | without it: 0 of 60 cabinet lines, MAST 57.4% (XD 98.6%), worse in 36 of 48 cases, better in none | **necessary**: the core of the method |
| wide-node price (EBIC, γ = 0.5; XDP) | stop the best of the 2^c - c - 2 unions at a wide node from entering on noise | without it: one false wide line (11-32 meters) enters in 8 cases, costing 7-27 meters each; MAST 95.4%; p = 0.02 full, 0.008 proved. Cost: two small true lines (3 meters) removed by prune. Benefit holds at 6 + 0 and 5 + 0 (pooled +1.9 and +2.0 points) | **necessary**; a known cost on small lines |
| polish (end steps; XDE) | put boundary meters on the right side of two sibling lines | without it: 8 fewer exact cabinet lines (48 vs 56), right paths 87.4% vs 95.4%, behind cabinets 78.0% vs 92.5%; MAST unchanged (a near miss costs 1 meter in MAST) | **necessary** for exact cabinet lines |
| vote pool (XD1) | keep the first tree MIQP small enough to prove | without it: first tree MIQP proved in 5 of 48 (vs 48), first-tree step 19.5 vs 2.2 min, run time x2.1; final trees identical in 45 of 48 | **justified by tractability** |
| pass swaps (XDW) | replace a line by a better one with what later passes know | without it: one cabinet line lost in a fully proved case (M2p_0 s81, -3 meters); run time -39% (8.3 vs 13.5 min) | **trade-off**: one proved cabinet line in 48 vs 39% of the run time |
| exact search at wide nodes (XDG: greedy unions in generation and swaps; the root swap and the certificate keep the node MIQP) | the best union at a node with more than 9 children, with a bound | identical trees in 46 of 48; the 2 others are the two M2p_1 cases where XD's node MIQPs stopped (gaps up to 159 H): one better, one worse (-2 cabinet lines); run time -45% | **no accuracy benefit shown at 8 + 0**; supported by its guarantee (the standing rule keeps greedy as a labelled baseline) |
| selection (re-selection tree MIQP per pass; XDN) | drop lines the new ones make redundant, early | without it: identical trees in 47 of 48; the false lines it removes (56) are removed later by swaps, polish and prune; +10% run time, 7 vs 5 search-stopped trees | **redundant for accuracy at 8 + 0** (a substitute); weak tractability support |
| root swap (end steps) | find a cabinet line the passes missed | changed the tree in 0 of 48 at 8 + 0 and 0 of 48 at 6 + 0 (XDP rows); ~22 s per tree | **no effect shown** at 8 + 0 or 6 + 0 |
| decided step (already off in XD) | - | SBD = SB in all 48 trees: the decided step does nothing in SB | the registered SB comparison stands; SBD adds nothing |

Nothing here changes the method: XD stays as tagged unless you decide otherwise (section 6).

## 2. First, the noise floor: the runs reproduce exactly at 8 + 0

The refinements asked for full-sample and solver-controlled comparisons and for 3-5 paired repeats where results
might be noise. The answer is that at 8 + 0 there is no run-to-run noise to control:

- XD's repeat in this batch (XDrep) has the same tree as phase M's XD in **48 of 48** cases.
- The repeat picker chose 14 case-arm pairs (12 substantial differences with a stopped solve, 2 fully proved
  controls; no XD inconsistency existed to pick). Each ran 3 more times, arm and XD side by side: **all 84 trees equal
  their first run**.
- Why, although 13 node MIQPs stop at their 240 s limit: in every repeated case, every stopped solve reaches the
  **same incumbent** in every run; only its bound differs (by up to 63 H). The incumbent is found long before the limit; the limit only stops the
  proof. Gurobi runs with one thread and a fixed seed.
- At fewer days it is not exact: XDP (this batch) against XSF (phase L), the same method, agree in 47 of 48 at 6 + 0
  and 46 of 48 at 5 + 0. The 3 differing cases are M2p cases (74 meters, nodes of 24-26 children) with stopped
  generation MIQPs (gaps 75-134 H); the root swap changed nothing there, so XSF's leftover root price is not the cause.
  This agrees with the phase M follow-up (913c436): the noise lives in stopped wide-node solves of the M2p cases at
  fewer days.

So every difference below is a systematic effect of the part that was turned off. "Solver-controlled" then means
something else: whether the difference rests on a solve that was proved optimal, or on a reproducible but unproved
incumbent. Both readings are given.

## 3. The numbers

Each arm against XDrep on the same 48 cases (8 + 0; better / worse / equal in kept meters; p = one-sided sign test).

| arm | part off | MAST % (A / M / all) | better / worse / equal | p (worse) | right paths % | behind cabinets % | cabinet lines | false lines | certified | minutes mean / max | search-stopped |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | --- | ---: |
| XD (repeat) | - | 99.8 / 97.4 / 98.6 | - | - | 95.4 | 92.5 | 56 / 60 | 6 | 27 of 56 | 13.5 / 56 | 5 |
| XDG | exact search at wide nodes | 99.8 / 97.4 / 98.6 | 1 / 1 / 46 | 0.75 | 93.8 | 89.4 | 54 | 8 | 27 of 54 | 7.4 / 17 | 1 |
| XD1 | vote pool | 99.1 / 98.9 / 99.0 | 1 / 2 / 45 | 0.50 | 95.6 | 92.8 | 57 | 8 | 27 of 57 | 28.2 / 40 | 43 |
| XDN | selection | 99.6 / 97.4 / 98.5 | 0 / 1 / 47 | 0.50 | 94.4 | 90.6 | 55 | 7 | 27 of 55 | 14.9 / 61 | 7 |
| XDW | pass swaps | 99.8 / 97.2 / 98.5 | 0 / 1 / 47 | 0.50 | 94.7 | 91.1 | 55 | 7 | 27 of 55 | 8.3 / 28 | 5 |
| XDE | end steps | 99.7 / 97.4 / 98.6 | 2 / 5 / 41 | 0.23 | 87.4 | 78.0 | 48 | 19 | 26 of 48 | 12.9 / 52 | 5 |
| XDP | wide-node price | 97.3 / 93.5 / 95.4 | 1 / 8 / 39 | **0.020** | 91.8 | 92.0 | 58 | 13 | 27 of 58 | 13.1 / 34 | 5 |
| SBD | node search | 59.8 / 55.1 / 57.4 | 0 / 36 / 12 | **1e-11** | 42.0 | 0.0 | 0 | 13 | N/A | 4.9 / 10 | 0 |
| X240 (phase H) | decided step on | 99.8 / 97.2 / 98.5 | 0 / 2 / 46 | 0.25 | 95.3 | 92.3 | 56 | 5 | 27 of 56 | 12.2 / 52 | 4 |
| XSF (phase L) | price and decided step | identical to XDP in all 48 trees | | | | | | | | 12.2 / 27 | 7 |
| SB (phase H) | registered basic | identical to SBD in all 48 trees | | | | | | | N/A | 4.4 / 9 | 0 |
| best builder by truth | - | 18.2 (pooled) | | | | | 0 | | | | |

*Solver-controlled* (no search-stopped tree in either arm; 43 cases for most arms): XDG 0 / 0 / 43, XDN 0 / 0 / 41,
XDW 0 / 1 / 42 (the lost cabinet line is in a proved case), XDE 1 / 4 / 38, XDP **0 / 7 / 36** (p = 0.008), SBD
0 / 32 / 11. XD1 leaves only 5 such cases (its first tree MIQP stops in 43), all equal. Wrong certificates: 0 in every
arm (abl_wrong.log).

## 4. Why each part works or fails

### 4.1 The node search: the only step that finds cabinet lines

The vote pool held **0 of the 60 cabinet lines** in all 48 cases (57 candidates on average; it holds 975 of the 1080
true lines). Even without the vote pool (XD1, ~240 candidates) only 3 of 60 are candidates. Cabinet lines join
laterals that local votes never pair, so no tree MIQP over a candidate pool can choose them: the first tree keeps
57.9% of meters in MAST.

Generation's node MIQP asks the data directly which union of a node's children forms a line. In XD it added 72 true
and 27 false lines, **40 of them cabinet lines**; the pass swaps and polish bring the total to 56. SBD (the registered
SB, without any node step) ends at 0 cabinet lines and 57.4% MAST, worse in 36 cases and better in none, with or
without the decided step.

### 4.2 The wide-node price: a multiple-comparison correction, and its cost

At a node with c children the node MIQP picks the best of 2^c - c - 2 unions. Even with no true union present, the
best of 65,000 candidates (c = 16) gains something by fitting noise. The price γ ln(2^c - c - 2) (the extended BIC of
Chen and Chen, 2008; 3.5 H at c = 10, 5.5 H at 16, 6.9 H at 20) charges for that selection effect: it grows with the
log of the number of unions searched. It applies only at
nodes wider than 9 children.

The rows show the effect exactly where theory puts it. In all 8 cases where XDP is worse, it adds **one false wide
line** (11-32 meters). In XD the best unions the price kept out at those nodes gained only **0.07-4.24 H** (13 of 15
under 3 H), below the price (3.5-5.9 H). Each such line costs 7-27 meters of MAST. The unions both arms accept gain
15-59 H and pass the price easily.

The price's cost is on small true lines. Prune charges the same price to any line at a wide node, whatever its size.
At 8 + 0 it removed two true 3-meter lines (rise 5.2-5.3 H, price 6.2 H; -2 meters each). The more days are cut, the
smaller their gains:

| point | XDP worse (each with a false wide line only in XDP) | XDP better | of which a small true line (3-5 meters) kept | pooled MAST XD / XDP |
| --- | ---: | ---: | ---: | --- |
| 8 + 0 | 8 | 1 | 0 (the 1 is M2p_1 s81, below) | 98.6 / 95.4 |
| 6 + 0 | 6 | 3 | 2 (the third is M2p_0 s83, a noise case of section 2) | 98.3 / 96.4 |
| 5 + 0 | 8 | 9 | 6 (the others: M2p_1 s81, A2p_1 s83, M2p_0 s83) | 95.7 / 93.7 |

At 5 + 0 the sign test is even (9 / 8), but the losses are not alike. The price's losses are 1-2 meters (a small line);
the losses it prevents are 7-27 meters (a false wide line). This is the case the refinements warned about: an
insignificant sign test, but the price protects MAST at every point. The removal rule (little benefit at all three
points) is not met: **the price stays**.

One observation for later, not tested: EBIC proper prices a model by the number of models *of its own size*. The
price here is the same for a 3-meter line and a 30-meter union at the same node. A size-aware price might keep the
small lines while still stopping the false wide ones (their gains, 0.07-4.24 H, are small). That would be a new
version, to be developed and tested on development seeds like any other.

M2p_1 s81 (XD keeps 46 of 74, its worst case) is the one case the price loses at 8 + 0. With the price, the path goes
through a stopped 25-child node MIQP to one false 51-meter union where XDP finds the two true cabinet lines (31 and 22
meters). Every arm that leaves this path (XDP, XD1, XDG) does better there. It is a hard case on an unproved solve,
not a price effect that recurs.

### 4.3 Polish: exact cabinet boundaries

In 5 cases generation found the right two sibling cabinet lines but with one boundary meter on the wrong side (for
example 32 + 21 meters for 31 + 22). Polish moves that meter (9 moves in 6 trees), and both lines become exact. In MAST
the near miss costs 1 meter, which is why XDE's MAST equals XD's. In right paths it costs every meter behind both
cabinets: XDE has 8 fewer exact cabinet lines, right paths 87.4% vs 95.4%, behind cabinets 78.0% vs 92.5%. The end
steps' other two parts did nothing useful at 8 + 0: the root swap changed no tree (48 of 48 unchanged, also at 6 + 0),
and prune removed only the two small true lines of 4.2. XDE's two "better" cases are exactly those.

### 4.4 The vote pool: tractability, not accuracy

Without it the first tree MIQP has ~190-270 candidates instead of ~57 and proves in 5 of 48 cases. The rest stop with
gaps of median 69 H and max 214 H, all above m. The first-tree step grows from 2.2 to 19.5 min and the run from 13.5 to 28.2 min. The
bigger pool gives a better first tree (MAST 81.4% vs 57.9%) because it holds more true lateral lines. But it still
misses the cabinet lines, and the node search then makes up the difference: the final trees are identical in 45 of 48.
Of the 3 that differ, one is equal in MAST, one better (M2p_1 s81, above) and one worse (A2p_1 s83, a false 14-meter
line, on the stopped first tree). The pool is justified by what it is for: a first step that settles.

### 4.5 Pass swaps and selection: two substitutes for the same correction

Both correct a tree during the passes; polish, prune and the next pass correct it too.

- **Selection** removed 56 false lines (1 true) in XD. Without it (XDN), swaps remove 58 false lines, the end steps
  51 and prune 19, and 47 of 48 trees end identical. The one difference (A2p_1 s81, -3 meters, a 28-meter false line for
  the 31-meter cabinet line) rests on stopped solves in both arms. Selection costs 0.2 min per tree and saves ~1.4
  (XDN runs 14.9 min, with 7 search-stopped trees vs 5).
- **Pass swaps** brought in 15 true lines and took out 16 false ones. Without them (XDW) the end steps do more of
  that work (22 true lines added vs 12), and 47 of 48 trees end identical. The one difference, M2p_0 s81 (a 19-meter
  false line for the 22-meter cabinet line), is **fully proved**: there, swaps recover a cabinet line nothing else
  does. They cost 5.7 of the 13.5 minutes per tree, about 1,180 of XD's 1,450 node MIQPs.

### 4.6 Exact search at wide nodes: no difference where it proves

XDG replaces only the node MIQP at wide nodes (more than 9 children) in generation and swaps by a greedy union
search; nodes up to 9 children are searched exactly in both arms. It keeps the node MIQP in the root swap and in the
certificate. The trees are identical in 46 of 48 cases. The two others are both M2p_1 (25-child nodes). There XD's
node MIQPs stopped with gaps up to 159 H, so neither search settles the node: XDG is better in one (+19 meters) and
worse in the other (-19 meters, -2 cabinet lines). XDG halves the run (7.4 vs 13.5 min), mostly in the swaps.

At 8 + 0 the true unions gain 17-59 H and the false ones under 2.5 H, so the best union is easy to find. Exactness
buys no accuracy here; what it buys is a guarantee and a bound, which the certificate needs (and keeps). Greedy was
not run at 6 + 0 or 5 + 0, where gains are smaller. By the standing rule (no greedy replacement of an exact step), XDG
stays a labelled baseline. The measurement is reported as it is.

### 4.7 The decided step

SBD equals SB in all 48 trees: SB has no certificates, so its decided step has nothing to remove. The registered SB
comparison is unaffected, and the SBD control adds nothing beyond it. X240 differs from XD in 2 cases (M2s_1 s81,
M2p_1 s82), where its decided step removed lines (phase M's finding).

## 5. The solver check (XD at 8 + 0; per step and kind; the certificate apart)

| step | kind | solves | proved | stopped | stopped gap in H (median / max) |
| --- | --- | ---: | ---: | ---: | --- |
| first tree | tree MIQP | 48 | 48 | 0 | - |
| first tree | local starts (time-limited heuristics) | 48 | 0 | 48 | - (the tree MIQP after them proves) |
| generation | node MIQP | 163 | 156 | 7 | 95 / 159 |
| re-selection | tree MIQP | 41 | 41 | 0 | - |
| pass swaps | node MIQP | 1182 | 1178 | 4 | 83 / 119 |
| root swap | node MIQP | 48 | 47 | 1 | 83 / 83 |
| *certificate* | node MIQP | 57 | 56 | 1 | 396 / 396 |

Every tree MIQP proved. The 12 stopped node MIQPs of the search are in 5 cases (M2p_1 s81 and s83, M2p_0 s83, A2p_1
s81, M0_1 s83), all with gaps above m (5-159 H). In the 4 repeated cases their incumbents reproduce (section 2). In XD1 the first tree MIQP stops in 43 of 48 (gap median 69 H,
max 214). Per-arm tables: `n_ablation_tables.md` section 3; the node-MIQP view with the proved split:
`n_8d_all_compare.md`.

## 6. What this means for a simple, well-justified method

- **Supported by theory and by the rows:** the vote pool (a first step that proves), the first tree MIQP, the node
  search (the only source of cabinet lines), the wide-node price (EBIC; it stops false wide unions at every point),
  polish (exact cabinet boundaries) and the certificate. This is XD's core.
- **Trade-offs, for you to weigh:** the pass swaps (one proved cabinet line in 48 against 39% of the run time); exact
  search at wide nodes (no accuracy difference at 8 + 0, half the run time; the standing rule keeps it).
- **No effect shown at 8 + 0:** selection (a substitute for swaps and end steps) and the root swap (never changed a
  tree at 8 + 0 or 6 + 0). Removing either would make the method simpler, but they were tested only at 8 + 0 (the root
  swap also at 6 + 0). Any removal is a method change: a new version, a new freeze, and the recorded amendment void.
- **Not covered here:** the parts other than the price at 6 + 0 and 5 + 0; the probing day; seeds beyond 81-83.

As registered, XD stays the method, and seeds 93-94 stay untouched until you settle it.
