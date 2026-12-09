# Phase I: why X240S failed the gate (2026-12-09)

Development seeds 81-83 only. H is the method's score (half-BIC; lower is what the method prefers); m = 4.6 is the
margin a line or a move must pay. Every H below was computed on the data each tree was found on: the passive days for
x + 0 trees; for 5 + 1, the 5 passive days plus the probing day rebuilt from its hourly log (`line_census.case_model`).

## Short answer

The gate failed on three cases, losing 1 to 3 meters each. In none of them did the split step keep a tree with a
higher H. Each loss is a placement that the data cannot settle:

- either the two trees differ by 0.02 to 1.25 in H, a near tie well inside m;
- or the true line is worth less than m on that day's data.

Which side such a tie falls on is decided by run-to-run variation: which tree a time-limited solve reaches first, and
the hourly probing orders that follow from it. Under X240 these ties happened to fall right; under X240S they fell
wrong. The same code, where no split was involved, also moved trees by +11, −3 and −2 meters between the two runs.

## The failing trees

| case | tree | MAST kept, X240 → X240S | split kept in this tree | what differs from the X240 tree | H gap on the tree's own data | cause |
|---|---|---|---|---|---|---|
| A2p_1 s83 | 5 + 1 start | 67 → 64 | yes (a 38-meter line into 15 + 31) | the true 3-meter line 16-18 sits at the root, not inside the true 22-meter cabinet line | X240S's tree 1.20 *lower* (5 days) | a tie the 5 days resolve the wrong way |
| A2p_1 s83 | 5 + 0 | 67 → 64 | no | the same tree as the start | the same | run-to-run variation (no split kept) |
| A2p_1 s83 | 5 + 1 | 67 → 64 | no (the start's split carried through) | the same | X240's tree 0.96 lower on X240S's day data | a tie; see below for the truth |
| N0_1 s83 | 5 + 1 | 55 → 53 | none tried (N0 has no root line of 10+ meters) | the true 3-meter line 40-42 dropped at the day end | the line is worth 3.56 < m on X240S's day data (8.13 on X240's) | below the margin after a different probing day |
| M2p_1 s81 | 5 + 1 | 74 → 73 | no (the start's split, 48 → 69, was kept) | meter 61 at the root, not in its true 31-meter cabinet line | 0.02 on X240S's day data (1.25 on X240's) | a tie |

How these trees fail the gate's three rules:

- **"No kept split loses MAST":** the A2p_1 s83 start.
- **"5 + 1 no worse than 6 + 0":** A2p_1 s83 (64 < 67) and N0_1 s83 (53 < 55); under X240 no case is worse.
- **"No wrong certificate":** passed; there is none.

## Case by case

### A2p_1 s83: the data of 5 days prefer the less accurate tree

The truth has two cabinet lines, of 31 and 22 meters. Both versions hold the 31-meter line. Neither holds the 22.

| tree (5 days of data) | H against X240's tree | MAST kept |
|---|---|---|
| X240's tree: an 18-meter line, the true 22 less the 4-meter line 45-48 | 0 | 67 |
| X240S's tree: a 15-meter line, the true 22 less 45-48 and the 3-meter line 16-18 | **−1.20** | 64 |
| X240's tree with 45-48 put into its 18-meter line (the true 22-meter line) | +5.28 | 71 |
| the truth | +3.81 | 74 |

- **The method prefers the less accurate tree.** On 5 days its objective ranks X240S's tree first by 1.2 and ranks
  the truth below both. The split step found the lower-H tree, as it should. X240S's own 5 + 0 run reached the same
  tree with no split kept.
- **Why the data cannot place these meters: a weak cabinet line.**
  - The 22-meter line is worth only 16.2 in the true tree (line census). Its own signal (energy) is 67, against a
    median of 241 for the case's 3- and 4-meter lines.
  - Its flow correlates 0.61 with the rest of the feeder's flow, so other lines can imitate a third of its signal.
  - Spread over 22 meters, that is under 1 H per meter. A 3- or 4-meter sub-line that carries about 4% of the cabinet
    line's flow variance therefore moves H by about 1 to 5 either way.
  - The sub-lines themselves are certain (16-18 is worth 29, 45-48 is worth 51). Only their parent is not.
- **With more data:** at 6 days the truth is 0.94 below X240's tree, and both versions deliver 67. Putting 45-48 into
  the line still costs +2.38.
- **The probing day does not fix it, in either version.**
  - On each version's day data, the truth is better than its own end tree by 6.05 (X240) and 6.76 (X240S), so a move
    would pay.
  - But the truth differs by three lines: the 22-meter line and the 3-meter lines 24-26 and 71-73. No one of them pays
    alone: the 22-meter line put back costs +3.97 or +1.01, and each 3-meter line is worth 3.0 to 4.1 < m. They pay
    only together, so no single move or question reaches the truth.
  - The X240S day asked in one hour; the X240 day asked in none. Both kept their leader.

### N0_1 s83: a held 3-meter line fell below the margin after a different probing day

- The two versions start from the same tree, and no split was tried anywhere in this case.
- The days split apart in hour 0. The "new at root" rival comes from a time-limited search, and it came out different:
  open at 4.00 against 3.65, and 22 against 14 lines away from the truth by the overlap count. That changed the hour's weights and its probing
  order (X240 drove meters 6, 11, 12, 15, 23, 50, 54; X240S drove 6, 11, 12, 23, 54). The orders then differed all day,
  and X240S's day probed less (cost 144.7 against 187.1).
- The true line 40-42 was in the leader from the start, so no question touched it during either day. Each day drove
  meters 40 and 41 once (X240 in hour 1, X240S in hour 2).
- At the day end, Algorithm 1 reruns on the 6 days of data:
  - On X240's data the line is worth 8.13 and stays.
  - On X240S's data it is worth 3.56 < m, so the rules drop it. That costs 2 MAST meters; putting it back lowers H by
    3.56, which is less than m.
- Why the line is so weak: it carries 46% of its 5-meter parent line's flow variance, and 60% of its signal can be imitated by
  other lines (shared 0.60). The line and its parent look alike, so its worth swings with the data.

### M2p_1 s81: one meter of a cabinet line is a tie

- The step repaired this case's start: 48 → 69 MAST, a kept split. The day ran from that start, and its end tree left
  meter 61 at the root instead of in its true 31-meter cabinet line.
- On X240S's day data, X240's end tree (the truth, 74) and X240S's end tree (73) differ by 0.02 in H. On X240's day
  data they differ by 1.25. Either way it is far inside m.
- The 31-meter line is worth 49.3, about 1.6 per meter. Meter 61's own load is ordinary (its swing is 0.004 against a
  median of 0.003), so the tie is not a silent meter. A single meter's membership in a large line carries little
  evidence of its own.
- The move toward the truth was an open question all day, in both versions, but it never ranked first in an hour:
  - X240S: 7th of 19 questions in hour 0; 2nd of 6 and 2nd of 5 in hours 9 and 10, the last hours that asked.
  - X240: 20th of 21; 3rd to 6th in its asked hours.
- So no hour drove meter 61, and the day stopped asking with the question still open. X240's day-end refit happened to
  place the meter right; X240S's did not.

## The common mechanism

1. **Ties inside weak cabinet lines and near-copy lines.**
   - A cabinet line's evidence is spread over its meters, so placing 1 to 4 of them is worth about 0.02 to 5 H.
   - A small line that carries most of its parent's flow is worth little more than m.
   - The method cannot decide such placements from the data. Its answer is whatever tree the time-limited search
     reaches.
2. **Probing does not aim at them.**
   - A line held in the leader is never questioned: N0_1's 40-42.
   - A one-meter placement question loses the hour to questions with more expected separation: meter 61.
   - A truth that differs by several lines that pay only together is not a question at all: A2p_1's 22-meter line
     with its two 3-meter lines.
3. **A gate that compares one run per case counts tie flips as the version's losses.**
   - The same code, with no split involved, moved A2p_1 s82 5 + 0 by +11 (57 → 68), A2p_1 s83 5 + 0 by −3 and
     N0_1 s83 5 + 1 by −2.
   - X240's own flips in its favour count for it in the same comparison.

## What the analysis shows and what it does not

- **The step:** in every tree it either changed nothing or found a lower H. It never kept a higher-H tree. Its sure
  gain is the known search failure, M2p_1 s81 (5 + 0 +21, 8 + 0 +23), plus two 1-meter cases, all on seed 81.
- **Not better yet:** the analysis does not show that X240S is better. Its gains come from one case, and its losses
  are ties, which flip both ways between runs.
- **No re-reading:** the registered gate stays as it was. Re-reading the results after the fact cannot pass X240S. Any
  new judgement needs a rule registered before its runs, such as repeated runs per case to measure the ties. That is
  the user's decision.
- **For probing:** the ties named above are aims that probing does not cover today:
  - held lines worth just over m;
  - one-meter placements inside a cabinet line;
  - multi-line moves that pay only together.

These are findings for the probing design; none is adopted.
