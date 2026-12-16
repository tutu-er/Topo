# R6 part 1: the unmetered load's place criteria on the true trees

288 evaluations: E5's 72 twins (seeds 81-82; A1 and M1 at 52 meters, A2p at 74; the load at the cabinet's bus, a lateral's end or the board; 5% and 10% of the load) x 4 noise draws (draw 0 as simulated), on the TRUE tree with the load; code d8cae77 (`place_criteria.py part1`), run on the PC 2026-12-16 09:08-11:15 UTC. 0 failed. m = 4.6; m + ln 50 = 8.51. Places with the same path are merged (a copy of a line is the line's own place; the PCC is the root's), each at its lowest H; the chosen place is the lowest; J = the other places (S1: 18 at 52 meters, 28 at 74; S2 the same). The criteria and the rule were recorded before any row (notes 30323f5).

## 1. Decisions (right / wrong / undecided of 288)

| criterion | S1 (Algorithm 1's relocations) | S2 (plain places and copies) |
| --- | --- | --- |
| (i) g_min >= m | 181 / 0 / 107 | 175 / 0 / 113 |
| (ii) g_min >= m + ln 50 (now) | 153 / 0 / 135 | 96 / 0 / 192 |
| (iii) g_min >= m + ln J | 158 / 0 / 130 | 96 / 0 / 192 |
| (iv) -ln sum exp(-g_j) >= m | 181 / 0 / 107 | 161 / 0 / 127 |
| the chosen place right (any criterion) | 270 of 288 | 269 of 288 |

No criterion decides a wrong place in either set, in any draw (the wrong-decision rate is 0 of 72 in each draw). Every wrong choice lies within 1.83 of the true place, below every margin.

## 2. By the load's place and share, feeder size and draw (right decided; wrong is 0 everywhere)


### S1 (Algorithm 1's relocations)

| group | cases | chosen right | (i) | (ii) | (iii) | (iv) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| place, share board 10% | 48 | 46 | 30 | 20 | 24 | 30 |
| place, share board 5% | 48 | 43 | 13 | 5 | 5 | 13 |
| place, share cabinet 10% | 48 | 44 | 29 | 22 | 23 | 29 |
| place, share cabinet 5% | 48 | 41 | 13 | 10 | 10 | 13 |
| place, share end 10% | 48 | 48 | 48 | 48 | 48 | 48 |
| place, share end 5% | 48 | 48 | 48 | 48 | 48 | 48 |
| meters 52 | 192 | 178 | 97 | 81 | 85 | 97 |
| meters 74 | 96 | 92 | 84 | 72 | 73 | 84 |
| layout A1 | 96 | 92 | 55 | 48 | 48 | 55 |
| layout A2p | 96 | 92 | 84 | 72 | 73 | 84 |
| layout M1 | 96 | 86 | 42 | 33 | 37 | 42 |
| draw 0 | 72 | 71 | 44 | 38 | 39 | 44 |
| draw 1 | 72 | 66 | 48 | 41 | 43 | 48 |
| draw 2 | 72 | 66 | 44 | 37 | 39 | 44 |
| draw 3 | 72 | 67 | 45 | 37 | 37 | 45 |
| seed s81 | 144 | 134 | 85 | 74 | 74 | 85 |
| seed s82 | 144 | 136 | 96 | 79 | 84 | 96 |

### S2 (plain places and copies)

| group | cases | chosen right | (i) | (ii) | (iii) | (iv) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| place, share board 10% | 48 | 46 | 28 | 0 | 0 | 25 |
| place, share board 5% | 48 | 43 | 12 | 0 | 0 | 12 |
| place, share cabinet 10% | 48 | 43 | 28 | 0 | 0 | 17 |
| place, share cabinet 5% | 48 | 41 | 11 | 0 | 0 | 11 |
| place, share end 10% | 48 | 48 | 48 | 48 | 48 | 48 |
| place, share end 5% | 48 | 48 | 48 | 48 | 48 | 48 |
| meters 52 | 192 | 178 | 97 | 64 | 64 | 85 |
| meters 74 | 96 | 91 | 78 | 32 | 32 | 76 |
| layout A1 | 96 | 92 | 55 | 32 | 32 | 47 |
| layout A2p | 96 | 91 | 78 | 32 | 32 | 76 |
| layout M1 | 96 | 86 | 42 | 32 | 32 | 38 |
| draw 0 | 72 | 70 | 41 | 24 | 24 | 39 |
| draw 1 | 72 | 66 | 47 | 24 | 24 | 43 |
| draw 2 | 72 | 66 | 42 | 24 | 24 | 36 |
| draw 3 | 72 | 67 | 45 | 24 | 24 | 43 |
| seed s81 | 144 | 133 | 79 | 48 | 48 | 71 |
| seed s82 | 144 | 136 | 96 | 48 | 48 | 90 |

## 3. Every evaluation whose chosen place is wrong

- S1 (Algorithm 1's relocations): 18; the true place behind by 1.831, 1.82, 1.591, 1.307, 1.274, 1.265, 1.233, 0.768, 0.743, 0.641, 0.637, 0.599, 0.484, 0.165, 0.071, 0.053, 0.041, 0.038 (each the g_min too: undecided under every criterion).
- S2 (plain places and copies): 19; the true place behind by 1.831, 1.82, 1.591, 1.566, 1.307, 1.274, 1.265, 1.233, 0.768, 0.743, 0.641, 0.637, 0.599, 0.484, 0.165, 0.071, 0.053, 0.041, 0.038 (each the g_min too: undecided under every criterion).

## 4. The recorded rule

For each set, the most right decisions among the criteria whose wrong decisions are no more than (ii)'s (0 here, so all four qualify); ties in the order (i), (iii), (iv), (ii).

- S1 (Algorithm 1's relocations): (i) 181, (ii) 153, (iii) 158, (iv) 181 -> **(i)** (tied with (iv); the order picks (i))
- S2 (plain places and copies): (i) 175, (ii) 96, (iii) 96, (iv) 161 -> **(i)**

Part 1's reading: **(i) g_min >= m** in both sets, against the method's (ii). Part 2 (VAL0's 8 + 0 trees of the same twins, on the server) checks that the reading holds on the method's own trees. A recommendation only.

## 5. E5's 12 logged probing days (the recorded follow-up when the reading differs from (ii))

36 logged place gaps (12 days x after Algorithm 1, the day's start and end; committed 2026-12-04 in notes 7190bf7, after the r, x fix 7c989bf, though the rows do not record their code; before the second freeze's world of 2026-12-07; the days decided the place at m). Decided under (i) but not under (ii): 4:
- A2p_1_board, after Algorithm 1: gap 5.07, the path right
- A2p_1_cabinet, after Algorithm 1: gap 7.11, the path WRONG
- A2p_1_cabinet, day start: gap 4.85, the path WRONG
- A2p_1_cabinet, day end: gap 6.77, the path WRONG

The three wrong ones are A2p_1 with 10% at the cabinet's bus: E8's known wrong place (a copy), the case that set m + ln 50. On today's code the same twin's draw 0 has that copy ahead by 1.57, not E5's 7.1 (E5's rows, 2026-12-02, predate the r, x unit fix 7c989bf and the second freeze's world). As recorded, a closed-loop run (these 12 days under (i) and (ii) on today's code) is proposed separately; it is not part of this entry.

## 6. Limits

- Two feeder sizes (52 and 74 meters) and 72 twins; the place's evidence is strong at a lateral's end (all decided) and weak at the cabinet's bus and the board, where the criteria differ.
- S2's copies of the true place's child lines sit close to the truth in H (the load at the top of a child's cable against at the bus), so (ii) and (iii) decide no cabinet or board load in S2; S1 has no copies.
- The output tree is unaffected: Algorithm 1 places the load at the lowest H. The criterion changes only the load question's closure and spend and the reported 'place decided'.
