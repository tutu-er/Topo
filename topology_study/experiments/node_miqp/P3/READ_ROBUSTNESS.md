# Robustness of PROP: result (2026-12-23)

Plan, conditions and reading rules, fixed before the run: `PLAN_ROBUSTNESS.md`. Run on the server from 03:30 to 10:57 UTC on
2026-12-23, 432 job-hours, about 7.5 server hours. Eight passive days, development seeds 81-86 only. PROP was not changed.

**Verdict by the fixed rules.** PROP holds with cabinet cables of twice the impedance and on four other layouts. It loses accuracy
with more voltage noise and with cables of half the impedance; at twice the noise it fails. It stays better than SB everywhere.

## The registered readings

| Condition | Cases | PROP MAST: A / M / all | Against normal, points (95%) | SB | PROP minus SB | Reading: A / M / **all** |
|---|---|---|---|---|---|---|
| normal | 96 | 99.5 / 98.6 / 99.1 | | 57.0 | +42.1 | |
| voltage noise x1.5 | 96 | 94.1 / 89.3 / **91.7** | -7.4 (-10.1 to -4.8) | 50.9 | +40.8 (31.8 to 48.6) | degrades / degrades / **degrades** |
| voltage noise x2 (a) | 96 | 80.6 / 72.1 / **76.4** | -22.7 (-28.5 to -17.7) | 45.2 | +31.2 (23.6 to 37.9) | degrades / fails / **fails** |
| normal, cases with cabinets | 72 | 99.4 / 98.4 / 98.9 | | 45.0 | +53.9 | |
| cabinet cables x0.5 | 72 | 86.3 / 74.4 / **80.4** | -18.5 (-24.8 to -13.0) | 39.2 | +41.2 (34.7 to 47.0) | degrades / fails / **degrades** |
| cabinet cables x2 | 72 | 99.5 / 98.7 / **99.1** | +0.2 (0.0 to 0.4) | 60.2 | +38.9 (31.9 to 45.5) | holds / holds / **holds** |
| other layouts, homes | 48 | 99.4 (98.9 to 99.8) | | 40.2 | +59.3 (52.2 to 64.2) | **holds** |

(a) "PROP with a run budget": 54 of the 96 runs passed two hours and got shorter solver limits (more than the quarter that the plan
allows without this label). At noise x1.5 it was 10 runs, at cables x0.5 6, elsewhere none.

"Better than SB" is met in every condition and in both sets. The best of nine builders, chosen with the truth, reaches 15 to 21%.

## Further measures (all cases of the condition)

| Condition | Exact path | Behind cabinets | F1 | Cabinet lines | False lines | Certified: true / false | Minutes a run |
|---|---|---|---|---|---|---|---|
| normal (96) | 93.4% | 88.6% | 0.990 | 109/120 | 15 | 60 / 1 | 14 |
| noise x1.5 (96) | 64.5% | 42.0% | 0.934 | 61/120 | 78 | 8 / 0 | 45 |
| noise x2 (96) | 39.1% | 7.6% | 0.827 | 17/120 | 164 | 1 / 0 | 126 |
| normal, cases with cabinets (72) | 91.7% | 88.6% | 0.988 | 109/120 | 14 | 60 / 1 | 15 |
| cables x0.5 (72) | 43.0% | 21.2% | 0.951 | 31/120 | 56 | 2 / 0 | 42 |
| cables x2 (72) | 97.4% | 96.5% | 0.993 | 118/120 | 5 | 115 / 0 | 13 |
| other layouts (48) | 95.4% | 94.3% | 0.994 | 80/84 | 6 | 60 / 1 | 14 |

Certificates stay reliable by the rule (at most 5% false), but with more noise or weaker cables there are almost none.

## Why accuracy is lost

| Condition | Trees not exact | The data prefer the wrong tree | The search missed the better tree | MIQPs stopped |
|---|---|---|---|---|
| noise x1.5 | 82 of 96 | 63 | 19 | 68 of 4371 (1.6%) |
| noise x2 | 95 of 96 | 80 | 15 | 798 of 6084 (13%) |
| cables x0.5 | 63 of 72 | 40 | 23 | 125 of 2903 (4%) |

- "The data prefer" means that the wrong tree has the lower score H. The true tree is then not the best tree, and no longer search could
  return it. Most losses are of this kind, so the data are the main limit.
- The trees that the search missed are not few, above all with weak cables: there a better search would help. How much accuracy it would
  add is not known.
- Runs with shortened limits are the hard ones (mean MAST at noise x2: 70.8% against 84.6% for the others). In 44 of the 53 wrong trees
  among them the data prefer the wrong tree, so the budget is not the main cause. Its effect was not measured.
- The loss is largest on layouts with cabinets and microgrids (M1 and M2p at noise x2: 65.7% and 61.9%). Layouts without a cabinet also
  lose (N0 92.4%, M0 87.9%).

## What follows

- The paper says that PROP is not robust to more voltage noise at eight days, and names the meter precision as a limitation.
- The other layouts are now a result of PROP itself; it returns the tree of its 240 s version on 47 of 48 cases.
- Predicted in the plan and confirmed: cables x2 and other layouts hold, noise x2 fails, cables x0.5 near 80%, noise x1.5 between, SB worse
  everywhere.
- **Open:** whether more days repair the loss. If the noise is independent from hour to hour, 1.5 times the noise needs about 2.25 times
  the days for the same information (18 instead of 8). This is reasoning, not a result.

## Checks

- 724 of 724 runs, no failure. The four repeats at the normal condition returned the stored trees; every run had the planned data, settings and commit.
- The exact-path shares were counted again by separate code: equal in all twelve sets of trees.
- The paper's collector reproduces the table above from the raw rows; its 6192 earlier records did not change.
- Rows: `runs_mirror/ROB/rows.jsonl` (kept off the public branch), md5 7b68bc50.
