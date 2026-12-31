# The figures

Written by `figures.py`. Vector PDF and PNG (300 dpi) in `figures/`; the plotted numbers in `figdata/`; colours and names in `style.py`. To change a figure, edit its function or its CSV and run `python figures.py draw .` in this folder (figures 1 and 5 also need the two tree files with customer numbers, which are kept on the author's PC; their checksums are in `package.sha256`).

All figures show **selected illustrative simulations** based on real feeder topologies and historical load profiles, load x 3 where nothing else is said, one draw of demand and noise, PROP's earlier probing settings.

## 1. F34: the tree after passive and probing days

![fig1_f34_trees](figures/fig1_f34_trees.png)

Scenario 0, load x 3. Every customer has the same place in all panels. Without orders D is not found, F only in part and G not at all, after eight ordinary days and after NOORD 5+3 (the same tree). With orders F and D are found; after 5+3 only G is missing (85.2%), after 5+5 a line with eight of G's ten customers appears, which counts as a false line (96.7%). G itself is never found.

## 2. Accuracy against days: F101 and F34

![fig2_days](figures/fig2_days.png)

Scenario 0, load x 3. PROP on ordinary days only has the same readings as NOORD, so where these two differ the search made the difference (F34, ten days: 57.4 and 68.9%). On F101 the orders are one day earlier; on F34 the gain stays.

## 3. F34: how well the readings support D, F and G

![fig3_support](figures/fig3_support.png)

Scenario 0, load x 3. The support of a true line is how much worse the score of the true tree gets without it. **It is no certificate**: it needs the truth, which the method does not have. PROP certifies junction lines only; D, F and G hold no other line, so they are never certified. D is found in some trees and not in others at like support: the found tree also depends on every other line. Ordinary days have NOORD's readings and so its curve.

## 4. The load scale: x 1, x 2, x 3

![fig4_load](figures/fig4_load.png)

F101 and F34, four scenarios each, the same cases at every load. Thin lines join the three results of one scenario, thick bars are averages. The scale also changes the size of the microgrids and the hour's cap.

## 5. F101: the long line A one day earlier

![fig5_f101_trees](figures/fig5_f101_trees.png)

Scenario 0, load x 3. With orders the line A (38 customers) is found on the sixth day (89.7% against 51.3%). A second day without orders finds it too (92.3%, figure 2). Over the twelve cases of figure 4 with F101 this happens once: at x 3 scenarios 1 and 3 have A without orders on the sixth day, scenario 2 after five ordinary days.

## 6. F34: three probing days in four scenarios

![fig6_f34_scenarios](figures/fig6_f34_scenarios.png)

Load x 3, study LONGS. PROP less NOORD after 5+3: +14.8, +9.8, +4.9 points in scenarios 1 to 3 and +21.3 in scenario 0, which was chosen because the orders helped there. By the rule fixed before the runs, for scenarios 1 to 3: **the gain persists** (mean +9.8). There the gain is a more complete line F and comes on the third day; no further line is found exactly. In scenario 1 part of it can be the search (`../screened_feeders/RESULTS_LONGS.md`).

## 7. F34: the support of D, F and G in four scenarios

![fig7_f34_support](figures/fig7_f34_support.png)

As figure 3. Support needs the truth and is no certificate. With orders the readings speak for F in all four scenarios after three days, without orders in none by more than 5. G stays unsupported.
