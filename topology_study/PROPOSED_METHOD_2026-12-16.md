# HISTORY: the method at the fourth freeze (2026-12-16: VAL0)

> Kept for the records made by it. The adopted method is in [PROPOSED_METHOD.md](PROPOSED_METHOD.md); the standalone files
> named here are in commit `31f71a17`.

This is the method that the paper's final run uses: Algorithm 1 (identification; the study's arm VAL0) and Algorithm
2 (one probing day; the default day). It was first frozen at the git tag `freeze-20261204` (arm X240), then at
`freeze-20261206` (HG-W weights, the participants' world), `freeze-20261213` (XD: no decided step) and the fourth
freeze (VAL0: Algorithm 1 ends with the polish alone, and a probing day's end keeps the lower-H tree, margin 0;
section 13 lists each change and `experiments/node_miqp/EXPERIMENTS.md` the evidence). The runnable copy is [standalone/](standalone/README.md): `algorithms.tex` states both algorithms,
`CORRESPONDENCE.md` maps every line to the code statements that do it (checked by `correspondence.py`), and
`check_equivalence.py` checks that the copy is the study's code. Code is named here by function and file; the line
numbers are in `standalone/CORRESPONDENCE.md`. [METHOD.md](METHOD.md) explains the draft's algorithms in plain
words; section 13 lists what changed since the version of 2026-11-30 (commit `cde79ef`, arm D).

**Numbers.** The equation and lemma numbers here, in METHOD.md, the standalone and the code's comments follow an
earlier draft: eq. 2 the balance, eq. 9 the tree MIQP, eq. 10 the node MIQP, eq. 12 the load's evidence, eq. 13 the
separation, eq. 15 the order, Lemma 4 the evidence of an hour. In `paper/procedure.tex` v20 (the frozen draft) they
are (2), (6), (10), (15), (16), (18) and Lemma 3; the weights are (19) and the shape of κ Lemma 5.

**In one paragraph.** Smart meters give hourly P, Q and V for every home or microgrid; the PCC meter gives the
transformer's voltage and power. The method scores every candidate topology (a laminar family of meter groups) by a
penalised fit of a linearised voltage-drop model, and searches for the best tree (Algorithm 1): a pool from nine
builders, a first tree by local search and a tree MIQP, then passes of line generation, selection and swaps until a
pass changes nothing. At junctions with more than 9 children the best new line is found exactly by a **node MIQP** and
pays an extended-BIC price. The end step polishes (meter moves while one lowers the score). Each cabinet
line gets a **certificate**: no tree that differs at the line's node, and no tree with one meter moved across it,
scores within m = 4.6. When the data leave lines open, **probing** (Algorithm 2) replaces a passive day by a day on
which a few customers shift power for an hour; each hour's order is chosen to answer the open questions at the least
cost. When the PCC reads 1% more than the meters, the **unmetered load** is one more leaf, placed with the tree.

## Contents

1. [Data, model and score](#1-data-model-and-score)
2. [The unmetered load](#2-the-unmetered-load)
3. [Algorithm 1: identification](#3-algorithm-1-identification)
4. [The node MIQP and its price](#4-the-node-miqp-and-its-price)
5. [The end steps](#5-the-end-steps)
6. [The certificate of a cabinet line](#6-the-certificate-of-a-cabinet-line)
7. [Algorithm 2: one probing day at equal data](#7-algorithm-2-one-probing-day-at-equal-data)
8. [The hourly order](#8-the-hourly-order)
9. [All settings](#9-all-settings)
10. [The baselines](#10-the-baselines)
11. [Known limits](#11-known-limits)
12. [Where everything is](#12-where-everything-is)
13. [What changed since 2026-11-30](#13-what-changed-since-2026-11-30)

---

## 1. Data, model and score

**Data.** T hourly rows for n meters: P, Q (pu) and Y = V0² − V² (T × n); V0² and the PCC power (T).

**Topology as sets.** A line is its **support**, the set of leaves below it. A tree is a laminar family of supports:
any two are nested or disjoint. The leaves are the meters 0..n−1, plus leaf n when the unmetered load is modelled. A
set of lines that is not laminar is no network: it is never a start, a question, a leader or a kept tree
(`sets.laminar`).

**Linearised model.** A meter's voltage drop is the sum, over the lines on its path, of 2 (r × active flow through the
line + x × reactive flow) (LinDistFlow on V²), with 0 ≤ r, x ≤ 1 pu (0.8 ohm at 0.4 kV, 200 kVA). Meter offsets (each
meter's mean) are removed, and the shared PCC voltage error is whitened by S = I − γ 11ᵀ/n.

**Score** (half-BIC units, lower is better):

```
H(F) = RSS(F) / (2 σ̂²) + β k(F),    β = ½ p_s ln N − λ,    N = T n,    p_s = 2,    λ = 1.96
```

- RSS(F): the residual of the bounded fit, a box-constrained least squares (Gurobi when a bound binds).
- σ̂²: from the saturated model, so it does not depend on any tree.
- k(F): the number of internal lines. Each line is priced as two parameters, its r and x (p_s = 2 on every feeder,
  since 2026-12-04; `model.P_S`). Until then p_s was 1 where Q did not move apart from P, and a line cost 2.6-2.8,
  below m: a false added line could never be decided against (EXPERIMENTS.md, E9).

`score(model, lines)` (`ptid/runs/node_study.py`) returns H:

```python
def score(model, lines):
    """H of the tree with these lines (score units: half-BIC, as in the draft)."""
    return Fitter(model, lines).crit(lines)*model.N/2
```

**Margin.** m = 4.6 score units (about ln 100, a likelihood ratio of 100; `Settings.m`, `node_study.M`). Two trees
within m of each other are not told apart. One choice is made among many and gets more: the unmetered load's place,
m + ln 50 = 8.5 (section 2).

## 2. The unmetered load

Some power on the feeder has no meter: unmetered homes, street lights, a charger, PV that nobody meters. The PCC meter
sees it. `standalone/UNMETERED_LOAD.md` has the mathematics and the checks.

**Balance (eq. 2).** u = PCC power − the meters' power − their losses (`model.balance`).

**Gate.** The load is modelled when |mean u| is at least 1% of the metered mean power (`model.GATE`; negative u is
generation). The main cases' loss error stays within ±0.66%, so they model no load.

**The load as leaf n.** Its flow u enters every line that holds leaf n; it has no voltage row. The pool holds each
meter grouping M as M and as M ∪ {n}, plus {i, n} (the load beside meter i) and the trunk (the load at the PCC)
(`identify.with_load`). Each builder tree starts with the load at its best place (`identify.place_load`). The node MIQP
treats the load as one more child, polish moves it as it moves a meter, and a cabinet line is certified on its meters.

**The place.** Algorithm 1 reports the load's path (the lines that hold it) and its place gap, the least H rise over
every move of the load. The place is **decided at m + ln 50 = 8.5** (`node_probe2.PLACE_MARGIN`; the user,
2026-12-04): it is chosen among about 50 rivals (E5's calibration: the plain places and the copies of the lines), as
the node MIQP's price carries γ ln of the number of unions it chooses among (γ = 1/2 there, 1 here). In E5 a wrong
place led the true one by m in 1 of 144 noise draws and by 8 in none. In Algorithm 2 the place is a question of its
own, answered at the same 8.5.

## 3. Algorithm 1: identification

`alg1.algorithm1` (standalone) writes Algorithm 1 out line by line; the study runs the same steps as
`main_cases.one` with the arm VAL0 (`identify` with its settings, then the end step and the certificate).

```
 1  gate: model the unmetered load as leaf n when |its share| >= 1%
 2  model: offsets, whitening, sigma^2 (saturated), beta with p_s = 2
 3  the nine builders' trees (NJ, RNJ, RG, volt_m and the others); each line's votes
 4  pool: the lines held by at least 3 builder trees; with the load, each with and without it
 5  local search over the pool from the empty tree and each builder tree (5 s each, 10 s beyond 35 meters),
    the best start to convergence
 6  the tree MIQP over the pool from it (900 s), the better tree searched to convergence again
 7  passes, at most 8:
 8    T_k = the pass's starting tree
 9    line generation: the best paying union at every node with 3 or more children (all unions up to K = 9
10      children, the node MIQP beyond; section 4), added while one pays, at most 10 a pass
11    selection: the tree MIQP over T_k and the added lines (60 s)
12    swaps: each line replaced by the best other union at its node (at most 3 sweeps)
13    stop when the pass changed nothing
14  the end step: polish (meter moves while one lowers H); no root swap, prune or decided tree (section 5)
15  the certificate of every cabinet line (section 6)
16  with the load: its path, its place gap (decided at m + ln 50) and its evidence
17  return the tree, its certified lines and the load's place
```

A **cabinet line** is a line that holds two or more lines of the tree (a cable to a street cabinet). The first tree
MIQP has one binary per pool line, no crossing pair and at most |W| − 2 lines inside any W; its claims are checked (a
bound above a known tree, or an optimum that one local move improves, is a numerical failure). The pass structure
replaced the earlier labels and anchors (2026-12-02): the passes look at every node of the current tree each time,
and they stop when nothing changes.

## 4. The node MIQP and its price

This is the paper's core: the part that finds cabinet cables at wide junctions.

### 4.1 Line generation

At every node of the current tree, line generation asks for the best new line: a union of 2 to c − 1 of the node's c
children (`search.best_addition`).
- **c ≤ K = 9:** every union is fitted (enumeration).
- **c > 9:** the node MIQP, warm-started from a union search (the best pair, then one-child moves; `node_warm`), so it
  never returns a worse union than that search. It runs up to 240 s.

The best line that pays its price is added; this repeats up to 10 times a pass, and the selection then solves the tree
MIQP over the pass's lines (`identify.price`).

### 4.2 The node MIQP (eq. 10)

At node v with children a = 1..c (each a set of leaves), choose binaries z_a, with z_a = 1 when child a joins the new
line, such that 2 ≤ Σ z_a ≤ c − 1. Every coefficient of the tree is refitted at the same time.

The new line's r enters meter rows of child a through the flow of child b only when both are in it: u_ab = r z_a z_b.
McCormick inequalities make this exact at binary z, so the fit stays linear in the continuous variables:

```
u_ab <= r,   u_ab <= R z_a,   u_ab <= R z_b,   u_ab >= r - R (2 - z_a - z_b)        (R = 1 pu, same for x with v_ab)
minimise   ||A [theta; u; v] - c||^2 / N + alpha (lines + 1)
```

(`search.node_miqp`). Gurobi returns the best union and a lower bound on every union at the node. With `exclude`, the
same model is the node's **flip test** (section 6): the best other union, and a bound on all of them. Against
enumeration (N1: 54 junctions up to 16 children) it finds the same best union and runner-up.

### 4.3 The price of a wide node (extended BIC)

A node with c children offers 2^c − c − 2 unions. Choosing the best of that many is a multiple comparison, so a line
found at a node with c > 9 children pays extra (`search.node_price`):

```python
def node_price(model, children_count, gamma):
    """The extra price (crit units) of a line chosen among the 2^c - c - 2 unions of a node with c children:
    gamma ln(2^c - c - 2) in score units (the extended BIC of Chen and Chen, 2008). gamma = 0: no extra price."""
    if gamma <= 0:
        return 0.
    c = children_count
    return gamma*math.log(2**c-c-2)/(model.N/2)
```

With γ = 0.5 and c = 16, the extra price is 0.5 × ln(65 518) ≈ 5.5 score units.

### 4.4 Line swaps at their own node

Line generation only adds lines. A line that is one lateral too wide stays whenever adding the right line does not
pay. So each pass ends with swaps: each tree line L (largest first) is taken out, and the best union of its parent's
children takes its place when it lowers the score (`search.node_swap`), by enumeration at ≤ 9 children and the node
MIQP started at L beyond. The number of lines stays the same, so no price enters. At most 3 sweeps a pass. (A pair
swap, two lines in at once, was tested on the side-by-side cabinets, E3's XCP, and dropped: equal on all 12 cases.)

## 5. The end steps

The fourth freeze (VAL0, 2026-12-16) keeps the **polish** alone. The root swap, prune and the decided tree below were
end steps of earlier freezes and are kept here for the record and the ablation arms (Table IV): on seeds 81-86 the
root swap on a new tree changed no tree (144 of 144), prune cut small true lines (net -6 meters at 8 + 0), the
decided step earned its place on two single cases, and the previous leader's root swap at a probing day's end changed
no final tree (96 of 96 in accuracy; `experiments/node_miqp/phaseP/DAY_END_RULES_s8186.md`).

- **Root swap** (`node_probe2.finish`): the tree's largest line is taken out if it holds another line; at the root
  node the node MIQP's best union is added when it gains more than the root's node price (0 when it replaces the line
  taken out), with the node MIQP's 240 s; the tree is kept when the result does not lower H.
- **Polish**: meter moves (a meter to the root or under any line of the tree), the best first, while one lowers H by
  more than 10⁻³ (at most n moves). With the load, the load moves as a meter does.
- **Prune** (`main_cases.prune`): pricing can add a line early that stops paying once a later line explains the same
  data. Such lines are dropped one at a time, the worst first:

```python
def prune(model, tree, gamma=.5, K=9):
    tree, removed = [tuple(C) for C in canonical(tree)], []
    while True:
        h = score(model, tree)
        worst = None
        for C in tree:
            rest = [D for D in tree if D != C]
            fam = canonical([*basis(model.leaves), *rest])
            parent = min((v for v in fam if set(C) < set(v)), key=len)
            c = len(children(fam, model.leaves)[parent])
            price = gamma*math.log(2**c-c-2) if c > K else 0.
            margin = score(model, rest)-h-price
            if margin < 0 and (worst is None or margin < worst[0]):
                worst = (margin, C)
        if worst is None:
            return tree, removed
        tree = [D for D in tree if D != worst[1]]
        removed.append(worst[1])
```

- **The decided tree** (`node_probe2.decided`): drop, one at a time, the line whose removal raises H least, while that
  rise is below m. The tree then holds only lines that the data decide.

## 6. The certificate of a cabinet line

A cabinet line is **certified** when both checks pass by m (`node_probe2.certify`):

```python
def certify(model, tree, line, n, seconds=SECONDS):
    lab = node_label(model, tree, line, seconds)
    gap = min((g for g, _, _ in meter_moves(model, tree, n, cross=tuple(line), which=range(model.n)).values()),
              default=math.inf)
    return dict(node=lab["decision"], node_gap=float(lab["gap_low"]), meter_gap=float(gap),
                decided=lab["decision"] == "decided" and gap >= M)
```

1. **Node flip test** (`node_study.node_label`, 60 s). Take the line out, so its children join its parent node v, and
   compare the tree with every tree that differs at v by one line: the tree without the line, and the tree with any
   other union of v's children in its place (the node MIQP with the line's union excluded by a no-good cut; its proved
   bound covers every such union). With the load, the union that differs from the line only by the load has the same
   meters and is not a rival.
2. **One-meter check** (`node_probe2.meter_moves`). Every tree with one meter moved into or out of the line scores at
   least m worse. This catches a line certified one meter short.

## 7. Algorithm 2: one probing day at equal data

**The design.** Every comparison reads the same days. In the rung **x + k**, Algorithm 1 runs on the first x passive
days, then k days are probed, each ended by Algorithm 1 on all data; it is compared case by case, on MAST accuracy,
with **(x + k) + 0**, Algorithm 1 on the same x + k days without orders. The days are the same simulated days on both
sides (same loads, same meter noise); only the orders differ. The registered rung is **5 + 1 against 6 + 0** (the user,
2026-12-04; `standalone/run_case.py --passive` changes it; the study also runs 7 + 1 and 3 + 1).
`probe_cert.split_rung` runs one rung; `alg2.configure` (standalone) or `main_cases.probe_settings` sets the budget.

**One day** (`probe_cert.probe_day` and `day_end`; `standalone/algorithms.tex`, Algorithm 2):

1. **Questions** (`ask`, `questions`): the trees one edit from the working tree: for every line L, each meter's best
   move across L, L removed, L one child bigger or smaller at its node (at a cabinet line also the node MIQP's best
   other union, so the certificate's own alternatives are all asked); a lateral added (2-4 single-meter children of a
   node, one of them flexible); at every node with 5 or more children the node MIQP's best new line; with the load,
   its place. Before asking, the working tree climbs: if a question scores better by m, the day starts again from it
   (at most 10 times). The questions kept are those within their target of the working tree.
2. **Answered.** A question is answered when its gap reaches its **target**: m, and m + ln 50 for the load's place
   (`target`), checked every hour. (Until 2026-12-04 the gap also had to stay at m to the day's end with 95%
   confidence if the rest of the day were passive, z = 1.64; the user dropped z.)
3. **Every hour h = 0..23**: refit the working tree and every question on all data (bounded least squares, σ̂²
   re-estimated). **The leader changes only by m**: to a question R with H(R) < H(leader) − m (`LEAD_MARGIN`; the
   user, 2026-12-04, at the freeze), every hour and at the day's end. The new leader is the working tree: the
   questions are asked again from it, and the earlier working trees stay questions. So the leader, which plans the
   orders and from which every gap is measured, changes only on decided evidence; a question that scores better
   than it by less than m stays open, with a shortfall above m. (Until 2026-12-04 the hourly leader was the
   best-scored tree, and only the working tree waited for m.)
4. **Feedback κ_R**: under one leader, each open question's hourly gap change r_h against its prediction e_h (eq. 13,
   at the order placed): r_h ~ N(κ e_h, 2 e_h) if the leader is right, N(−κ e_h, 2 e_h) if R is; p0 = 1/2 when the sums
   begin; κ_R is the posterior mean of κ on [0, 2] with the prior N(1, 1), within [0.25, 1]. It measures how much of the
   predicted evidence arrives, whichever way.
5. **The order** (section 8), for the open questions R (gap below target, shortfall δ_R = target − gap), within the
   budget; then the hour is simulated with it (AC power flow at quarter hours) and its readings join the data.
6. **End of the day**: the day's leader on all data (it changes there too only by m) climbs once more (`climb`);
   Algorithm 1 runs on all data; the climbed leader is polished by m (no root swap, no prune), and the tree with the
   lower H is kept, a tie keeping the leader (`node_probe2.refit` with `Settings.prev_margin` False: margin 0). Until
   the fourth freeze the leader was also root-swapped and pruned (decided too, before the third) and kept unless
   Algorithm 1's tree scored better by m (`KEEP_MARGIN`). On 96 day ends of seeds 81-86 margin 0 gained 14 meters
   (12 better, 5 worse) and 11 cabinet lines against m, with no wrong certificate; m keeps its other two roles, the
   hourly leader change and the certificate.

## 8. The hourly order

### 8.1 What an order is worth

For the leader and a question R, the predicted (whitened) voltage signals for the next hour differ by d_R + G_R u,
where u is the order (pu per meter). Their separation is (eq. 13, `probe.separation`)

```
q_R(u) = (d_R + G_R u)ᵀ W_R (d_R + G_R u),     W_R = (σ̂² I + ½ Σ_lead + ½ Σ_R)⁻¹
```

The predictions take each line's r + x tan φ at most 0.1 pu (`probe.RB_MAX`): a line the data cannot fix sits at the
fit's bound, 1 pu, and would predict far too much; 0.1 pu lies above every cable of the cases. If the leader is true,
the log-likelihood ratio gained in that hour is Z ~ N(q/2, q) (Lemma 4); R's prediction is moved toward the leader's
by √κ_R. R still needs δ_R, and evidence beyond it is worth nothing. The order maximises (eq. 15)

```
J(u) = ψ Σ_R w_R [ κ(δ_R, q_R(u)) − κ(δ_R, q_R(0)) ] − cost(u),        κ(δ, q) = E min(δ, Z)
w_R  = 2 / (1 + e^{gap_R / 2})        (HG-W, the half-gap weights, since the second freeze, 2026-12-06)
```

The weights below are the first freeze's (`HALF_GAP` off), kept for the record: w_R = 2 p_R max(0, φ_R − π_R) m /
(n max(δ_R, 0.1)), with

- p_R = 1/(1 + e^{gap_R}): the chance that the leader is wrong on R.
- π_R = P(gap_R + N(E, 2E) ≥ target_R), E = κ_R ρ_R (24 − h), ρ_R the passive evidence per hour: R decided by the day's
  end with no more orders.
- φ_R: the same with the evidence per hour of the best order for R alone. φ_R − π_R is the chance that probing decides
  R when passive data would not: a question that orders cannot answer gets no weight.
- ψ = 20 000 CNY / m. The order is placed only when J > 0.

**The offers.** Since the second freeze the participants are those of `experiments/node_miqp/FLEX_MODEL.md`
(`ptid/runs/households.py`): plain homes bid from their own menus (a home battery or a deferrable load, priced by
their state) and deliver on the actual load; microgrids offer their battery's room and keep their contracted import.
Until then: 40% of the homes took part (a fixed draw), each with 3 kW up and 3 kW down; microgrids:
their battery's room. Each participant offers 1/4 to 4/4 of the largest size it can take within its room, the hour's
budget, the transformer and every tree's voltage band (0.96–1.035 pu with a margin of 2.33 σ_V), up or down, at most
one per customer; at most 12 customers an order, and the hour's orders move at most 25% of the customers' mean demand
(the consumption before PV and batteries for microgrids). An increase costs 1.2 CNY/kWh and a reduction 4 CNY/kWh.

### 8.2 The lemma (shape of κ)

```
κ''(q) = φ(b) / (4 √q) · [ 1/q − (δ/q + 1/2)² ],       b = (δ − q/2)/√q
```

The sign of the bracket is the sign of √q − q/2 − δ. Its roots in s = √q are 1 ± √(1 − 2δ). Hence:

1. **δ ≥ 1/2:** κ(δ, ·) is concave on (0, ∞), because max_q (√q − q/2) = 1/2.
2. **0 < δ < 1/2:** κ(δ, ·) is concave on (0, q₋], convex on [q₋, q₊] and concave on [q₊, ∞), with
   **q± = (1 ± √(1 − 2δ))²** (`probe_order_exact.kappa_bends`).

Also κ(δ, 0) = 0 with slope 1/2, and κ ≤ min(δ, q/2). `tests/test_probe_order.py` checks that κ'' changes sign at
q₋ and q₊.

### 8.3 The rule in the loop: the order MIQP from the shortlist's optimum

Each hour, first the exact optimum over the 6 customers whose best single offer carries the most evidence value
(`probe_order_exact.shortlist_exact`; they are ranked before price, so customers worth buying only together are
kept); then the order MIQP over every offer, started from it, until 1% of its bound or 20 s (`order_miqp`); the
better of the two is placed (`probe_cert.order`).

**The order MIQP.** Each offer k is a binary x_k, and u = P x, with at most one offer per customer, the homes limit,
the budget, the 25% cap, the transformer and every tree's voltage band (active only when something is bought). Each
q_R(x) is a quadratic in binaries, and each evidence term t_R is bounded above, exactly at chosen touch points:

| question | bound on t_R | q_R |
| --- | --- | --- |
| δ_R ≥ 1/2 (concave) | tangents of κ at the touch points, and t_R ≤ δ_R | q_R ≤ quadratic (κ nondecreasing) |
| δ_R < 1/2 | a piecewise-linear U ≥ κ: tangents on the two concave pieces, chords on the convex piece | q_R = quadratic |

```
maximise  ψ Σ_R w_R t_R − cost·x − ψ Σ_R w_R κ(δ_R, q_R(0))      (Gurobi, NonConvex = 2)
```

Gurobi's bound is an upper bound on the true optimum; rescored with κ, its order is a lower bound. Each round adds
every question's q at the solution as a touch point, so the bound equals the truth at that order; as the orders are
finite, the rounds end at a proven optimum or at the time limit. See
[experiments/probe_order/ORDER_MIQP.md](experiments/probe_order/ORDER_MIQP.md).

## 9. All settings

**Algorithm 1** (the arm VAL0: `main_cases.arm_settings(limits("mid"))["VAL0"]`, the standalone's `alg1.PROPOSED`;
`check_equivalence.py` compares them field by field):

| setting | value | meaning |
| --- | --- | --- |
| m | 4.6 | margin of decisions (score units) |
| p_s, λ | 2, 1.96 | price per line: ½ p_s ln N − λ |
| r, x bound | 1 pu | the fit's box |
| gate | 1% | the unmetered load modelled from this share |
| place margin | m + ln 50 = 8.5 | the load's place decided |
| first_votes | 3 | pool: lines in at least 3 of the 9 builder trees |
| start_seconds | 5 s (10 s beyond 35 meters) | local search per start |
| first_seconds | 900 s | the first tree MIQP |
| rounds | 8, until stable | passes |
| K, repairs | 9, 10 | enumeration up to 9 children; lines added per pass |
| short / long_seconds | 60 s | the selection's tree MIQP |
| node_seconds | 240 s | each node MIQP (line generation, swaps) |
| node_gamma γ | 0.5 | extended-BIC price at wide nodes |
| node_swap, node_warm | on (3 sweeps), on | swaps at nodes; node MIQP warm start |
| end steps | polish (10⁻³) alone: `root_swap`, `end_prune`, `decided_step` off | (X240: root swap, polish, prune, decided) |
| certificate | 60 s per node flip test | node flip test and one-meter check, both at m |

**Algorithm 2** (the default day; `main_cases.probe_settings`, the standalone's `alg2.configure`; `--budget
12,2000,30000,20000`):

| setting | value |
| --- | --- |
| rung | 5 + 1 against 6 + 0 (registered); 7 + 1 and 3 + 1 also run |
| questions | one-edit rivals, added laterals, new lines at nodes of 5+ children, the load's place; within their target |
| answered | gap ≥ m (the load's place: m + ln 50), every hour |
| leader | changes only to a question better than it by m (`LEAD_MARGIN`), every hour and at the day's end; it is the working tree (steady); climb at most 10 moves |
| feedback | κ_R, prior N(1, 1), p0 = 1/2, within [0.25, 1] |
| weights | HG-W: w_R = 2 / (1 + e^{gap_R / 2}) (since the second freeze) |
| predictions | r + x tan φ at most 0.1 pu per line |
| participants | the participants' world of `FLEX_MODEL.md`: homes' menus (40% take part), microgrids' battery room |
| prices | 1.2 CNY/kWh up, 4 CNY/kWh down |
| budget | 12 customers an order, 2000 CNY an hour, 30 000 CNY a day; ψ = 20 000 CNY / m |
| cap | an hour's orders move at most 25% of the customers' mean demand |
| voltage band | 0.96–1.035 pu, margin 2.33 σ_V, for the leader and every question |
| order rule | the order MIQP (20 s or 1%) started from the exact optimum over 6 customers |
| end of day | climb, polish the leader by m (`prev_root_swap`, `prev_prune` off), then the lower H of it and Algorithm 1's tree on all data (`prev_margin` off: margin 0; a tie keeps the leader) |

## 10. The baselines

| arm | what it is |
| --- | --- |
| builders | the nine starting trees (NJ, RNJ, RG, volt_m and the others), each as it is (`builders.builder_trees`) |
| basic (SB) | Algorithm 1 without the node MIQP: nodes wider than 9 children are skipped in line generation and swaps; the end steps are polish, prune and the decided step (no root swap); no certificate (its flip test is a node MIQP) |
| proposed (VAL0) | everything above |

The greedy union search at wide nodes (XG) exists as a labelled ablation only (E2), not as a baseline.

## 11. Known limits

1. **Single-line generation.** Two lines that pay only together can be missed; on side-by-side cabinets a compromise
   line across both can block both (E3). The pair swap did not help; the probing day is the way out the study tests
   (E4).
2. **The linear model's limit.** A false line that the linear model prefers to the truth by more than its price is
   kept (N0_0 s83, uncertified); prediction 3 reports such a line instead of counting it as a failure.
3. **A place question is answered by the load's own variation, not by orders** (`standalone/UNMETERED_LOAD.md`,
   section 5): the orders move the meters' flows, which are the same in both trees.
4. **Answered is checked hour by hour.** Without z, a question answered during the day can end it below its target
   (9 questions in E9's second round, 3 with z); no tree changed for it.
5. **The predictions use r + x tan φ ≤ 0.1 pu,** so an order's effect on a line beyond that is underpredicted; no
   cable of the cases is beyond it.

## 12. Where everything is

| step | function | file |
| --- | --- | --- |
| balance, gate, model, score | `balance`, `load_share`, `Model`, `Fitter`, `crit`, `P_S`, `BOUND` | `ptid/method/model.py` |
| the load as a leaf | `with_load`, `load_options`, `place_load`, `evidence`, `place_costs` | `ptid/method/identify.py` |
| Algorithm 1 | `identify`, `passes`, `solve`, `price`, `swaps`, `Settings` | `ptid/method/identify.py` |
| the proposed settings | `arm_settings` (VAL0), `limits` | `ptid/runs/main_cases.py` |
| builders | `builder_trees` | `ptid/method/builders.py` |
| tree MIQP | `tree_miqp` | `ptid/method/miqp.py` |
| line generation, node MIQP, price, swaps | `best_addition`, `node_miqp`, `node_price`, `node_swap`, `greedy_union` | `ptid/method/search.py` |
| end steps | `finish`, `polish`, `decided` (`node_probe2.py`); `prune` (`main_cases.py`) | `ptid/runs/` |
| certificate | `certify`, `meter_moves` (`node_probe2.py`); `node_label` (`node_study.py`) | `ptid/runs/` |
| the load's place | `load_place`, `PLACE_MARGIN` | `ptid/runs/node_probe2.py` |
| the probing day | `probe_day`, `ask`, `questions`, `climb`, `target`, `margin`, `kappa_of`, `question_weights`, `order`, `day_end`, `split_rung` | `ptid/runs/probe_cert.py` |
| the day's end | `refit`, `Settings.prev_margin` (VAL0: 0), `KEEP_MARGIN` (m, earlier arms) | `ptid/runs/node_probe2.py` |
| separation, prediction, offers | `separation`, `prediction`, `RB_MAX`, `ProbeSettings` | `ptid/method/probe.py` |
| order rules | `shortlist_exact`, `exact`, `order_miqp`, `kappa_bends` | `ptid/runs/probe_order_exact.py` |
| the cases | `MAIN`, `make_main`, `Case.hidden`, `CONFIRM`, `PREDICTIONS` | `ptid/runs/main_cases.py` |
| the runnable copy | `alg1.py`, `alg2.py`, `run_case.py`, `topo/` | `standalone/` |

## 13. What changed since 2026-11-30

- **Algorithm 1** (2026-12-02 to 12-03): labels and anchors replaced by passes until stable (S), then 240 s per node
  MIQP (X240); 900 s for the first tree MIQP; the root swap at the node MIQP's 240 s (F1, 2026-12-04).
- **Crossing trees** (79ba0b8): a non-laminar set of lines is never a start, a question, a leader or a kept tree.
- **r, x** (7c989bf): true pu with the bound 1 (before: 2 r, 2 x with the bound 2; the same fit).
- **The probing day** (2026-11-30 to 12-04): the one-edit question day of `probe_cert` replaced the root-question
  day of `node_probe2.probe_day`; φ_R in the weights (PHI) and p0 = 1/2 (KAPPA_HALF); the order MIQP in the loop.
- **The decisions of 2026-12-04** (EXPERIMENTS.md section 6): p_s = 2 on every feeder (D1); RB_MAX = 0.1 pu (D2); z
  dropped, κ_R kept (D3); p0 = 1/2 (D4); the load's place at m + ln 50 (D5); the rung 5 + 1 (D6); E7's predictions
  registered (D7, `main_cases.CONFIRM` and `PREDICTIONS`); at the freeze, the leader changes only by m (D9,
  `probe_cert.LEAD_MARGIN`).
- **The unmetered load**: the gate two-sided (2026-12-02); probing models the load (its place a question).
- **The second freeze** (`freeze-20261206`): HG-W, the half-gap weights; the participants' world (`FLEX_MODEL.md`);
  Algorithm 1's undecided lines attached to the next day as questions; the power factor per meter and hour, 0.90-0.99.
- **The third freeze** (`freeze-20261213`, XD): the decided step dropped (Algorithm 1 and the day's end); with it the
  attached questions are empty.
- **The fourth freeze** (2026-12-16, VAL0; phases O and P on seeds 81-86): Algorithm 1 ends with the polish alone
  (no root swap, no prune); a probing day's end polishes the leader by m alone and keeps the lower H of it and
  Algorithm 1's tree (margin 0). Disclosed: against XD, VAL0's day end failed one registered development criterion,
  "5 + 1 worse than its own 6 + 0" in 5 of 96 cases against XD's 2 (the limit 4; each seed group alone passed); the
  user adopted it after that report (EXPERIMENTS.md, phase P).
