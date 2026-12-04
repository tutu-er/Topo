# The proposed method: procedure and code (2026-11-30)

This is the method as the current case studies run it (N11 main case set, E8 hidden source). [METHOD.md](METHOD.md)
explains the draft's Algorithm 1 and 2 in plain words. This file adds what the study changed and shows the code that
does each step. Line numbers refer to commit `cde79ef`.

**In one paragraph.** Smart meters give hourly P, Q and V for every home; the PCC meter gives the transformer's
voltage and power. The method scores every candidate topology (a laminar family of meter groups) by a penalised fit of
a linearised voltage-drop model. It searches for the best tree (Algorithm 1). At junctions with more than 9 children
it searches the best new line exactly with a **node MIQP**, prices that choice by an extended-BIC term, and swaps lines
at their own node. It then prunes lines that no longer pay. Each line gets a **certificate**: the node flip test (no
tree that differs at the line's node scores within m = 4.6) plus a one-meter check. When the data leave a line
uncertain, **probing** (Algorithm 2) replaces passive days with days on which a few homes shift power for an hour. Each
hour's order is chosen to separate the leading tree from its rivals at the least cost. When the PCC reads more than the
meters (a **hidden source**), the unmetered power becomes one more leaf, placed along with the tree.

## Contents

1. [Data, model and score](#1-data-model-and-score)
2. [The hidden source (gate and leaf)](#2-the-hidden-source-gate-and-leaf)
3. [Algorithm 1: identification (arm D)](#3-algorithm-1-identification-arm-d)
4. [The node MIQP and its price](#4-the-node-miqp-and-its-price)
5. [Pruning](#5-pruning)
6. [The certificate of a line](#6-the-certificate-of-a-line)
7. [Algorithm 2: probing at equal data](#7-algorithm-2-probing-at-equal-data)
8. [The hourly order: value, lemma, shortlist and order MIQP](#8-the-hourly-order-value-lemma-shortlist-and-order-miqp)
9. [All settings](#9-all-settings)
10. [The baselines](#10-the-baselines)
11. [Known gaps](#11-known-gaps)
12. [Where everything is](#12-where-everything-is)

---

## 1. Data, model and score

**Data.** T hourly rows for n meters: P, Q (pu) and Y = V0² − V² (T × n); V0² and the PCC power (T).

**Topology as sets.** A line is its **support**, the set of leaves below it. A tree is a laminar family of supports:
any two are nested or disjoint. The leaves are the meters 0..n−1, plus leaf n when a hidden source is modelled.

**Linearised model.** A meter's voltage drop is the sum, over the lines on its path, of r × (active flow through
the line) + x × (reactive flow), with r, x ≥ 0. Meter offsets (each meter's mean) are removed, and the shared PCC
voltage error is whitened by S = I − γ 11ᵀ/n.

**Score** (half-BIC units, lower is better):

```
H(F) = RSS(F) / (2 σ̂²) + β k(F),    β = ½ p_s ln N − λ,    N = T n
```

- RSS(F): the residual of the bounded fit 0 ≤ r, x ≤ 1 pu (0.8 ohm). r and x are each line's resistance and reactance;
  LinDistFlow on V² puts 2 P r + 2 Q x into the drop. (Until 2026-12-04 the code's r, x were 2 r, 2 x with the bound
  2 pu: the same fit.) It is a box-constrained least squares, solved by Gurobi when a bound binds.
- σ̂²: from the saturated model, so it does not depend on any tree.
- k(F): the number of internal lines. p_s ∈ {1, 2} is chosen from whether Q moves apart from P; λ = 1.96.

The code keeps `crit = RSS/(N σ̂²) + α k` with α = (p_s ln N − 2λ)/N, so H = crit × N/2
([model.py:1-15](ptid/method/model.py#L1)). `score()` in the runners returns H directly:

```python
# ptid/runs/node_study.py:230
def score(model, lines):
    """H of the tree with these lines (score units: half-BIC, as in the draft)."""
    return Fitter(model, lines).crit(lines)*model.N/2
```

**Margin.** m = 4.6 score units (`Settings.m`, `node_study.M`). Two trees within m of each other are not told apart.

## 2. The hidden source (gate and leaf)

Some power on the feeder has no meter: unmetered homes, street lights, a charger. The PCC meter sees it.

**Balance (eq. 2).** The unmetered power is the PCC power minus the meters' power and the losses:

```python
# ptid/method/model.py:38
def balance(P, Q, Y, V0sq, Ppcc, Qpcc):
    """Eq. (2): PCC power minus the meters' power and the losses sum_i S_i (V0 - V_i) / V_i."""
    v0 = np.sqrt(V0sq)[:, None]
    v = np.sqrt(V0sq[:, None]-Y)
    rise = (v0-v)/v
    return Ppcc-(P*(1+rise)).sum(1), Qpcc-(Q*(1+rise)).sum(1)
```

**Gate (line 0).** The source is modelled when its mean is at least 1% of the metered mean in size (`GATE = .01`; two-sided since 2026-12-02, so unmetered generation is modelled too):

```python
# ptid/method/identify.py:263
if Ppcc is not None:                                                     # line 0: the gate
    u = balance(P, Q, Y, V0sq, np.asarray(Ppcc, float), np.asarray(Qpcc, float))
    gate.update(share=load_share(P, u), load=load_share(P, u) >= st.gate)
    if not gate["load"]:
        u = None
```

**The source as leaf n.** With u modelled, `Model` adds a column with u's flow and gives the source no voltage row
([model.py:112-116](ptid/method/model.py#L112)). Every candidate meter grouping M then enters the pool twice: as M (the
source elsewhere) and as M ∪ {n} (the source below it). Two more kinds of line enter too: {i, n}, the source beside
meter i, and all meters without the source, the source at the PCC:

```python
# ptid/method/identify.py:75
def with_load(groupings, n):
    out = [tuple(range(n))]
    for M in groupings:
        out += [tuple(M), (*M, n)]
    out += [(i, n) for i in range(n)]
    return lines_of(out, n+1)
```

Each builder tree is started with the source at its best place (`place_load`). At the end the method reports the
source's **path** (the meter groups of the lines that hold leaf n) and the cost of **every place** in the final meter
tree, relative to the best one (`place_costs`, [identify.py:406](ptid/method/identify.py#L406)). The node MIQP
treats the source as one more child at its node, so a cabinet union is chosen with or without it.

## 3. Algorithm 1: identification (arm D)

`identify()` ([identify.py:253](ptid/method/identify.py#L253)) is the whole of Algorithm 1. The proposed arm D calls it
with the settings of §9 and then prunes (§5) and certifies (§6). The runner is `main_cases.one()`
([main_cases.py:720](ptid/runs/main_cases.py#L720)).

```
identify(P, Q, Y, V0², Ppcc, Qpcc, st):
  0  gate: model the hidden source as leaf n when |its share| >= 1%
  1  model: offsets, whitening, sigma^2 (saturated), price beta
  2  pool: every group of the nine builder trees (NJ, RNJ, RG, volt_m, ...); with the source, each with and without it
  3  first tree = solve(pool, starts = builder trees)
         local search from every start (5 s each), the best start to convergence
         tree MIQP over the pool from it; its claims checked; the better tree to convergence again
  4-11 refine, at most `rounds` = 2 anchored searches:
         label every group of the tree (flip tests, §3.1); anchors = decided groups
         anchored universe (unions of at most K = 9 units inside each anchor)
         solve over the universe with every anchor required
         price: add the best paying line while one exists (§4); re-solve if lines were added
         line swaps at their own nodes (§4.3)
       stop when anchors repeat, nothing was added, pricing is complete and the gap closed; else the round limit
  12 with the source: its path, the cost of every place
```

### 3.1 Labels and anchors

For each group M of the tree, the flip test asks for the best tree that decides M the other way, within the pool
(`label_groupings`, [labels.py:106](ptid/method/labels.py#L106)). Cheap local flips can only open a group. The flip
MIQP excludes every line expressing M. It gives **decided** when no flipped tree is within m, **open** when a feasible
rival is within m, and **unsettled** otherwise. Decided groups become anchors. The next tree MIQP must keep them, which
shrinks its search to the anchored universe ([anchors.py:34](ptid/method/anchors.py#L34)).

### 3.2 First tree and re-solves

`solve()` ([identify.py:103](ptid/method/identify.py#L103)) runs the local search to convergence: no single removal,
or addition with its crossing lines dropped, lowers the score. It then runs the tree MIQP (`tree_miqp`,
[miqp.py:105](ptid/method/miqp.py#L105)), with one binary per pool line, no crossings, and r = x = 0 unless chosen.
The MIQP's claims are checked. A bound above a known tree, or a claimed optimum that one local move improves, is
discarded as a numerical failure.

## 4. The node MIQP and its price

This is the paper's core: the part that finds short root lines (cables to street cabinets) at wide junctions.

### 4.1 Pricing a node

At every node of the current tree, pricing asks for the best new line: a union of 2 to c − 1 of the node's c children
([search.py:260](ptid/method/search.py#L260)).
- **c ≤ K = 9:** every union is fitted (enumeration).
- **c > 9:** the node MIQP. The proposed arm starts it from a greedy union (`node_warm`), so it never returns a worse
  union than the greedy search.
- **Basic:** skips such nodes (`wide_node_miqp=False`).

```python
# ptid/method/search.py:292 (inside best_addition)
if len(kids) > max_children:                       # too wide to enumerate: the node MIQP
    if not wide_node_miqp:
        info["unproved"] += 1                      # basic: the wide node is skipped
        ...
        continue
    start = None
    if node_warm:
        g = greedy_union(model, tree, kids)
        start = {a for a, kid in enumerate(kids) if set(kid) <= set(g)} if g is not None else None
    line, _, status, bound = node_miqp(model, tree, kids, node_seconds, return_bound=True, start=start)
    ...
    improves = current-value-extra > PRICING_TOL   # extra = node_price(c): the line must pay it
```

The best paying line is added. Pricing repeats, up to `repairs` = 10 lines per round, and then the tree is solved again
([identify.py:144](ptid/method/identify.py#L144)).

### 4.2 The node MIQP (eq. 10)

At node v with children a = 1..c (each a set of leaves), choose binaries z_a, with z_a = 1 when child a joins the new
line, such that 2 ≤ Σ z_a ≤ c − 1. Every coefficient of the tree is refitted at the same time.

The new line's r enters meter rows of child a through the flow of child b only when both are in it: u_ab = r z_a z_b.
McCormick inequalities make this exact at binary z, so the fit stays linear in the continuous variables:

```
u_ab <= r,   u_ab <= R z_a,   u_ab <= R z_b,   u_ab >= r - R (2 - z_a - z_b)        (R = 1 pu, same for x with v_ab)
minimise   ||A [theta; u; v] - c||^2 / N + alpha (lines + 1)
```

([search.py:59](ptid/method/search.py#L59)). Gurobi returns the best union and a lower bound on every union at the
node. With `exclude`, the same model is the node's **flip test** (§6): the best other union, and a bound on all of them.

### 4.3 The price of a wide node (extended BIC)

A node with c children offers 2^c − c − 2 unions. Choosing the best of that many is a multiple comparison, so a line
found at a node with c > 9 children pays extra:

```python
# ptid/method/search.py:223
def node_price(model, children_count, gamma):
    """gamma ln(2^c - c - 2) in score units (the extended BIC of Chen and Chen, 2008)."""
    if gamma <= 0:
        return 0.
    c = children_count
    return gamma*math.log(2**c-c-2)/(model.N/2)
```

With γ = 0.5 and c = 16, the extra price is 0.5 × ln(65 518) ≈ 5.5 score units.

### 4.4 Line swaps at their own node

Pricing only adds lines. A line that is one lateral too wide stays whenever adding the right line does not pay. So,
after pricing, each tree line L (largest first) is taken out, and the best union of its parent's children takes its
place when it lowers the score ([search.py:336](ptid/method/search.py#L336)). This uses enumeration at ≤ 9 children
and the node MIQP started at L beyond. The number of lines stays the same, so no price enters. Anchors stay. There are
at most 3 passes per round.

## 5. Pruning

Pricing can add a line early that stops paying once a later line explains the same data. After Algorithm 1, the
proposed arm drops such lines, one at a time, the worst first ([main_cases.py:830](ptid/runs/main_cases.py#L830)):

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
            margin = score(model, rest)-h-price      # what C is worth, less its node's price
            if margin < 0 and (worst is None or margin < worst[0]):
                worst = (margin, C)
        if worst is None:
            return tree, removed
        tree = [D for D in tree if D != worst[1]]
        removed.append(worst[1])
```

With a hidden source, pruning works on the lines over the meters and the source (`out["lines"]`). The meter tree is
read from them afterwards.

## 6. The certificate of a line

A line is **certified** when both checks pass ([node_probe2.py:141](ptid/runs/node_probe2.py#L141)):

```python
def certify(model, tree, line, n, seconds=SECONDS):
    """The node flip test and the one-meter check across the line's boundary."""
    lab = node_label(model, tree, line, seconds)
    gap = min((g for g, _, _ in meter_moves(model, tree, n, cross=tuple(line)).values()), default=math.inf)
    return dict(node=lab["decision"], meter_gap=float(gap), decided=lab["decision"] == "decided" and gap >= M)
```

1. **Node flip test** ([node_study.py:316](ptid/runs/node_study.py#L316)). Take the line out, so its children join
   its parent node v, and compare the tree with two kinds of alternative:
   - the tree without the line (gap_flat);
   - every tree with any other union of v's children in its place: the node MIQP with the line's union excluded by a
     no-good cut. Its lower bound covers every such union (gap_other_low).

   The test passes when min(gap_flat, gap_other_low) ≥ m. Sibling lines at the same node are also tested in pairs
   (`pair_test`, a two-line node MIQP), because moving a lateral from one sibling to the other changes both.
2. **One-meter check** ([node_probe2.py:91](ptid/runs/node_probe2.py#L91)). Every tree with one meter moved into or
   out of the line must score at least m worse. This catches a line certified one meter short.

The runner certifies every found cabinet line and every extra line over half the meters. A wrongly certified extra line
counts as a wrong decision.

## 7. Algorithm 2: probing at equal data

**The design (N10).** Every arm has the same 8 days of readings, and probing days replace passive days. In
**(8 − k) + k**, Algorithm 1 runs on the first 8 − k passive days, and then k days are probed. The days are the same
simulated days in every arm (same loads, same meter noise); only the orders differ. **8 + 0** is the control: arm D
on all 8 passive days, also finished with the root swap and the polish below. The study runs 7 + 1, and 6 + 2 in
development.

`node_probe2.one()` ([node_probe2.py:281](ptid/runs/node_probe2.py#L281)) runs one evaluation; `main_cases.probe_one()`
([main_cases.py:1113](ptid/runs/main_cases.py#L1113)) sets the budget and the switches.

```
for k in (1, 2):
    data = the first 8 - k days
    tree = refit(data)                                    # Algorithm 1, finish, prune
    for day in 1..k:
        data, log = probe_day(tree, data)                 # 24 hourly gates, with orders
        tree = refit(data, prev=tree)                     # keep the better of the new and the day's starting tree
    report: cabinet lines found and certified, F1, meters with the right path, cost
```

### 7.1 One probing day (`probe_day`, [node_probe2.py:182](ptid/runs/node_probe2.py#L182))

**At the start of the day (targets fixed for the day):**
1. **Polish:** single-meter moves, the best first, while one lowers the score.
2. **The root question:** the tree's largest line containing another line is taken out (`question`). At the root
   junction, the leading union S comes from a node scan (the node MIQP). The competing trees are the tree without a
   line there, S, and every union that differs from S by one child (`hypotheses`,
   [node_probe.py:62](ptid/runs/node_probe.py#L62)).
3. **Edits:** every meter's best move, and the best union of the meters hanging directly from each node (2–9 of them,
   enumerated), when the edited tree scores within m.

**Every hour h = 0..23 (a gate):**
1. Refit every candidate tree on all data so far: a bounded least squares per tree, with σ̂² recomputed. Every 6 hours
   the root union S is rescanned by the node MIQP. Edits that improve the leading tree are applied to the whole root
   family. Each edit's rival is the leader with that edit undone, or made.
2. The leader is the lowest score; the rivals are the trees within m of it. When no rival is within m at two
   consecutive gates, the day buys nothing more.
3. Otherwise choose the next hour's order (§8) within the hour's budget, the day's budget left, the voltage band of
   every tree, the transformer rating, and the cap: the hour's orders together move at most 25% of the feeder's mean
   hourly load (`AGG_SHARE`).
4. Simulate the hour with the order (the AC power flow; the ordered homes' meters see it), and append the readings.

```python
# ptid/runs/node_probe2.py:200 (the hourly gate, shortened)
for h in range(24):
    model, _ = model_of(data)
    S, root = hypotheses(model, flat, kids, S, h > 0 and h % 6 == 0, seconds, node)
    ...                                                        # edits applied, rivals built
    H = {k: score(model, T) for k, T in trees.items()}
    lead = min(H, key=H.get)
    gaps = {k: H[k]-H[lead] for k in H if k != lead}
    settled = settled+1 if all(g >= M for g in gaps.values()) else 0
    if arm != "passive" and settled < 2 and budget > 1e-6:
        rivals = [k for k, g in gaps.items() if g < M]
        fc = probe.forecast(data, data["P"], data["Q"], first_hour+h)
        pred = {k: probe.prediction(model, trees[k], fc) for k in [lead, *rivals]}
        now = {k: dict(high=gaps[k], kind="inside") for k in rivals}
        ...
        _, u, cost = shortlist_exact(case, budget)            # ORDER_RULE = "shortlist" (§8.3)
    data = join(data, sim.hours(first_hour+h, 1, u))
```

### 7.2 End of the day (`refit`, [node_probe2.py:263](ptid/runs/node_probe2.py#L263))

`ST` is arm D's settings (§9): `main_cases.probe_settings` sets it in each worker (`PROBE_LIMITS = "mid"`), so the
probing ladder starts from, and ends each day with, the same Algorithm 1 as the proposed arm.

```python
def refit(data, seconds=SECONDS, prev=None):
    out = identify(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"], ST)   # Algorithm 1
    model, _ = model_of(data)
    tree, moves = finish(model, [tuple(g) for g in out["tree"]], seconds)    # root swap, then polish
    if PRUNE_DAYS:
        tree = prune(model, tree)[0]
    if KEEP_BETTER and prev is not None:            # the day's starting tree, finished and pruned on all data
        old, old_moves = finish(model, [tuple(g) for g in prev], seconds)
        if PRUNE_DAYS:
            old = prune(model, old)[0]
        if score(model, old) <= score(model, tree):
            tree, moves = old, old_moves
    return tree, model, moves
```

- **Root swap** (`finish` → `node_scan` and `final_tree`): the node MIQP at the root. Its best union is adopted when
  it beats the tree by the node price, or by 0 when it replaces the tree's own line there.
- **Keep-better:** a rerun of Algorithm 1 can drop a line that the day's data support. The day's starting tree,
  finished on all data, is kept when it scores at least as well.
- **The two probing fixes from development** (seed 81, iteration 4):
  - the 25% cap on each hour's orders: orders moving 40–200% of a day's energy made the linear model misfit, and
    Algorithm 1 added false shared lines;
  - pruning at the end of each day.

## 8. The hourly order: value, lemma, shortlist and order MIQP

### 8.1 What an order is worth

For the leader and a rival j, the predicted (whitened) voltage signals for the next hour differ by d_j + G_j u, where
u is the order (pu per meter). Their separation is

```
q_j(u) = (d_j + G_j u)ᵀ W_j (d_j + G_j u),     W_j = (σ̂² I + ½ Σ_lead + ½ Σ_rival)⁻¹
```

([probe.py:109](ptid/method/probe.py#L109)). If the leader is true, the log-likelihood ratio gained in that hour is
Z ~ N(q/2, q) (Lemma 4). Rival j still needs δ_j = m − (its current gap) to be decided, and evidence beyond that is
worth nothing. So the order's value is

```
J(u) = ψ Σ_j [ κ(δ_j, q_j(u)) − κ(δ_j, q_j(0)) ] − cost(u),        κ(δ, q) = E min(δ, Z)
```

The order is bought only when J > 0. ψ is the value of a resolved question per score unit: 20 000 CNY / 4.6 in the
main case.

**The offer menu.**
- 40% of the homes take part (a fixed draw), each with 3 kW up and 3 kW down.
- Each participant offers 4 sizes in each direction, within its headroom, the voltage band (0.96–1.035 pu with a
  margin of 2.33 σ_V for the leader and every rival) and the transformer rating.
- An increase costs 1.2 CNY/kWh and a reduction 4 CNY/kWh.

### 8.2 The lemma (shape of κ)

```
κ''(q) = φ(b) / (4 √q) · [ 1/q − (δ/q + 1/2)² ],       b = (δ − q/2)/√q
```

The sign of the bracket is the sign of √q − q/2 − δ. Its roots in s = √q are 1 ± √(1 − 2δ). Hence:

1. **δ ≥ 1/2:** κ(δ, ·) is concave on (0, ∞), because max_q (√q − q/2) = 1/2.
2. **0 < δ < 1/2:** κ(δ, ·) is concave on (0, q₋], convex on [q₋, q₊] and concave on [q₊, ∞), with
   **q± = (1 ± √(1 − 2δ))²**.

Also κ(δ, 0) = 0 with slope 1/2, and κ ≤ min(δ, q/2). The checks in
[tests/test_probe_order.py](ptid/tests/test_probe_order.py) confirm that κ'' changes sign at q₋ and q₊.

```python
# ptid/runs/probe_order_exact.py:233
def kappa_bends(delta):
    r = math.sqrt(1-2*delta)
    return max(1-r, 0.)**2, (1+r)**2
```

### 8.3 The rule used in the loop: shortlist + exact

The order is the exact optimum over the 6 customers whose best single offer carries the most evidence value. They are
ranked before price, so customers worth buying only together are kept. With 6 or fewer eligible customers, this is
the exact optimum of the whole menu ([probe_order_exact.py:153](ptid/runs/probe_order_exact.py#L153)):

```python
def shortlist_exact(case, budget, K=6):
    groups = menu(case, budget)
    if len(groups) > K:
        preds = [case.lead, *case.rivals.values()]
        best = {}
        for i, opts in groups.items():
            for a, _ in opts[1:]:
                u = np.zeros(case.model.n)
                u[i] = a
                if node_probe.band_ok(preds, u, case.forecast, case.model.sigma2):
                    best[i] = max(best.get(i, -math.inf), order_value(case, u))
        keep = sorted(best, key=best.get, reverse=True)[:K]
        mask = np.zeros(case.model.n)
        mask[keep] = 1.
        case = SimpleNamespace(**{**vars(case), "up": case.up*mask, "down": case.down*mask})
    j, u, c, *_ = exact(case, budget)            # enumeration of every order over the shortlist
    return j, u, c
```

On 64 benchmark hours with up to 8 customers, it reached the exact optimum in 64. The earlier ratio greedy reached it
in 18. It takes about 0.1 s per hour.

### 8.4 The order MIQP (exact over the whole menu, with a certificate)

Each offer k becomes a binary x_k, and u = P x. The constraints are:
- at most one offer per customer;
- the homes limit, the budget, the 25% cap and the transformer limit;
- the voltage band of every tree, active only when something is bought.

Each q_j(x) is a quadratic in binaries. Each evidence term t_j is bounded above, exactly at chosen touch points:

| rival | bound on t_j | q_j |
| --- | --- | --- |
| δ_j ≥ 1/2 (concave) | tangents of κ at the touch points, and t_j ≤ δ_j | q_j ≤ quadratic (κ nondecreasing) |
| δ_j < 1/2 | a piecewise-linear U ≥ κ: tangents on the two concave pieces, chords on the convex piece | q_j = quadratic |

```
maximise  ψ Σ_j t_j − cost·x − ψ Σ_j κ(δ_j, q_j(0))      (Gurobi, NonConvex = 2)
```

Gurobi's bound is an upper bound on the true optimum. Rescored with κ, its order is a lower bound. Each round adds
every rival's q at the solution as a touch point, so the bound equals the truth at that order. Because the orders are
finite, the rounds end at a **proven optimum**, or at the time limit
([probe_order_exact.py:270](ptid/runs/probe_order_exact.py#L270)).

**Status:**
- With the first bound (tangents of κ(max(δ, ½), ·)), it reached the exact optimum in 63 of 64 hours, with a 5.7–7.2%
  certificate gap.
- All of that gap came from nearly decided rivals (δ < ½).
- With the bend-aware bound, the gap was 0.0–0.2 in 4 of 4 hours checked, all proven optimal.
- The 96-hour rerun is pending.
- The loop uses shortlist + exact, and the MIQP checks how close it gets. See
  [experiments/probe_order/ORDER_MIQP.md](experiments/probe_order/ORDER_MIQP.md).

## 9. All settings

**Identification, arm D** (`main_cases.limits("mid")` and `arm_settings`, [main_cases.py:699](ptid/runs/main_cases.py#L699)):

| setting | value | meaning |
| --- | --- | --- |
| m | 4.6 | margin of decisions (score units) |
| λ | 1.96 | structural prior |
| gate | 1% | hidden source modelled above this share |
| K | 9 | nodes up to 9 children enumerated; wider ones by the node MIQP |
| rounds, repairs | 2, 10 | anchored searches; lines added by pricing per round |
| short/long_seconds | 60 s | tree MIQP limit |
| flip_seconds | 30 s | flip MIQP limit (labels) |
| node_seconds | 60 s | node MIQP limit |
| start_seconds | 5 s | local search first pass per start |
| node_gamma γ | 0.5 | extended-BIC price at wide nodes |
| node_swap | on (3 passes) | line swaps at their own node |
| node_warm | on | node MIQP started from the greedy union |
| prune | on (γ 0.5, K 9) | after Algorithm 1 |
| certificate | 60 s per node flip test | node flip test + one-meter check |

**Probing** (`main_cases.probe_one`, budget `12,2000,30000,20000`):

| setting | value |
| --- | --- |
| days | 7 + 1 (and 6 + 2 in development) against 8 + 0 |
| participants | 40% of homes, 3 kW up and down, 4 sizes each way |
| prices | 1.2 CNY/kWh up, 4 CNY/kWh down |
| budget | 2000 CNY per hour, 30 000 CNY per day |
| ψ | 20 000 CNY / 4.6 per score unit |
| cap | an hour's orders move at most 25% of the feeder's mean hourly load |
| order rule | shortlist + exact over 6 customers |
| voltage band | 0.96–1.035 pu, margin 2.33 σ_V, for the leader and every rival |
| stop buying | no rival within m at two consecutive gates |
| root rescan | node MIQP every 6 hours |
| end of day | Algorithm 1 (arm D's settings above), root swap, polish, prune, keep-better |

## 10. The baselines

| arm | what it is |
| --- | --- |
| builders | the nine starting trees (NJ, RNJ, RG, volt_m and the others), each as it is ([builders.py:31](ptid/method/builders.py#L31)) |
| basic (B) | Algorithm 1 with line swaps but no node MIQP: nodes over 9 children are not searched (`wide_node_miqp=False`), no extended price, no pruning |
| proposed (D) | everything above |
| E8 only: D0, B0 | the same with the PCC ignored (no hidden source modelled) |

The greedy union search at wide nodes (`wide_node_greedy`, arm L) exists as an ablation only. It is not a baseline.

## 11. Known gaps

1. **Fixed 2026-11-30: probing's Algorithm 1 now uses arm D's settings.** Before, `node_probe2.ST` was
   `settings(SHORT)["D"]`: 20 s tree solves, a 30 s node MIQP and no warm start. In development, the 30 s cold node
   MIQP missed lines at 16–20 children. Iterations 1–5 on seed 81 ran with the old settings; the confirmation and later
   runs use `probe_settings` (`PROBE_LIMITS = "mid"`). Probing takes longer.
2. **Probing does not model a hidden source.** Its candidate trees are meter trees. E8 tests identification only.
3. **The gate is one-sided.** Unmetered generation (PCC below the meters) is not modelled.
4. **Single-line pricing.** Two lines that pay only together can be missed. The pair flip test checks siblings, but
   pricing adds one line at a time.
5. **The order MIQP is not in the loop.** The loop uses shortlist + exact; the MIQP is the certified reference.

## 12. Where everything is

| step | function | file |
| --- | --- | --- |
| balance, gate share | `balance`, `load_share` | [ptid/method/model.py:38](ptid/method/model.py#L38) |
| model, score, bounded fit | `Model`, `Fitter`, `crit` | [ptid/method/model.py:103](ptid/method/model.py#L103) |
| source as a leaf | `with_load`, `load_options`, `place_load`, `place_costs` | [ptid/method/identify.py:75](ptid/method/identify.py#L75) |
| Algorithm 1 | `identify`, `refine`, `solve`, `price`, `swaps` | [ptid/method/identify.py:253](ptid/method/identify.py#L253) |
| settings | `Settings` | [ptid/method/identify.py:40](ptid/method/identify.py#L40) |
| starting trees | `builder_trees` | [ptid/method/builders.py:31](ptid/method/builders.py#L31) |
| tree MIQP | `tree_miqp` | [ptid/method/miqp.py:105](ptid/method/miqp.py#L105) |
| labels (flip tests) | `label_groupings` | [ptid/method/labels.py:106](ptid/method/labels.py#L106) |
| anchored universe | `anchored_universe` | [ptid/method/anchors.py:34](ptid/method/anchors.py#L34) |
| pricing, node MIQP, price, swaps | `best_addition`, `node_miqp`, `node_price`, `node_swap`, `greedy_union` | [ptid/method/search.py:59](ptid/method/search.py#L59) |
| arm D, pruning, certificate run | `arm_settings`, `one`, `prune` | [ptid/runs/main_cases.py:709](ptid/runs/main_cases.py#L709) |
| node flip test | `node_label`, `pair_test` | [ptid/runs/node_study.py:316](ptid/runs/node_study.py#L316) |
| one-meter check, certificate | `meter_moves`, `certify` | [ptid/runs/node_probe2.py:91](ptid/runs/node_probe2.py#L91) |
| probing day, end of day | `probe_day`, `refit`, `finish`, `polish` | [ptid/runs/node_probe2.py:182](ptid/runs/node_probe2.py#L182) |
| root family | `hypotheses` | [ptid/runs/node_probe.py:62](ptid/runs/node_probe.py#L62) |
| separation, prediction, offers | `separation`, `prediction`, `feasible_blocks` | [ptid/method/probe.py:86](ptid/method/probe.py#L86) |
| order rules | `shortlist_exact`, `exact`, `order_miqp`, `kappa_bends`, `kappa_upper` | [ptid/runs/probe_order_exact.py:153](ptid/runs/probe_order_exact.py#L153) |
| hidden-source cases (E8) | `Case.hidden`, `hidden_load`, `source_lines`, `hidden_instances` | [ptid/runs/main_cases.py](ptid/runs/main_cases.py) |
| main case set | `MAIN`, `make_main` | [ptid/runs/main_cases.py](ptid/runs/main_cases.py) |
