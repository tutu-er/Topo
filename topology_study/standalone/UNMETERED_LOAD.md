# The unmetered load in Algorithms 1 and 2

An unmetered load is power that the PCC meter (the transformer's LV side) sees but no customer meter does. Examples
are street lights, an unmetered home, a charger, or PV that nobody meters. Both algorithms model it as one more leaf,
`s`, of the tree. Its place, the lines it hangs below, is unknown like every other part of the tree, and it is found,
tested and certified like them. This note gives the mathematics, then where each piece is in the code. The line numbers
are those of `algorithms.tex`.

## 1. Data and the balance (model.balance)

The data are hourly readings:
- every meter `i = 1..n`: `P_i,t`, `Q_i,t`, `V_i,t`;
- the PCC: `V0_t`, `P^PCC_t`, `Q^PCC_t`.

The unmetered power is what the PCC sends out beyond the meters' power and their losses (eq. 2):

    u^P_t = P^PCC_t - sum_i P_i,t (1 + rho_i,t),     rho_i,t = (V0_t - V_i,t) / V_i,t

`u^Q_t` is defined the same way. `rho` charges each meter's power with the losses of its own voltage drop. So `u` is
the unmetered load plus whatever error that loss model makes.

## 2. The gate (Algorithm 1, line 1; model.load_share, GATE = 0.01)

    share = mean_t u^P_t / mean_t sum_i P_i,t ;     the load is modelled  <=>  |share| >= 1%

Below 1% in size (the main cases' loss error stays within +-0.66%), `u` is taken as error and no load is modelled.
Above it, `u` is the flow of leaf `s` (leaf number `n` in the code). A negative share is generation that nobody meters.
The gate was one-sided until 2026-12-02. Everything after it does not depend on the sign: on the check feeder,
unmetered generation of -5% and -10% is placed as a load is (`load_sign_check.py`, section 7).

## 3. The model with the load as a leaf (model.Model)

**Leaves and flows.** The leaves are the `n` meters and `s`. A line is a set `C` of 2 to `n` leaves (fewer than all
`n + 1`). Its flow sums its leaves' flows, with the load's flow taken to be `u`:

    P_C,t = sum_{j in C} P_j,t ,    P_s,t := u^P_t      (Q likewise)

**Voltages.** Only meters have voltage rows; `s` has none:

    y_i,t = V0_t^2 - V_i,t^2  ~=  sum_{C in T, i in C} 2 (r_C P_C,t + x_C Q_C,t)

So the load's flow runs through exactly the lines of `T` that hold `s`, its path. It lowers the voltage of every meter
below those lines and of no other meter. Where the load is changes which meters' voltages carry `u`, and that is what
the data see.

**Score.** It is the same as without the load (eqs 3-5):

    H(T) = RSS(T) / (2 sigma^2) + beta k(T),    beta = 1/2 ln[N (1 + (N - 1) eta_s)],    N = hours x n

(the P2 line price, `eta_s` the information ratio of the passive hours; `model.line_price`, `information_ratio`).

The parts:
- `RSS` is the bounded least-squares residual under `M`. `M` removes each row's offset and whitens the shared PCC error
  across the meters with `S = I - gamma 1 1'/n`.
- `sigma^2` comes from the saturated fit with every `R_ij, X_ij` free, the load's `R_is, X_is` free as well, and the
  load's profiles projected out (`time_basis`). So `sigma^2` does not depend on where the load is.

## 4. Algorithm 1 with the load

**Line 3, the builders.** The nine builders build trees over the meters, with the load's profiles removed first
(`builders.d1(u)`). Each line's votes count meter groupings.

**Line 4, the pool and the starts.** `Omega` is the meter groupings with at least 3 votes. With the load the pool
becomes (`identify.with_load`):

    Omega_s = { M, M + {s} : M in Omega }  +  { {i, s} : every meter i }  +  { the trunk: all meters, s outside }

- `M + {s}`: the load below line `M`.
- `{i, s}`: the load beside meter `i`, on its service cable's bus.
- The trunk: a cable shared by every meter, with the load outside it, at the PCC.

The starts are the builder trees, each with the load at its best place (`identify.place_load` over `load_options`): `s`
below `D` for every line `D` of the tree, at the root, or at the PCC beside the trunk.

**Lines 5-6, local search and the tree MIQP.** These run over `Omega_s` as eq. 9 states. Each line has a binary.
Crossing lines exclude each other, and `M` and `M + {s}` are nested, so both may be chosen (the load then hangs between
them).

**Lines 9-11, line generation with the node MIQP.** At a node `v` of `T`, the children `c(v)` are `T`'s largest lines
inside `v`, plus the leaves of `v` outside them. The load `s` is one of them when it hangs at `v`. The node MIQP
(eq. 10) gives each child a binary `z_a`. The new line's coefficients enter through `w_ab = r z_a z_b` (McCormick
inequalities make them exact at binary `z`).

The meter rows of child `a` see the flow of child `b`, and the other way round. The load child has no meter rows, but
its flow `u` enters the other children's rows through these pair terms. So a union that holds `s` is a line that
carries the load, for example a cabinet cable with the load behind it. The node MIQP chooses it on the same score, and
its bound covers those unions too.

**Line 12, swaps.** A line swaps for the best union of its parent's children, the load among them.

**Line 13, polish (inside the loop).** Polish makes leaf moves. A move `(i -> D)` takes leaf `i` out of every line and hangs it
directly from `D` (or from the root). `i` then joins `D` and every line that holds `D`, both taken without `i`, so the
result is a tree. With the load, `i` ranges over the meters and `s`: a move of `s` is a move of the load's place. A
line holds 2 to `n` leaves, so the trunk (all `n` meters) survives.

**Line 15, the certificate of a cabinet line `L`.** A cabinet line is certified on its meters, which are what the
paper measures. Whether the load is behind that cable is a separate question, the load's place (line 16). Both tests
must clear `m = 4.6`:
- the node flip test: every other union of `L`'s node's children scores at least `m` worse, by the node MIQP's proved
  bound. The load is among the children when it hangs there. The one union that differs from `L` only by the load has
  `L`'s meters, so it is not a rival and is excluded together with `L`;
- the one-meter check: every move of one meter into or out of `L` scores at least `m` worse.

Without the exclusion, a small load whose place the data cannot settle would leave every cabinet cable near it
uncertified, although its meters are settled. It is not the main reason the earlier E8 runs (arm D) certified only 1 of
12 cabinet lines: on the same four evaluations without a load, arm S certifies 1 of 4. Eight days settle few cabinet
lines at m, with or without a load. On the E8 twin A1_0 (52 meters, 10% homes behind the cabinet cable of 37 meters), the cable was not
certified when the load counted against it: the node was open, and the one-leaf check's gap, 2.94, was the load's
place gap. On its meters it is certified (node decided, one-meter gap 8.89), and the load's place is reported as
undecided (gap 2.94) by its own certificate (`experiments/node_miqp/diagnostics/load_cert_compare.py`).

**Line 16, the load's place.** It reports:
- `path`: the meter groupings of the lines that hold `s`, smallest first;
- `place`: the first of them, or `root` when no line holds `s`.

The place is certified, as a line is, by its moves:

    place gap = min over every move of s (to the root, or under any line of T) of  H(T with s moved) - H(T)
    the place is decided  <=>  place gap >= m_s = m + ln 50 = 8.5      (node_probe2.PLACE_MARGIN)

The place is chosen among about 50 rivals (E5's calibration: the plain places and the copies of the lines below), so
its margin carries ln 50, as the node MIQP's price carries gamma ln of the number of unions it chooses among
(`search.node_price`, gamma = 1/2 there, 1 here). Until 2026-12-04 the place was decided at `m`; the counts of E8
below were taken at `m`.

**What the place certificate can get wrong: a copy.** With the load, a tree can hold both `M` and `M + {s}`: the load
taps `M`'s cable partway, between two cables with the same meters. That is a real topology, and it is the only way
the model can add `u` to the rows of `M`'s meters alone. So a copy pays when those rows happen to follow `u`'s profile.
`m` bounds each comparison, but the load brings about one copy per line, so now and then one clears `m` by chance.
E8 has one such case in 21 places decided at `m`. On A2p_1 with 10% homes at the cabinet's bus, a copy of lateral
(3,4,5,6) scored 7.1 better than the true tree: at `m_s` that place is open. In E5's calibration no wrong place led the
true one by 8 or more (0 of 144 noise draws; by `m`, 1). The gain stays with the load's true power as `u` and with no meter gain errors,
and it goes with the noise: with the meters' noise redrawn three times the copy loses (-2.8, -2.7, -2.8), and so does
every other copy (`experiments/node_miqp/diagnostics/load_copy_check.py`). The decided place was still behind the
right cabinet; only the lateral was wrong.

The evidence that a load exists at all (eq. 12, `identify.evidence`) compares the model without the load (`u = 0`,
the same `sigma^2`) with the model with it:

    D = min H_0 - min H      with bounds  L_0 - U_1 <= D <= U_0 - L_1

The bounds come from the tree MIQPs' bounds and the best trees found.

## 5. Algorithm 2 with the load

**The day's leaves.** The gate decides once, at the day's start: the load is modelled when the data say so or when the
start tree already holds it. Every tree of the day then has the same leaves (`node_study.model_of(data, load=...)`).

**The forecast and eq. 13.** An hour's prediction uses the flows of every leaf: the meters' `P, Q` and the load's `u`
from the balance (`probe_cert.leaf_flows`). For a tree with fitted `theta`, its prediction is `s(u) = Phi theta`,
built on the forecast hour's mean flows. The load's mean profile is in `Phi`, through the lines that hold `s`.

**The questions.** The load is a special line here, as the earlier day's "place" target was (`method/probe.py`):
- every line `L`'s one-edit rivals include the moves of `s` across `L`;
- the load's place is a question of its own: the trees with `s` at the root or under any line of `T`
  (`probe_cert.load_places`). They are kept when within `m_s` of the leader, and then while not answered, that is
  while their gap is below `m_s` (`probe_cert.target`), as Algorithm 1 decides the place.

The hourly refit, the leader rule and the calibration treat these questions as they treat any rival: the working tree takes another place for the load when it scores better by `m`, and the
question about the earlier place then stays open from the new working tree until its gap reaches `m_s`.

**What answers a place question.** Two trees that differ only in the load's place differ only in which lines carry `u`.
In eq. 13:

    q_R(v) = (d0 + G v)' Sigma^-1 (d0 + G v),    d0 = s_lead - s_rival,    G = ds_lead - ds_rival

- `d0` differs through the load's own forecast flow.
- `G` is the response to orders `v` at the meters. Each order moves a meter's flow through that meter's lines, and
  those are the same in both trees. So `G` differs only through the refitted coefficients.

A place question is therefore answered by the load's own variation over the day (the passive evidence
`e_R(0) = q_R(0)/2` an hour), not by orders. The order MIQP gives it next to no value: whatever its weight, the best
order for it adds next to nothing to the expected evidence. That is the physics, not a gap in the method.

**The day's end (DUAL).** It is the same as without the load. Algorithm 1's first tree on all the day's data makes its
own gate decision on those data (it may differ from the day's start); the day's leader enters on that model's leaves
(`node_probe2.on_leaves`: without leaf `s` when the model has no load; with it, a leader that does not hold `s` has the
load at the root). Both go through Algorithm 1's loop, whose swaps and polish move `s` too, and the lower `H` is kept.
The day reports the load's path and place gap, and `path_right` when the truth is known.

## 6. Code

| what | where |
| --- | --- |
| balance, gate | `topo/method/model.py`: `balance`, `load_share`, `GATE` |
| model with the load | `topo/method/model.py`: `Model(P, Q, Y, V0sq, u)` (`leaves = n + 1`, flows `[P, u]`), `saturated_sigma2`, `time_basis` |
| pool and starts | `topo/method/identify.py`: `with_load`, `load_options`, `place_load` |
| node MIQP with the load among a node's children | `topo/method/search.py`: `node_miqp` (`meters = [[i for i in kid if i < n] ...]`; the pair columns carry every child's flow) |
| leaf moves (meters and the load) | `topo/runs/node_probe2.py`: `move`, `meter_options`, `meter_moves`, `polish` |
| certificate with the load | `topo/runs/node_probe2.py`: `certify` (the one-meter check, meters only); `topo/runs/node_study.py`: `node_label` (the union that differs only by the load is excluded) |
| the load's place and its gap | `topo/runs/node_probe2.py`: `load_place`, `PLACE_MARGIN`; `meter_lines` (the tree's meter groupings) |
| the load's evidence | `topo/method/identify.py`: `evidence`, `place_costs` |
| Algorithm 1 with the load | `alg1.py` (lines 1-17, the load in lines 1-6, 9-13, 15, 16) |
| the day's leaves | `topo/runs/node_study.py`: `model_of(data, load=...)`; `topo/runs/node_probe2.py`: `on_leaves`, `refit` (identify's lines with the load) |
| the forecast's flows | `topo/runs/probe_cert.py`: `leaf_flows` |
| the place question | `topo/runs/probe_cert.py`: `load_places`, `questions`, `target`; `alternatives` (the load's moves across a line) |
| the questions' weights | `topo/runs/probe_cert.py`: `question_weights` (HG-W, w_R = 2 p_R) and `p_wrong` (p_R) |
| a check feeder with a hidden load | `topo/runs/node_study.py`: `LoadFeeder` (12 meters, the load at a lateral's bus) |
| the study's cases with a hidden load | `cases.case(..., hidden=(place, share, kind))`, `run_case.py --hidden cabinet,0.10,homes` (main_cases' E8 twins) |

## 7. Checks

- `check_equivalence.py`: Algorithm 1 as written gives the study's tree on the load feeder, and it reports the load's
  path against the truth (check 6); PROP's rung on the load feeder (start, probing day, DUAL) is the study's own
  (check 7).
- `alg2_smoke.py out.json --load`: a probing day on the load feeder. It keeps a question about the load's place
  (named `load ...`) while the place is open, and reports where the load ends up. On this feeder the place is decided
  before the day (gap 12.5), so no place question is kept; the day ends with the path right (gap 25.8).
- E8 at scale, arm S (`experiments/node_miqp/hidden_S81.jsonl`, `diagnostics/hidden_compare.py`): 36 twins of A1, M1 and
  A2p, two evaluations each, one load at a cabinet's bus, a lateral's end or the board, 5% and 10%. Every load is
  modelled. The path is right in 35 of 36. The meters are never worse than in the same evaluation without the load,
  and better with the load at a lateral's end (the load's flow shows that lateral). Cabinet lines found: 48 of 48;
  certified: 12 with the load against 6 without, with no line certified wrong. Of 21 decided places, one is wrong; see
  the copy below.
- A probing day with the place open (A1_0, 10% homes behind the cabinet, place gap 2.9 after 8 days;
  `experiments/node_miqp/hidden_7p1_fix.jsonl`): 7 passive days, 94.2% of the meters with the right path; after the
  day, 100%, the cabinet line certified, 589 CNY. The load's path stays right and its place stays open (gap 3.5): no
  order answers it, as section 5 says.
- `test_meter_moves.py`: the load moves as a meter does, and the trunk survives.
- `experiments/node_miqp/diagnostics/load_place_check.py`: on the 12-meter check feeder, loads of 2%, 5% and 10% at the
  board, in lateral 1 and in lateral 2 behind the shared segment. The path is right in 7 of 9. Both misses are 2% loads,
  and the place certificate leaves both undecided.
- `load_sign_check.py`: unmetered generation of -5% and -10% at the same three places. The path is exactly right in 5
  of 6. In the sixth (-5% in lateral 2), the meter tree lacks lateral 2's line, as it does with no load. The reported
  path is the true path on the tree's lines: the load is placed behind the shared segment.
- `test_unmetered_load.py`: the gate models a load and unmetered generation, the place certificate, and the node flip
  test without the same-meters union.
