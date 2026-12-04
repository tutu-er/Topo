# Case studies of the paper: structure and plan (updated 2026-11-30)

One main case set carries the paper's results. A few supporting tests explain the mechanism and its limits.

## Overview (2026-11-30): the problem, the method, the cases, the experiments

**Problem.** A DSO's LV records are out of date (customers, prosumers and microgrids connected to old networks). From
hourly smart-meter data (P, Q, V at every customer's or microgrid's PCC, and V0, P, Q at the transformer) identify the
network between the meters: which meters sit behind which cable (a line), up to the short cabinet cables near the
transformer. Every meter is a leaf; the inside of a microgrid is its owner's business (section K). One phase
represents the grid; the data come from an AC power flow with meter gain and noise errors.

**Method (consolidated 2026-11-30, night; the user asked me to decide after many adjustments).** One rule runs through
all of it: a structure is reported as decided only when the data favour it over every alternative by m = 4.6.
What stays: Algorithm 1 (node MIQP search, line swap, pruning, single-meter polish) ending with the decided tree; the
certificate; Algorithm 2 with the certificate's questions, the answered rule, kappa (realised against predicted
evidence), the model check, the eq. 15 order, and the end-of-day Algorithm 1 kept only by m. What is out or only a
labelled sensitivity: plug-in devices, the fresh search on a shortfall (fired 3 times, changed nothing), 15-min
readings (unequal data), the future-network batteries, the older day (v1) and its sub-lateral questions.
1. Identification (Algorithm 1): the score H = RSS / (2 sigma^2) + price of the lines (extended BIC); a search over
   trees with the **node MIQP** at wide junctions (it finds cabinet lines no builder finds), a line swap and pruning;
   last, the decided tree (`node_probe2.decided`): a line is kept only when removing it costs at least m, for basic
   and proposed alike (the builders are reported as they are). The search compares thousands of candidate lines, so
   some false ones pay a line's price by chance; on seeds 81-83 the step dropped 13 lines, 12 of them false (section L).
2. Certificate: a line is decided when the node flip test and the one-meter check beat every alternative by m = 4.6.
3. Probing (Algorithm 2, section I): on the certificate's open questions only; every hour it refits every candidate
   tree and orders flexible meters (the microgrids' batteries) to separate them (eq. 15: the 6-customer exact
   shortlist, accepted when its predicted gain is enough, otherwise the certified MIQP for up to 20 s); a model check
   halves the orders after a misfit hour; each question's realised evidence is compared with the predicted, the
   realised share scales the plan, and a 95% shortfall searches the questions again (feedback, 2026-11-30); a question
   is answered only when its gap stays above m to the end of the day with 95% confidence (the answered rule); the day
   ends with its leader unless Algorithm 1's rerun beats it by m. Compared at equal data: 8 passive days against
   7 + 1 and 6 + 2.

**Cases.** Four topologies, one per question the method must answer: one cabinet (A1/M1), two cabinets in series
(A2s2/M2s), two side by side (A2p/M2p), and a control without a cabinet (N0/M0); 16-20 children at the LV board, 52-74
meters, EDP homes' loads (Asturias). The M set (main framing): 60% of the meters are microgrid PCCs with PVGIS PV
(Oviedo 2019) and a 3-6 kW home battery (`mg_today`); its A twins (plain homes) show what microgrids change. Plug-in
devices and the 80%-microgrid future network (`mg`) are labelled sensitivities.

**Baselines.** The nine tree builders (NJ, RNJ, RG, volt_m, ...) and basic (Algorithm 1 without the node MIQP).

**Metrics.** Cabinet cables found and certified; wrong decided lines; false lines in the controls; grouping F1;
meters with the right path; probing cost.

**Experiments** (section D): E1 the main ladder (builders, basic, proposed, proposed + probing); E2 one evaluation
traced; E3 node MIQP exactness and scale; E4 certificate reliability (done); E5 a second layout family (done); E6
robustness; E7 the real EDP feeders; E8 a hidden (unmetered) source.

**Where things stand (2026-11-30, night).** Development on seed 81. A set, certificate-driven day: certified cabinet
cables 2 / 4 / 6 of 10 at 8 + 0 / 7 + 1 / 6 + 2, none wrong (section I). The answered rule and the feedback were added
after it and are being checked on the days that ended open. M set: M1 certified none, none wrong (section K); M2s,
M2p, M0 (seed 81, local) and seeds 82-83 (AWS) are running with the earlier stopping rule, so their probing part
reruns with the frozen day. Confirmation (the user, 2026-11-30): the M layouts on seeds 91-92 are the main
experiment, and the A twins run on seed 91 only (`main_cases.CONFIRM`); Algorithm 2's version, the ladder's rungs and
prediction 2's rung are written down when development freezes, before the run.


## How "the best results" are chosen

Development uses **one seed (81) only**, run again and again until its results are ideal (the user, 2026-11-29). Every
choice is made on it, by the best results there:
- which layouts carry the main experiment;
- the cabinet cable's resistance;
- the load scale;
- the solver limits;
- Algorithm 2's settings.

The choices are then frozen and the predictions written down. The main experiment then runs once on fresh seeds and on
customers from other transformers, and every row is reported. Selection happens before the confirmation, never after
it, so the confirmation can be trusted.

## Motivation: short cables to cabinets (root lines)

> Most homes of an LV network reach the transformer through one or two distribution cabinets, each fed by a short
> cable from the LV board; a few homes are connected directly. A cabinet cable is short, so distance-based tree
> builders miss it. Because it feeds many children, missing it attaches all of them, and every meter below them, to
> the wrong node (directly to the LV board).

**Is this layout real?** In the real EDP networks of the Non-Synthetic European LV Test System outside Stage M
(12 transformers, 111-301 customers each, on 3-6 feeders):
- the largest feeder carries a median 53% of a transformer's customers;
- the two largest carry a median 72%;
- in 6 of 12 transformers the two largest carry 70% or more, and in 10 of 12 at least 57%.

The other feeders are short and serve the rest. Cable distribution cabinets are the points where the 400 V circuits
branch to the house connections ([OpenStreetMap, power cable distribution cabinet][osm]). Radial LV feeders branch
along streets within about 300 m of the substation ([Electrical Installation Guide][eig]; [Wikipedia, low-voltage
network][wiki]). The share of homes per cabinet was not found in a quick search; synthetic LV grid models built with
a German DSO ([Kaiserslautern][kl]) are the place to check it.

Measured so far on earlier cabinets (meters whose whole path to the transformer is right):
- N11 cabinets: basic 72%, proposed 100%.
- Meters behind a root line in the same cabinets: basic 63%, proposed 100%.
- N8: basic 61%, proposed 67%.

## A. The main case set (`ptid/runs/main_cases.py`, `make_main`, figure `figures/main_case_cabinets.png`)

**One fixed topology per layout; the load data change between evaluations.** Each evaluation draws its own customers
and days (the user: "we can even just set a single topology, but change the load data").

| layout | structure | meters | cabinet cables (root lines) |
| --- | --- | ---: | --- |
| A1 | one cabinet with 12 of the 16 children at the LV board level; 4 children directly on the LV board | 52 | 1, carrying 71% of the homes |
| A2s2 | two cabinets in series: the first carries 15 of 20 children, the second (fed from the first) 10 of them; 5 children directly | 68 | 2, carrying 71% and 50% (nested) |
| A2p | two cabinets side by side, 8 and 7 of 20 children; 5 directly | 74 | 2, carrying 42% and 30% (siblings) |
| N0 | control: no cabinet, every child directly on the LV board | about 52 | none |

Dropped on seed 81 (they do not show the node MIQP's advantage):
- A2s (second cabinet 8 of 15): its second cabinet was never certified in any arm (one-meter gap 4.3-4.6, single homes
  next to the cabinet); A2s2 replaces it.
- A1b, A2s3, A2p2 (single homes moved onto the LV board): every cabinet cable certified, but basic is just as perfect,
  so they show nothing about the node MIQP (the user: "If A2S3 can not align with this goal, we can do not show them").

Common to all:

| part | design |
| --- | --- |
| children | 15% single homes; 55% laterals of 3-4 homes; 30% laterals with a 3-home sub-lateral and 1-2 more homes; laterals 0.03-0.05 ohm, services 0.015-0.025 ohm |
| cabinet cables | 2.5 milliohm (about 20 m of 240 mm2 cable), x = 0.4 r; chosen on seed 81 |
| loads | real smart-meter data: each home is one EDP customer (Non-Synthetic European LV Test System, 20 days of hourly readings). Homes only (single-phase, hourly peak at most 6 kW), times 3 for houses, capped at a 14.5 kW fuse; Q at power factor 0.95. Customers come from the 11 transformers outside Stage M: development pool of 996 homes (6 transformers), confirmation pool of 651 (5 others) |
| data | 8 days of hourly readings from an AC power flow at quarter hours, with meter errors (voltage 0.05%, P and Q 0.3% gain and 0.5% noise) |
| truth | known by construction. Root lines count when their true evidence is positive |
| per seed | 4 load draws per layout: 16 evaluations (A1, A2s, A2p, N0). That gives 20 root lines and 4 controls |

## B. Methods

| name | what |
| --- | --- |
| builders | the nine starting trees: NJ, RNJ, RG, volt_m and the others |
| basic | Algorithm 1 without the node MIQP (junctions over 9 children not searched) |
| proposed | Algorithm 1 with the node MIQP at junctions over 9 children: warm start from a quick incumbent, extended-BIC price (gamma 0.5), line swap, 60 s per solve |
| proposed + probing | Algorithm 2 at equal data: 8 + 0 against 7 + 1 and 6 + 2 (probing days replace passive days); QP refit of every candidate topology at every hourly gate; Algorithm 1 again at the end of each day. Budget `12,2000,30000,20000`: at most 12 customers ordered an hour, 2000 CNY an hour, 30000 a day, psi = 20000 CNY / m (the user kept 12, 2026-11-30; every certificate-driven run so far had 12, since the budget's 40 did not reach the orders until `probe_settings` set `probe_order_exact.HOMES`) |

Settings fixed on seed 81 (iterations 2-5):
- proposed prunes after the search: a line goes when removing it raises the score by less than its extended price;
- probing caps each hour's orders at 25% of the feeder's mean hourly load (larger orders made the linear model misfit
  and added false lines at 6 + 2), prunes at the end of each day, and keeps the day's starting tree when it scores
  better;
- the hourly order is chosen by shortlist-exact: exact enumeration over the 6 customers whose best single offer
  carries the most evidence (64 of 64 benchmark hours at the exact optimum, against 18 of 64 for the old ratio greedy).
  The order MIQP (exact over the whole menu, with a certificate) checks how far from the optimum each hour is.
- from 2026-11-30, Algorithm 1 inside probing (the ladder's start and each day's end) uses arm D's settings (warm node
  MIQP, 60 s limits; `main_cases.PROBE_LIMITS`). Iterations 1-5 used node_probe2's older settings (20 s tree solves,
  a 30 s cold node MIQP), which missed cabinet lines at 16-20 children in development.

## C. Metrics

Headline (the user, 2026-11-30): **overall accuracy = meters with the right path to the transformer (%)**, and next to
it the **meters behind cabinets verified by a certificate (%)** (behind a certified cabinet line, path right), the
share a DSO can act on. Tables per rung: `diagnostics/ladder_accuracy.py`.

- grouping F1;
- meters with the right path to the transformer (all, and behind cabinets);
- meters behind cabinets verified by a certificate;
- cabinet cables (root lines) found and certified. Certified means the node flip test plus the one-meter check;
- wrong decided lines;
- false lines in the controls;
- probing cost (CNY), hours and homes ordered.

## D. Experiments

| | role | content | cases | status |
| --- | --- | --- | --- | --- |
| **E1** | **main** | the identification ladder: builders, basic, proposed, proposed + probing. Table 1, accuracy (F1, right path, missed and extra lines, wrong decisions). Table 2, cabinet cables by layout (found, certified, right path behind them). Figure 1, certified cabinet cables and right path against probing days at equal data, with cost | confirmation: the M layouts (M1, M2s, M2p, M0) on 2 fresh seeds (91-92), 2 load draws each, with the confirmation pool (16 evaluations, 20 cabinet cables); the A twins on seed 91 (8 evaluations, 10 cabinet cables) | after development |
| E2 | illustration | one evaluation traced: the builders miss a cabinet cable, basic hangs the cabinet's children on the LV board, proposed finds and certifies it; one probing day settles an open line | from E1 | after E1 |
| E3 | exactness and scale | node MIQP against enumeration at the LV board with the cabinet cable removed (16-20 children), and wider ones for scale: same best union and runner-up; time against width | main design | to run (N1 already: 54 of 54 on node_study junctions) |
| E4 | certificate reliability | certified lines right across evidence levels; wrong without the flip test | N2, 240 junctions | done: 0 wrong against 30 |
| E5 | second layout family | does the gain repeat on other feeders? | N8, 80 feeders; N9 ladder | done: 57 against 47 root lines, p = 0.041 |
| E6 | robustness | meters twice as noisy; 6 passive days; loads scaled by 2 instead of 3 | chosen layouts, 1-2 seeds each | after E1 |
| E7 | realistic feeders | the real EDP feeders as they are (no junction over 9 children): no loss against the builders | real feeders | partly done (RESULTS.md); optional |
| E8 | hidden source | the PCC meter reads more than the meters: one unmetered load (unmetered homes, street lights or a charger) behind a cabinet, at the end of a sub-lateral or on the LV board, 5% or 10% of the metered power. The method models it as one more leaf (gate at 1%) and places it with the tree. Arms: builders; basic and proposed with the source modelled and with the PCC ignored. Section G | A1 and A2p twins, seed 81 first | built; design check on one evaluation done; runs wait for the CPUs |

E1 predictions (registered in `main_cases.py`, `CONFIRM` and `PREDICTIONS`, on 2026-11-30 before the run; layouts
changed to the M set the same night, before any confirmation run). **Replaced on 2026-12-04, before any confirmation
run**, by the predictions now in `main_cases.PREDICTIONS` (MAST accuracy first, x + 1 against (x + 1) + 0; the
confirmation is E7 in `EXPERIMENTS.md` section 6, which also replaces this file's experiment list and section E):
1. Proposed finds more cabinet cables than basic (paired one-sided sign test, p < 0.05) and than every builder's tree.
2. At equal data, 7 + 1 certifies more cabinet cables than 8 + 0 (paired one-sided sign test, p < 0.05). Open: with
   about 20 cabinet cables this needs at least 5 gained and none lost; seed 81 gained 2 at 7 + 1 and 4 at 6 + 2 (A
   set) and none on M1, so the rung (7 + 1, 6 + 2 or both pooled) is fixed when development freezes.
3. No wrong decided line in any arm; no false cabinet line in M0 (or N0).
4. Proposed has the best mean F1 and the most meters with the right path; 7 + 1 at least as many right paths as 8 + 0.
5. Proposed finds at least as many cabinet cables as basic in each of M1, M2s and M2p.

## E. Order in the paper

1. Setup: the main case set (with the structure figure and the real-network check above), methods, metrics.
2. E1: Tables 1-2, Figure 1.
3. E2: how it works on one evaluation.
4. E3: exactness and scale.
5. E4 and E5: reliability and a second layout family.
6. E6: robustness. Limits: the topologies are constructed (with real loads and real cable classes); real EU LV
   junctions are narrow (E7).

## G. E8: the hidden source (`main_cases.py`: `hidden_instances`, `hidden-check`, `run --hidden`, `hidden-summary`)

The method (Algorithm 1, line 0) estimates the unmetered power u = PCC power - the meters' power - the losses. When its
mean is 1% of the metered mean or more, u becomes one more leaf: every candidate line appears with and without it, the
node MIQP chooses among unions with and without it, and the method reports the source's path and the cost of each place.
The registered predecessor showed this on the sealed set (H2-H4: +8.7 F1 points from the PCC, the true place within 4.6
in 96.7%, no false alarms), but never with cabinets or the node MIQP, and the main case set's PCC holds no source.

| part | design |
| --- | --- |
| twins | each evaluation of A1 and A2p without a source, then with one at each place and share: the same customers, days, cables and meter errors; the source has its own 0.02 ohm cable (figure `figures/hidden_source_places.png`) |
| places | behind the first cabinet; at the end of a sub-lateral behind it; on the LV board |
| shares | 5% and 10% of the metered mean power |
| kinds | unmetered homes (EDP customers not metered here, real shape), street lights (18:00-07:00), a 7-22 kW charger (one evening session a day); rotating with the layout and draw |
| arms | builders; B and D with the PCC (the gate decides); B0 and D0 with the PCC ignored |
| metrics | as E1, plus the gate (false alarms on the twins without a source), the source's path right, the true place within 4.6 |
| size | seed 81: 2 layouts x 2 draws x 7 twins = 28 evaluations (4 arms on the 24 with a source); the first run is reduced to 6 twins (section F) |

Design check (`hidden-check`, A1 draw 0 on seed 81, rows `hidden_check_dev.jsonl`, no search):
- gate: -0.23% without a source (not modelled); 4.97-9.95% with one (modelled);
- the true place is the best place of the true meter tree in all 6 twins (gap 0);
- the cabinet cable's true evidence stays high with the source modelled (65.7-92.0).

Not yet: probing with a source (node_probe2 scores meter trees without the source leaf). Unmetered generation (PCC
below the meters) is outside the one-sided gate.

## H. Why probing left cabinet lines open on seed 81, and the changes (2026-11-30)

Iterations 2-5 (seed 81): with the 25% order cap, 7 + 1 certified 0 of 4 A2p cabinet lines. Without the cap
(iteration 2) it certified 2, but only by moving 73-108% of the feeder's mean load in every hour (about 19 of 27
participating homes an hour, 1.1-2.5k CNY a day), which is not a realistic order, and the trees lost right paths
(A1 at 6 + 2: 19-34 of 52). The uncapped design is not a fallback.

What blocked the certificate (true trees, 8 passive days, `meter_moves` across each cabinet line):
- every one-meter bottleneck is a single connection: A1 meter 27 (gap 4.1-6.4), A2s2 meters 47 and 29 next to the
  inner cabinet (0.1-2.8), A2p meters 61 and 28 (1.7-5.0). Every other meter's move costs 8.9 or more. Most of these
  homes are outside the 40% that take orders;
- larger single loads (x3) do not fix it reliably (A1_1: 4.1 -> 3.5; A2s2_0: 3.7-4.0) and make every cabinet easier
  for every method, so the passive ladder has nothing left for probing;
- the order cap is not the limit: on A2p_0 the hardest question got 0.13 score units an hour at a 25%, 50% or 100%
  cap, also with the largest possible order;
- aiming the orders at the certificate's questions alone gave them the same evidence (removed again);
- the planner was blind to the cabinets: every home's Q is P tan(phi) (corr(sum P, sum Q) = 0.99998), so the passive
  fit fixes each line's r + x tan(phi) but puts r and x at a corner (A2p cabinet cables r = 0, x = 8 mOhm; A1's r =
  2.8, x = 0; true units, halved on 2026-12-04: the code's r and x were then twice the impedances). A P-only order through an r = 0 cable was predicted to show nothing, so it was never placed.

Changes (switches of `main_cases full --probe-switches`, development):
- `pf_orders`: an order draws Q at the loads' power factor (an inverter battery or charger set to cos phi 0.95); its
  predicted effect then uses r + x tan(phi), which the passive data identifies;
- `devices` (the user's proposal): each probing day Algorithm 2 places up to 2 temporary 3.7 kW flexible devices
  (500 CNY a day each) at the meters whose place is most open (best one-meter move within m) and that cannot take such
  an order. The choice uses the identified tree only. 3.7 kW is what one 16 A household socket carries (a portable
  battery or a controllable heater plugged in for the day), an ordinary appliance's size; a first check used 7 kW (a
  32 A EV wallbox), which needs an installation;
- `keep_margin`: a probing day replaces its starting tree only when the rerun of Algorithm 1 beats it by m (the reruns
  added undecided unions of 3-5 laterals inside a cabinet: A2p 74 -> 51 right paths);
- `backoff`, feedback on the last hour (the user, 2026-11-30): every hour refits all candidate trees on all data (as
  before) and now also checks how well the leading tree explains the last hour, z = (RSS_h / sigma^2 - n) / sqrt(2 n)
  (on passive hours under the true tree: mean -0.18, sd 0.79). After an order hour with z > 3 the next orders get half
  the cap (down to 1/8); after a well-explained order hour the cap doubles back. Every hour logs z, the open gaps and
  each question's expected evidence from its order, so realized and expected evidence can be compared;
- `moves_first`: the hour's order serves the open meter-place questions (one-meter moves) and the root family first,
  the lateral sub-groupings only when none of those is open. One probing day on A1_1 without it (devices, orders at
  the power factor, back-off; the true tree as the start): 16 open sub-groupings such as "are homes 37 and 38 a
  sub-lateral?" took the orders all day and none settled, and the device at the cabinet's single home was ordered in 1
  hour of 24. A question's value is capped at its distance to m, so far-off questions outbid a nearly settled one. The
  hourly fit z stayed between -1.8 and 1.1 (no back-off).

Expected evidence per day for the single connections' questions (true tree, 25% cap, orders for all open questions
together, 5 sampled hours times 24; the shortfall is 4.6 minus the passive gap):

| question | shortfall | P-only orders | orders at the power factor | and a 3.7 kW device | and a 7 kW device |
| --- | ---: | ---: | ---: | ---: | ---: |
| A1_1 meter 27 | 0.5 | 2.9 | 2.8 | 13.3 | 31.8 |
| A2s2_0 meter 29 / 47 | 2.8 / 4.5 | 5.4 / 2.1 | 4.5 / 0.9 | 4.5 / 3.1 | 11.6 / 3.4 |
| A2s2_1 meter 29 / 47 | 1.8 / 2.5 | 2.2 / 4.8 | 3.2 / 2.9 | 3.4 / 3.5 | 5.7 / 8.5 |
| A2p_0 meter 61 (cab. 31 / 22) | 2.1 / 0.3 | 3.4 / 0.9 | 4.7 / 3.8 | 20.0 / 17.9 | 44.5 / 44.9 |
| A2p_1 meter 61 / 28 | 2.9 / 1.8 | 38 / 4.6 (planned on a wrong split) | 4.1 / 0.7 | 7.5 / 3.8 | 16.8 / 6.2 |

The orders are shared among the open questions at the gap they start from; once one settles, the next hours' orders
go to the others, so a question short in the table (A2s2_0's meter 47) can still settle within the day or on day 2.

## I. Probing, simplified: a probing day asks the certificate's questions (2026-11-30)

The user asked for a clear, effective and simple way to apply probing, not a growing set of heuristics, and asked
what probing mainly solves: the root line, the terminal lines, or which node a group of children connects to.

What is left open after the passive days (seed 81, true trees, 8 passive days, `diagnostics/hard_meters_s81.jsonl`):
- whether a cabinet line exists: the tree without it scores 28-92 worse. Decided passively;
- the terminal lines (laterals, sub-laterals): true evidence 7 or more each (design step 1). Decided passively;
- which bus a lightly loaded child hangs from: every open question is one single home at a cabinet node (A1: 27;
  A2s2: 47, 29; A2p: 61, 28), gaps 0.13-6.35. The next weakest meter is at 8.95.

So probing settles the boundary of the cabinet's union at its node, child by child, for the few children whose own
load varies too little to show which side of the cabinet cable they are on. The two trees of such a question differ
only in whether the child's current passes the cabinet cable (r_L), and there are two ways to make that visible:
- bump the child (a device there): every meter behind the cable moves by about r_L dp_c, read by |L| = 30-45 meters;
- bump the group behind the cable (participating homes, same sign): the child's own meter moves by about
  r_L sum(dp_L), read by one meter.
The hour's evidence grows like r_L^2 (|L| dp_c^2 + sum(dp_L)^2) / sigma^2, so per kW a device at the child is |L| times
as effective. Group orders can still answer it when enough homes behind the cable take part and the planner sees
r + x tan(phi) (section H); the run without devices measures that.

The procedure (`ptid/runs/probe_cert.py`, default of `main_cases full`; the earlier day stays behind `--probe-switches
v1`):
1. Questions, fixed for the day: for every cabinet line L of the day's tree T (a line holding two or more lines), the
   certificate's alternatives that score within m of T: one meter moved into or out of L; T without L; every union
   one child away from L at its node; the node MIQP's best other union there. None: a passive day.
2. Devices, a labelled sensitivity (`--probe-switches devices`; the user agreed, 2026-11-30): a plug-in device at the
   meter of an open one-meter question that the participants cannot answer within the day with 95% confidence (a
   day's evidence is about N(E, 2E), so E - 1.64 sqrt(2E) >= delta is needed; E from the participants' best orders
   for that question alone at 5 sampled hours). It adds up to 2.3 kW (a heater or charger on a socket all day) and
   lowers the draw by at most 0.8 kW (a plug-in inverter's limit); at most 2 a day, 500 CNY each. A first version
   placed 3.7 kW both ways wherever a single home could not take an order: on A1_1 that was 500 CNY for a question
   the participants could have answered, and a 3.7 kW export through a socket is not allowed. Without devices on
   A1_1 the participants' expected 1.4 against a shortfall of 0.37 realised 0.21, hence the 95% rule.
3. Every hour, on all data so far: refit T and every alternative (sigma^2 too); the leader is the best scored; the
   open questions are those within m of it (shortfall delta_R = m - gap_R; since 2026-11-30 late, the answered
   rule's margin in place of m, see the results below). Model check: after an order hour that
   the leader explains badly (z > 3) the next order may move half the power. Order (eq. 15): the offers (each meter
   1/4-4/4 of its room, up or down, at most one) maximising J = psi sum_R [kappa(delta_R, q_R(u)) - kappa(delta_R,
   q_R(0))] - cost(u) within the CNY budget, the homes limit, 25% of the mean load, the transformer and every tree's
   voltage band (`order`): the exact optimum over the 6 customers whose best single offer is worth most; accepted
   when the predicted gain is enough (every open question on track to close by the end of the day, e_R >= delta_R /
   hours left; the user's "stop once the predicted gain is enough"); otherwise the certified per-rival MIQP
   (`probe_order_exact.order_miqp`) started from it, to 1% of its bound or 20 s. With no open question or no positive
   J, no order.
4. End of the day: the leader; Algorithm 1 on all data replaces it only when its tree scores better by m.

What it replaces: the sub-grouping questions and the hourly root-family rescans (not certificate questions; they took
23 of 24 order hours on A1_1); `moves_first`; and the end-of-day choice between the rerun and the day's starting tree
(the day's own answer was not used). Kept from section H: devices, orders at the power factor, the 25% cap, the voltage band, the model check, and keeping a tree
unless beaten by m. Eq. 15 and its budget are unchanged.

The user's exact mixed-integer convex reformulation (`experiments/probe_order/probe_convex_reformulation.md`) is
implemented as `probe_cert.order_oa`: kappa(delta, |z|^2) - |z|^2 / 2 is concave, so V(v) - v' D v / 2 is concave for
any D above sum_R A_R' W A_R (the note's lambda_max I, or the Gershgorin diagonal, which gives meters no question sees
no credit); with one offer per meter v_i^2 = sum_a p_a^2 x_a makes J concave in the binaries, and outer
approximation (a MILP master with tangent planes, each proposed order scored exactly) closes on the optimum. It
equals exact enumeration on random small hours (`test_cert_order_oa_exact`, both D). Is it fast enough? 25 real
hours (seed 81, true trees with their questions and devices, the main budget; `diagnostics/order_oa_bench.py`,
`order_miqp_bench.py`):

| solver | best order in | mean / worst share of the best order found | bound above the best | time |
| --- | ---: | ---: | --- | ---: |
| 6-customer exact shortlist | 18 of 25 | 99.1% / 93.4% | none | 1-3 s |
| outer approximation, Gershgorin D, stop at 1% | 12 | 98.2% / 89.1% | 1% never reached | 30 s |
| the same to a proof | 14 | 99.5% / 96.8% | median 51%, at least 28% | 120 s (limit) |
| outer approximation, lambda_max I | 3 | 94.2% / 83.6% | larger | 120 s (limit) |
| per-rival certified MIQP from the shortlist (9 hours) | ties, +0.1-7% in 3 | | 1.4-26% (A2), 3-6x (A1_1) | 20 s (limit) |

No solver proved an hour optimal. The reformulation's relaxation credits every offer with D p^2 / 2 but cannot see
how strongly kappa discounts one hour's noisy evidence (on A1_1 the device's hour has mean evidence 0.37, equal to the
shortfall, yet E min(delta, Z) = 0.03), and each tangent plane removes the optimism near one order of a menu of 100-200 offers.
So the hour uses the shortlist, accepts it when its predicted gain is enough, and only otherwise spends up to 20 s on
the certified per-rival MIQP (tighter bounds than the reformulation).

Smoke days (true tree as the start, 7 passive days, a first version whose order maximised sum_R min(1, e_R/delta_R)
with Gurobi's non-convex QCQP; it hit its 10 s limit in every hour without a proof):
- A1_1: one question (single home 27), a device there; closed in hour 0, no orders after; 10 CNY of orders;
- A2s2_0: three questions at the inner cabinet; the flip closed by hour 3; homes 29 and 47 (devices) got about
  0.1-0.2 expected evidence an hour each against shortfalls of 3.5-4 and ended open (1.64, 3.12); the model check
  halved one hour (z = 4.17); 694 CNY;
- A2p_1: five questions; the flips closed; homes 28 and 61 (devices) about 0.15-0.25 an hour, ended open (1.71,
  1.58); 868 CNY. The true tree led all day in all three. The A2 single homes need about two days (the 6 + 2 rung).

Reference, the earlier day (iteration 5, rows `main_cab_probe_dev5.jsonl`; 10 cabinet cables on A1, A2s2, A2p):
certified 2 at 8 + 0, 2 at 7 + 1 (480-860 CNY) and 5 at 6 + 2 (980-1660 CNY); found 9, 8 and 10; no wrong decided line,
N0 clean.

Seed-81 ladder with the certificate-driven day (server, 2026-11-30; A1, A2s2, A2p, N0, 2 draws each; rows
`main_cab_probe_cert_nodev.jsonl`, `main_cab_probe_cert_dev.jsonl`; 10 cabinet cables):

| probing day | certified 8+0 / 7+1 / 6+2 | found | wrong decided lines | CNY, all 8 evaluations, 7+1 / 6+2 |
| --- | --- | --- | ---: | --- |
| earlier day (iteration 5) | 2 / 2 / 5 | 9 / 8 / 10 | 0 | 5275 / 10418 |
| certificate-driven, no devices (default) | 2 / **4** / **6** | 9 / 10 / 10 | 0 | **3217 / 4785** |
| certificate-driven, devices (sensitivity) | 2 / 4 / 6 | 9 / 9 / 10 | 0 | 5981 / 10169 |

- Nothing is spent where nothing is open: A1_0 (certified passively) and the N0 controls cost 0 CNY (the earlier day
  spent 480-1150 CNY on each). No found line was lost (the earlier day lost both of A2s2_0's at 7 + 1).
- The devices certified nothing more at about twice the cost, so they stay a sensitivity.
- Still open: A1_1's home 27 ended at gap 4.45 (7 + 1) and 4.43 (6 + 2), just below m = 4.6. Both times the orders
  stopped once its gap passed m (hours 9-21) and the passive hours after pulled it back. A2p: the flips at the
  wide node (gaps 0.4-3.2 at 7 + 1) and homes 28 and 61; A2s2: homes 29 and 47.
- Do the orders deliver the evidence they are predicted to? A first count (0.43 of the prediction) kept only the hours
  after which the question was still open, so it dropped the hours that closed one: biased low. Counting those at
  their lower bound (the gap reached m), the gaps grew by at least 0.62 of the predicted evidence without devices
  (0.65 with): A1_1 >= 1.18, A2s2_0 >= 1.20, A2p_1 >= 0.73, A2s2_1 >= 0.64, A2p_0 >= 0.07. Replaying four days hour by
  hour with the logged orders (`diagnostics/evidence_calibration.py`; A1_1, A2s2_0, A2p_0, A2p_1 at 7 + 1; 328
  ordered question-hours, `diagnostics/evidence_calibration_s81.jsonl`), split by which tree is nearer the true one:

  | question-hours | n | gap change, realised | predicted (eq. 13) | ratio |
  | --- | ---: | ---: | ---: | ---: |
  | leader nearer the truth | 144 | +18.9 | 13.9 | 1.36 |
  | neither nearer (mostly A2p_0's wide node) | 158 | +4.1 | 14.2 | 0.29 |
  | rival nearer the truth | 26 | -1.3 | 4.0 | - |

  So eq. 13 is right, or conservative, when the leader is right, and evidence that fails to come is itself the sign
  of a wrong leader (the certificate cannot be reached by orders alone). The rival's refit (its parameters
  re-estimated on the hour, the covariance at the ordered flows, all parameters) predicts within 15% of eq. 13 (27.3
  against 32.1 overall; 0.76 and 0.76 on A1_1), so it is not used. Each hour adds about 31 to both trees' half-RSS (1.2 per reading, as a
  correct model should); the gap moves by their small difference, with sd about sqrt(2e), larger than e itself when
  e is 0.1 an hour; re-estimating sigma^2 moves it by 0.01 at most (`decomp` of A1_1, hours 0-8). So the shortfall
  is A2p_0's (the wide node, below).
- Why A1_1 ended open: home 27's gap reached 4.80 at hour 6 and the orders stopped; one passive hour took 0.54 off
  (a 2-sigma draw at e = 0.03) and it ended the day at 4.45. A question answered at m in mid-day is a coin flip at
  the end of the day, hence the answered rule (probe_cert step 0): answered only when the passive rest of the day
  keeps the gap above m with 95% confidence, gap >= m + max(0, 1.64 sqrt(2E) - E), at most m + 1.34; the same
  95% rule as the devices' `day_enough`.
- The answered rule, rerun from the logged 7 + 1 start trees (`diagnostics/answered_rule_check.py`, rows
  `diagnostics/answered_rule_check_s81.jsonl`): A1_1 certified (gap 4.71, 375 CNY, orders in 17 hours; logged 4.43
  open, 151 CNY); A2s2_0 the same (1 of 2 lines; 676 against 646 CNY); A2p_1 one fewer (0 of 2; 796 against 848
  CNY). A2p_1's home 61 was open all 24 hours in both days: its gap wandered between 1.7 and 3.9 under orders worth
  0.1-0.25 an hour (noise sd about 0.55 an hour), and the logged day certified it only through a +1.53 jump in its
  last hour (0.15 predicted, a 2.6-sigma draw). Net: the same 2 lines certified at 12% more cost. The rule removes
  the stop-then-drift failure; what is left is the signal limit (section J).
- The feedback (probe_cert step 3b) on the same start trees (`diagnostics/answered_rule_check.py` at 7424703, rows
  `diagnostics/feedback_check_s81.jsonl`):

  | day | logged (old day) | answered rule | answered rule + feedback | fresh searches |
  | --- | --- | --- | --- | ---: |
  | A1_1 | 0 of 1, 151 CNY | 1 of 1, 375 | 1 of 1 (4.79), 332 | 0 |
  | A2s2_0 | 1 of 2, 646 | 1 of 2, 676 | 1 of 2, 634 | 1 (hour 7) |
  | A2p_1 | 1 of 2, 848 | 0 of 2, 796 | 0 of 2 (2.67, 3.46), 760 | 0 |
  | A2p_0 | 0 of 2, 838 | - | 0 of 2 (1.95, 4.56), 851 | 0 |
  | M1_0 | 0 of 1, 385 | - | 0 of 1 (0.81), 370 | 1 (hour 7) |

  The same certificates as the answered rule alone, 5-11% cheaper where both ran. kappa settled at 0.4-0.7 on A2p
  (all day) and fell to the floor 0.25 by hour 2-5 on M1_0 and A2s2_0, whose fresh search at hour 7 changed nothing:
  it polishes single meters, and M1_0's leader lacks a whole lateral. The realised share agrees with the replays and
  the truth-led checks: about half of eq. 13 on these questions. With Algorithm 1 in the fresh search (the end of the
  day's step, kept only by m; rows `diagnostics/research_check_s81.jsonl`) it fired at hour 7 on both days and kept
  the leader both times: A2s2_0 1 of 2 (12.33, 2.41), M1_0 open (0.82). The fresh search is therefore off
  (`probe_cert.REFRESH`); kappa stays.
- A2p_0: at the wide cabinet node the true union and the union one child away were nearly tied (gaps 0.1-1.5, the
  leader switched at hour 4), the orders were held to 13.5 kW an hour by the 25% cap (5 homes at 1.5-3 kW), and each
  hour's predicted evidence was 0.1-0.2 per question against shortfalls of 3-4.5: a day could not close them even as
  predicted, and the realised evidence was near zero.

## J. What limits probing, and the hypotheses that would change it (2026-11-30)

An open question is whether a single home c sits behind a cabinet cable L. One hour with a power change dp at c gives
about e = |L| (r_eff dp / sigma_v)^2 / 2 per reading of every meter, r_eff = r + x tan(phi) of the cable (A1: 2.5
mOhm, 0.0035 pu), |L| the meters behind it (36), sigma_v the voltage reading error (0.05%). At 3.7 kW that is 0.30
an hour (the smoke day measured 0.37), at 2.3 kW 0.12 (about 3 a day). Ordering the participants behind the cable
instead is read by c's own meter only: about (r_eff sum dp / sigma_v)^2 / 2, about 1 a day at the 25% cap. A day's
evidence E varies like N(E, 2E), so a shortfall delta closes with 95% confidence only when E - 1.64 sqrt(2E) >=
delta: about 10.5 a day for delta = 3. The signal is 3 to 10 times short, whatever the order rule.

What could change it within energy probing (orders of power, meter readings), as stated hypotheses:

| lever | hypothesis | realistic? | gain in e |
| --- | --- | --- | --- |
| readings | 15-min voltage readings on the campaign day, for the passive arm too (96-point daily curves, DLMS load profiles) | yes, standard in many AMI systems | x4 |
| readings | a burst test with 1-min readings, the order switched on and off within the hour (minute data used for transformer-area identification) | where meters support it | up to x30 |
| flexibility at c | utility-switched water heaters (ripple control, meter relays), 2-3 kW, no crew visit | yes in several grids | like a device |
| decision | prior odds from connection records (90% right: m - ln 9 = 2.4) | records exist; a prior changes the certificate | threshold -2.2 |
| scope | a cabinet line certified up to its single homes, which are reported open | a reporting choice | many lines passive |
| duration | two probing days (6 + 2) | yes | x2 |

Fixed by the case or the physics: the cable's r (short cables are the paper's point), the meter class, |L|.

15-min readings are held (the user, 2026-11-30): on the probing day alone they would give 7 + 1 more readings than
8 + 0 (7 x 24 + 96 against 8 x 24), breaking the equal-data comparison, so a gain could come from the extra readings
rather than the orders. A fair version gives the passive arm's last day 15-min readings too. Also, the x4 assumes each
15-min reading has the hourly reading's error; a meter whose hourly value averages its samples has a smaller hourly
error, and calibration errors do not average out, so the gain would be partly the noise model's.

## K. The M case set: microgrid PCCs as the nodes (2026-11-30)

The user's framing: many nodes of today's distribution networks are microgrids, often connected to old networks whose
records were not updated. The inside of a microgrid is its owner's business; the DSO's question is its own network
between the microgrids' PCCs. So every meter is a PCC (IEEE 1547: the point between the area EPS and the local
EPS), with a complicated net load and flexibility of its own. (A utility community microgrid, such as Borrego Springs
or Bronzeville, is a subtree of the DSO's network; the lines found give the customers inside its island boundary, but
its PCC switch is a known, metered asset, so that is an application, not the case premise.)

Cases (`main_cases.MAIN`: M1, M2s, M2p, M0; `Case.der`, `Case.mg_net`, `DERS`): each the twin of A1, A2s2, A2p or N0
(the same network, customers, days and meter noise; `Case.twin`). 80% of the nodes are microgrids (`mg`; the M layouts
now use `mg_today`, below): rooftop PV 2-4 kWp
(PVGIS hourly output of Oviedo, 2019, near the EDP networks, in local time, for east, south or west roofs at 30 deg;
a 9-day window starting between 1 March and 31 October per case; 5% per-node noise; data_external/pvgis_oviedo_2019)
and a 5-10 kW / 2-hour battery under the microgrid's controller (60% on self-consumption, 40% on a time-of-use
schedule: charge 02:00-06:00, cover the own import 18:00-22:00). The rest are plain homes. DERs at unity power factor;
Q stays the loads'. Probing: each microgrid can run its battery at full power for an hour's order; plain homes take
none (`node_probe.participants`). The order cap is 25% of the feeder's mean absolute net power (`probe_cert.order_cap`;
with PV the net power can cancel out), unchanged for the A cases.

Design check, seed 81, true trees, 8 passive days (`diagnostics/mg_design_check.py`): net power -105 to +138 kW on
the 200 kVA transformer, voltages 0.997-1.037 pu. Open one-meter questions and one probing day's expected evidence:

| setting | microgrids | open questions (gap) | a day of orders against the shortfall |
| --- | --- | --- | --- |
| 3-5 kW batteries, half their power offered (`mg_design_s81_halfroom.jsonl`) | 70% | M2s_0: 47 (0.73), 29 (1.20); M2s_1: 47 (1.26), 29 (2.19); M2p_0: 61 (3.93) | 1.6-2.5 against 2.4-3.9; M2p_0 11.2 against 0.67 |
| the same, full power (`mg_design_s81_bat35.jsonl`) | 70% | the same | 0.7-2.8 against 2.4-3.9; M2p_0 23 against 0.67 |
| 5-10 kW batteries, full power (the case set, `mg_design_s81.jsonl`) | 80% | M2s_0: 47 (0.07), 29 (0.44); M2s_1: 47 (0.67), 29 (1.69) | 2.6-4.1 against 2.9-4.5 |

In the case set the builders hold none of the 10 cabinet lines, and the lines' own evidence is 45-101. Large batteries
make each node's net load distinctive, so M1's and M2p's single nodes are decided passively (6.7-16.5); the open
questions are at M2s's inner cabinet (a node on the outer cabinet's bus or behind the inner one), where a node's
own 8-10 kW gives only about 0.1-0.2 a day per kW: these need about two probing days. The ladder starts from 7 and
6 passive days, where more questions are open.

With the PVGIS series, at 7 passive days (where 7 + 1 starts; `mg_design_pvgis_s81_d7.jsonl`), seed 81:

| batteries | open one-meter questions | answered by a day of orders on average | with 95% confidence | builders holding a cabinet line |
| --- | ---: | ---: | ---: | ---: |
| A cases (plain homes, no devices; section H) | 8 | about 0 | 0 | 0-1 |
| `mg`: 40% on the time-of-use schedule (the M layouts) | 8 | 4 | 2 | 0 |
| `mg_tou`: 80% on it | 5 | 4 | 1 | 0 |

Open: M1 home 27 (both draws; in draw 1 the wrong tree scores 0.83 better), M2s's inner cabinet (nodes 47 and 29),
M2p_1 node 61 and a lateral's meter 49. The real weather makes the PCCs' net power milder (feeder -35 to +138 kW).

A microgrid on self-consumption holds its PCC near zero for hours, so the fit cannot fix its own service cable (it
sits at the 2 pu bound) and an order at it was predicted to move its voltage a hundred times too much (a day's
estimate of 6,800). Predictions of an order's effect now use at most 0.05 pu per line (`probe.RB_MAX`, 0.04 ohm, above
every cable of the cases); the fit and the score are unchanged. (Correction, 2026-12-04: the code's r and x were then
twice the impedances, so the bound was 0.8 ohm and RB_MAX 0.025 pu, 0.02 ohm: below the laterals' 0.03-0.05 ohm and
the longer services. See section 11 of `diagnostics/false_leader_check.md`.) In operation this is the useful case: such a node is
nearly invisible in passive data and an order at its battery shows where it is.

Is it still a realistic LV grid? (the user, 2026-11-30; one phase represents the grid, as in every case here.) The
network is 0.4 kV with a 200 kVA transformer and LV cables, the power flow AC, voltages 0.996-1.030 pu. But `mg`
(80% microgrids, 5-10 kW batteries) puts 1.6-2.4 times the transformer's rating in batteries (316-473 kW, 124-187 kWp
of PV): a future network, not today's. The M layouts therefore use `mg_today`: 60% microgrids, PV 2-4 kWp, 3-6 kW /
2-hour batteries (130-211 kW in all, 0.65-1.06 times the transformer; PV 85-138 kWp, 43-69%), the battery never making
its PCC import more than the house's main fuse (14.5 kW, as the A cases' homes); feeder -34 to +92 kW, voltages
0.996-1.028 pu. `mg` stays as a labelled future-network variant. At 7 passive days, seed 81
(`mg_design_today_s81_d7.jsonl`):

| setting | open questions | answered by a day of orders on average | with 95% confidence | builders holding a cabinet line |
| --- | ---: | ---: | ---: | ---: |
| A cases (plain homes) | 8 | about 0 | 0 | 0-1 of 10 |
| `mg` (future) | 8 | 4 | 2 | 0 of 10 |
| `mg_today` (the M layouts) | 8 | 5 | 0 | 1 of 10 |

In M1_1 home 27 is a plain home and the wrong tree scores 1.77 better passively; without flexibility of its own a day
gives it 1.1 against 6.4, so the certificate must leave that line open.

Seed-81 ladder, M1 (local run with the earlier stopping rule, `mg_dev_probe.jsonl`): no cabinet line certified at
8 + 0, 7 + 1 (319-385 CNY) or 6 + 2 (638-741 CNY), none wrong. M1_1's probing days moved home 27 into the true line
from a wrong start tree (found at 7 + 1 and at 6 + 2, not at 8 + 0). Home 27 stayed open: under orders worth 0.14-0.17
an hour (noise sd about 0.55 an hour) its gap wandered and ended 0.6-1.1 on M1_0, while the A1 twin decides it
passively (gap 6-7.5). Does its evidence build as predicted when the leader is the true tree? Over passive days 5-9
(`diagnostics/mg_drift_check.py`, rows `diagnostics/mg_drift_s81.jsonl`) the true tree's lead over the tree with home
27 moved grew by 1.02 against 2.13 predicted on M1_0 and by 0.77 against 3.35 on A1_0: short on both, within noise
(z = -0.5 and -1.0), so no misfit peculiar to the microgrids. The microgrids take the passive evidence away (their
batteries flatten the cable's flow) and shrink the order cap (25% of the mean absolute net power: 6 kW an hour on M1
against 9 kW on A1). The metered order is exactly the simulated one (`Simulator.hours` adds it behind the meter), and
no unmetered load is modelled on any A or M feeder (load shares within +-0.2%).

Does flexibility at the open node itself settle it? On M1_0 home 27 is a microgrid with a 3.9 kW battery, and the
second 6 + 2 day ordered it in all 24 hours (the order rule chose it), yet the gap fell from 0.91 to 0.59 under a
leader that lacks one lateral. With the true tree, 7 passive days, then home 27's battery alone at +-3.94 kW
alternating for a day (`diagnostics/own_order_check.py`, rows `diagnostics/own_order_s81.jsonl`): M1_0's gap went
1.98 -> 3.95 (predicted +3.65; the same hours passive gave +0.36), and A1_0's 7.48 -> 8.74 with the same order as a
device (predicted +4.06; passive -1.13). So the node's own battery does carry the question, about 5 times a passive
day, but one day at 3.9 kW still ends below m. Across the four truth-led checks (passive and ordered, A1_0 and M1_0)
the gaps grew by 5.0 against 13.2 predicted (z = -1.6): not conclusive, but if eq. 13 is twice too optimistic for a
true leader, the order rule's "enough" test and the answered rule's E are too.

Latent nodes (the unmetered buses: LV board, cabinets, lateral junctions), the model's assumptions: radial (lines
nested or disjoint); no load or generation at a junction (one unmetered source modelled, E8); at least two children
per junction (a chain of cables reads as one); meters at the leaves plus the transformer's (V0, P, Q); one PCC per
microgrid; the topology fixed over the days (islanding hours would be dropped); linearised drops against AC data.
All hold for radial LV networks of this kind.

### Locally balanced microgrids (2026-11-30, night)

The user: "MGs may tend to exchange less energy through PCC, using local balance; we can call them to DR or produce
more", and copy what makes probing pay in A. In A: (1) the passive days leave real structure undecided (plain homes
vary little), (2) a probing day carries far more evidence on it than a passive day, (3) orders are sized by the
customers' demand. The M set as built broke (1) (PV and batteries make every PCC distinctive) and (3) (PV cancelled the
net power the cap was taken from). `DERS["mg_balanced"]`: 60% microgrids, PV 2-4 kWp, 3-6 kW batteries of 4 hours, all
on self-consumption with zero export (PV curtailed when the battery cannot take it; Spain's self-consumption without
surplus requires an anti-export device), the same 3-6 kW offered to the DSO's calls; orders sized by the customers'
demand (`probe_cert.order_cap`, an M case gets its A twin's cap). Design check, seed 81, true tree, 8 passive days
(`diagnostics/balance_design_check.py`, rows `diagnostics/balance_design_s81.jsonl`):

| setting | right paths passive data can support (decided true tree) | true lines passive data cannot decide (meters) | decided by one probing day | median evidence, probing day / passive day | mean PCC exchange per meter |
| --- | ---: | ---: | ---: | ---: | ---: |
| A twins (plain homes) | 99.4% | 1 (3) | 1 | 21 / 0.26 | 0.71 kW |
| `mg_today` | 99.4% | 1 (3) | 1 | 36 / 0.47 | 0.62 kW |
| `mg_balanced` | 96.8% | 5 (16) | 5 of 5 | 130 / 0.23 | 0.48 kW |

All five are laterals of 3-4 homes with a battery inside; for three the passive evidence points the wrong way (-4.2,
-4.9, -7.0). A probing day decides each (49-537 against needs of 2-12), so they are recovered only if the day asks
about laterals (`probe_cert.LATERAL_QUESTIONS`, `additions`: unions of 2-4 single-meter children of a node with a
flexible meter among them).

## L. Accuracy per rung, and the undecided lines (2026-11-30, night)

The user asked whether probing improves accuracy or only certifies, and to lead results with this table
(`diagnostics/ladder_accuracy.py`; rows with the earlier stopping rule):

| A set, seed 81 (8 evaluations, 498 meters) | F1 | meters with the right path | behind cabinets | extra lines |
| --- | ---: | ---: | ---: | ---: |
| 8+0 (identification tree, polished) | 0.972 | 92.4% | 89.1% | 10 |
| 7 passive days, before probing | 0.978 | 95.2% | 93.5% | 8 |
| 7+1 | 0.989 | 97.0% | 96.0% | 4 |
| 6 passive days, before probing | 0.962 | 79.5% | 65.9% | 13 |
| 6+2 | 0.994 | 99.2% | 100% | 2 |

| M set, seeds 81-83 so far (12 evaluations, 668 meters) | F1 | meters with the right path | behind cabinets | extra lines |
| --- | ---: | ---: | ---: | ---: |
| 8+0 (identification tree, polished) | 0.994 | 91.8% | 84.0% | 2 |
| 7 passive days, before probing | 0.985 | 89.8% | 78.6% | 5 |
| 7+1 | 0.994 | 90.9% | 84.0% | 2 |
| 6 passive days, before probing | 0.979 | 73.5% | 48.4% | 4 |
| 6+2 | 0.996 | 91.8% | 84.0% | 1 |

The 8+0 row skips the pruning the ladder's Algorithm 1 run does at each day's end, so it is not yet the fair passive
row (`diagnostics/passive_refit_check.py`, running). The M set's error is nearly all one evaluation: M2s_0 (seed 81)
keeps a line of 52 meters above the outer cabinet (its 48 meters and the direct lateral 39-42), so those 52 meters
have a wrong path at every rung. On the true tree that line pays 0.64 more than a line's price (2.78) on M2s_0, a
reactance-only line (x = 0.0023 pu, r = 0; true units, the code then gave 0.0046), -0.63 on its A twin, and no other direct child pays
(`diagnostics/extra_line_check.py`): a noise-level spurious line, which the certificate leaves open (its "none" gap
0.6-2.5) and which orders barely excite.

The decided tree (offline, `diagnostics/prune_margin_check.py`, rows `diagnostics/prune_margin_s81_83.jsonl`): drop
from the 8+0 tree, one at a time, the line whose removal raises H least while that rise is below m (a line kept only
when its existence is decided, as the certificate decides):

| 8+0 tree | F1 | meters with the right path | behind cabinets | extra lines | true lines lost |
| --- | ---: | ---: | ---: | ---: | ---: |
| A set, as identified | 0.972 | 92.4% | 89.1% | 10 | - |
| A set, decided tree | 0.996 | 99.4% | 98.9% | 0 | 1 (A1_0's 3-meter sub-lateral, rise 0.75) |
| M set, as identified | 0.994 | 91.8% | 84.0% | 2 | - |
| M set, decided tree | 0.998 | 99.6% | 99.1% | 0 | 0 |

13 lines dropped, 12 of them false (rises 0.07-1.36). Adopted as Algorithm 1's last step for basic and proposed and
inside probing (`main_cases.DECIDED`, `node_probe2.decided`; I decided it when the user asked me to, 2026-11-30).

**Builders, basic and proposed on the same accuracy measures** (8 passive days, identification rows; proposed is the
identification arm's tree before the polish and the decided step; the user asked whether the builders are too strong):

| method | A seed 81: right path | behind cabinets | cabinet lines found | M seeds 81-83: right path | behind cabinets | cabinet lines found |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| nine builders (NJ, RNJ, RG, volt_m, ...) | 0-1.8% | 0% | 0-1 of 10 | 0-2.8% | 0% | 0-1 of 10 |
| basic | 57.4% | 31.9% | 5 of 10 | 77.1% | 58.2% | 8 of 10 |
| proposed | 84.9% | 77.2% | 9 of 10 | 91.8% | 84.0% | 10 of 10 |

(F1: builders 0.18-0.50, basic 0.93 / 0.98, proposed 0.96 / 0.99.) The builders are not too strong: they return fully
binary trees (every meter under many invented junctions) and miss the short cabinet cables, so almost no meter's
whole path is right. Basic is Algorithm 1 started from their trees without the node MIQP; it loses the meters of every
cabinet line it misses. With the polish and the decided step proposed reaches 99.4% / 99.6% (above).

**If 8 + 0 is almost right, why probe?** (the user, 2026-11-30.) Because "almost right" is known only in simulation.
A DSO has no true network to compare with; the part of the tree it can act on is the part a certificate vouches for.
Overall accuracy is the share of meters with the right path to the transformer; the second number is the share of
meters behind cabinets whose place is verified by a certificate (behind a certified cabinet line, path right). Rows
with the earlier stopping rule and without the decided step (they change in the next dev ladder):

| rung | A: right path | A: verified by a certificate | M: right path | M: verified by a certificate |
| --- | ---: | ---: | ---: | ---: |
| 8+0 | 92.4% (99.4% with the decided tree) | 42.0% | 91.8% (99.6%) | 26.7% |
| 7 passive days | 95.2% | 47.5% | 89.8% | 33.0% |
| 6+1 (7 days) | 98.4% | 55.4% | 84.7% | 38.4% |
| 7+1 | 97.0% | 59.4% | 90.9% | 50.0% |
| 6+2 | 99.2% | 56.2% | 91.8% | 50.0% |

At the same 8 days, one probing day raises the verified share from 42% to 59% (A) and from 27% to 50% (M): the
accuracy is the same, but the DSO knows twice as much of it. Where passive data are short, a probing day is worth more
than a passive day: on A, 6 + 1 is 98.4% right against 95.2% for 7 passive days (on M it was not, 84.7% against
89.8%, from M2s_0's spurious line). And what stays open after 8 passive days is what passive days cannot settle: home
27's question gains about 0.15 a day passively and about 2 a day with its own battery ordered.

What it leaves for probing. Passive data with the decided tree are already about 99% right on these cases, so probing's
main contribution is certainty at equal data: which cabinet lines, and which meters behind them, are decided (A seed
81: 3 -> 4 -> 6 of 10 cabinet lines; M so far 2 -> 4 -> 5 of 10), with nothing decided wrongly. Its accuracy
contribution shows where passive data are short: 6 passive days gave 79.5% right paths on A and two probing days took
them to 99.2%. Both are measured in the next dev ladder with the same procedure on every rung (the fair 8 + 0 is now
part of each ladder row, `passive`), and the table gains the rung 6 + 1 against 7 passive days (7 days each).

## F. Work left, in order (reduced plan, the user, 2026-11-30)

Time per evaluation (median, one worker, measured with 4-8 runs on the 8-core machine): identification (basic,
proposed, certificate) A1 and N0 70 min, A2s2 114 min, A2p 133 min; the probing ladder with 7 + 1 and 6 + 2 A1 160
min, N0 155, A2s2 231, A2p about 320. The full plan needed about 5 days of the machine; the reduced one about 12 h. The
runs start when the user frees the CPUs (at most 8 workers).

Updated 2026-11-30, night (the M set is the main case set; the A twins on one seed):

1. Done: seed 81, A set, certificate-driven day (AWS, rows `main_cab_probe_cert_nodev/dev.jsonl`); the answered rule;
   the evidence calibration, drift and own-order checks (section I, K).
2. Running: the feedback (probe_cert step 3b) rerun on the seed-81 days that ended open (A2p_0, A2p_1, A2s2_0, M1_0;
   A1_1 done: certified, 332 CNY). Freeze Algorithm 2 (answered rule + feedback) if they hold.
3. Running: the M set's identification rows and old-rule ladders, seed 81 (local, `mg_dev_base/probe.jsonl`) and
   seeds 82-83 (AWS, `~/runs/mg_dev_*.jsonl`).
4. Rerun the M probing with the frozen day on those identification rows (`full` with the same `--out` and a new
   `--probe-out`); the M1 answered-rule rerun (`mg_dev_probe_ans.jsonl`) is its first part.
5. Freeze and register before the run: Algorithm 2's commit, the ladder's rungs (`CONFIRM['splits']`) and prediction
   2's rung.
6. E1 confirmation: the M layouts on seeds 91-92, the confirmation pool (16 evaluations, 20 cabinet cables), and the
   A twins on seed 91 (8 evaluations, 10 cabinet cables). On AWS with 16 workers; every row is reported.
7. If they hold: E8 reduced (A1 or M1, 10%, 3 places, 2 draws), the order benchmark, seeds 93-94; then E3, E6, E2's
   traces, the section, N10's d18 feeders and the literature check.

Commands (from `topology_study`, with `conda run -n Topo310`):

```
python -B -m ptid.runs.main_cases run --hidden --layouts A1 --hidden-shares 0.1 --hidden-arms B,D,D0 --no-controls --seeds 81 --per-seed 2 --pool dev --limits mid --workers 6 --out experiments/node_miqp/hidden_dev.jsonl
python -B -m ptid.runs.main_cases hidden-summary --out experiments/node_miqp/hidden_dev.jsonl

python -B -m ptid.runs.probe_order_bench experiments/probe_order/miqp_bend_bound.json

python -B -m ptid.runs.main_cases full --layouts M1,M2s,M2p,M0 --per-seed 2 --pool test --seeds 91,92 --limits mid --splits 1 --budget 12,2000,30000,20000 --workers 16 --out experiments/node_miqp/main_confirm.jsonl --probe-out experiments/node_miqp/main_confirm_probe.jsonl
python -B -m ptid.runs.main_cases full --layouts A1,A2s2,A2p,N0 --per-seed 2 --pool test --seeds 91 --limits mid --splits 1 --budget 12,2000,30000,20000 --workers 16 --out experiments/node_miqp/main_confirm_twins.jsonl --probe-out experiments/node_miqp/main_confirm_twins_probe.jsonl
python -B -m ptid.runs.main_cases ladder --out experiments/node_miqp/main_confirm.jsonl --probe-out experiments/node_miqp/main_confirm_probe.jsonl
```

[osm]: https://wiki.openstreetmap.org/wiki/Template:De:Description:Power:Cable_Distribution_Cabinet
[eig]: https://www.electrical-installation.org/enwiki/Low-voltage_distribution_networks
[wiki]: https://en.wikipedia.org/wiki/Low-voltage_network
[kl]: https://kluedo.ub.uni-kl.de/files/6755/_Synthetic+LV-Grid+Models+for+Scientific+Investigations.pdf
