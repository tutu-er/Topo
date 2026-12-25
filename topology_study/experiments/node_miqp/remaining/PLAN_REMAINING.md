# Plan: the remaining development experiments and the job queue

Written 2026-12-23 (UTC), before any of these runs. **Status: authorised by the user on 2026-12-23** ("You may proceed with the
development experiments listed above without requesting separate approval for every batch, within the existing authorised
server configuration and budget"). Development evidence only: seeds 81-86 and the seven real feeders already in use. PROP, its
formulation, parameters and code (fbe496d) stay as they are. No freeze, no tag, no seeds 93-94, no reserved feeder.

## 1. Schedule

Job-hours come from measured runs of the same kind (section 5). One server hour is about 3.44 USD.

| Order | Experiment | Groups | Runs | Job-h | Waits for | On the server |
|---|---|---|---|---|---|---|
| P0 | Real feeders, passive days (running) | `~/runs/RF` | 98 | 100-150 | - | since 13:37 UTC |
| P1.1 | Real feeders, one probing day | EDP1, EDP2 | 70 | **240** (first estimate 170; see section 3) | P0's results and a budget check | 12-15 h after its start |
| P1.2 | Four other layouts, one probing day | LAY81, LAY8286 | 288 | 153 | - | 6 h |
| P2.1 | Every method on every rule's data | TRA81, TRA8286 | 960 | 76 | - | 6 h |
| P2.2 | Value of evidence x 1/4 and x 4 | PSI81, PSI8286 | 96 | 126 | - | 9 h |
| P3.1 | More days under more noise | NOI81, NOI8286 | 216 | 122 | - | 14 h |
| P4.1 | Vote pool and swaps removed | ABL81, ABL8286 | 384 | 183 | - | 15 h |
| P4.2 | One unmetered load | UNM81 | 48 | 15 | - | 15 h |
| | **Sum of the new runs** | | 2062 | **about 850** | | **15 to 18 h, 52 to 62 USD** |

The last column is the time after the start at which the experiment is complete, with 52-56 jobs at once (`jobqueue.py --simulate`).
The two longest chains are the real feeders (start, day, day end: up to 10 h) and noise with 18 days (3.5 h a run).

**Against the earlier list** (`paper/MISSING_EXPERIMENTS.md`, rows 4b to 8: 430 job-h, with rows 3b and 4 not estimated): the
other layouts rise from 90 to 153, because SB is run beside PROP and 6 + 0 and the day without orders are included; the
ablations rise from 125 to 183 (more lines in the pool make a harder first problem). New are the noise runs (122) and the
real feeders' probing day (100-250). Only the last can still move the total much, so it gets its own check in section 3.

**Rules of the queue** (`jobqueue.py`). One job is one case in one process. Seed 81 runs first and is the small test: seeds
82-86 of an experiment start only when its seed-81 group has passed its checks. A lower experiment fills the cores a higher
one cannot use. At most 58 of 64 cores are busy, and at least 12 GB of memory stay free. A killed or out-of-memory job is
repeated up to twice and continues after its last finished step. A job with wrong data or settings stops its experiment, never
the others. Below 5 GB of free memory the newest job of the queue (never another program's) is stopped and queued again.
When nothing is left the queue ends, and the server's own watcher stops the instance.

## 2. Common to all

- **Code**: the clean checkout at fbe496d, Gurobi 13.0.0, one thread a job. Tools beside it: this folder, by md5.
- **World**: battery version 2 and power cap version 2 on every probing day; D3 day settings; day end with both starts.
- **First measure**: MAST accuracy (meters placed right). Then right paths, meters behind cabinet lines, F1, cabinet lines found,
  false lines, exact trees; certificates (right and wrong, every false cabinet line checked); CNY and kWh; solver status.
- **Pairs**: better, worse and equal cases, and the mean difference with a 95% bootstrap interval over cases (over feeders for
  the real feeders). "Above 0" means the whole interval is above 0. All p-values are descriptive: these are development cases.
- **Solver**: every table counts proved and stopped MIQPs and the stopped ones whose gap exceeds m = 4.6. A difference that rests on
  stopped solves is named. Where PROP's normal limits could run for days (noise, ablations, unmetered loads, real feeders) the
  registered run budget of the robustness test applies: 3600 s for a node MIQP until a run is 2 h old, 240 s until 3 h, then 60 s.
- **Checks of every job**: commit, penalty, eta, hours, world and cap versions, participants, start tree and budget (P1.3's checks);
  every probing day is replayed hour by hour with P1.3's checker (`noise_gate.py`, unchanged): gains, noise draws, demand, source
  voltage, PV and battery states must equal those of the other days of the same case, also those of PROP's stored day.
  Of every group: digests of all outputs. A failed check stops the experiment.

## 3. The experiments

### P1.1 Real feeders, one probing day (EDP1: F100, draw 0; EDP2: the other 13 cases)
- **Question**: does one day with orders tell more than one more passive day on real feeders?
- **Runs**: 14 cases (seven feeders, two draws, seed 81), the first 6 days of the passive test's data. PROP and SB at 6 + 0; PROP's
  start at 5 + 0; from it a day without orders (NOORD) and a day with PROP's orders. FIEEE is left out.
- **Reading**: probing helps if PROP at 5 + 1 beats NOORD with the interval over the seven feeders above 0, and more feeders are
  better than worse. For every true line missing at 5 + 0: was it in the question set, did it get an order, did its evidence turn
  positive, is it in the final tree?
- **Prediction**: a gain where a missing line has more than about 2 milliohm; little on F95 and F36, whose missing lines have
  about 1.1 milliohm and no evidence even after 8 passive days.
- **Before it starts**: P0's measured times at 8 days give the real cost. Above 250 job-h it is reported first. If PROP is below
  80% at 16 days on most feeders, or the 5 + 0 starts carry too few lines to ask about, that is reported as a problem of
  applicability before the design changes.
- **The check, 2026-12-23 17:35 UTC, before any run of this experiment.** The passive test has ended (98 of 98 runs). PROP keeps 69 / 78 / 82%
  of the meters at 8 / 12 / 16 days, and at 16 days five of the seven feeders are above 80% (F36 and F95 are at 57-58%): the condition is met.
  Its times give **240 job-h** (70 jobs, about 14 USD), below 250, so it goes ahead; the first estimate was 170. The design is unchanged.
  Only the order changes: the small test is F100, draw 0 (group EDP1, the shortest chain, about 4 h) and not F83. The passive runs and starts of
  the other cases (EDP2) begin at once; their days wait until both days of the small test have passed every check.
- **Reader**: `readout.py EDP`, written before any of these results. Beside the registered reading it prints, for every true line missing at 5 + 0,
  its evidence before the day, after the day without orders and after PROP's day.

### P1.2 Four other layouts, one probing day
- **Question**: does the whole framework, passive identification and probing, hold on layouts it was not developed on?
- **Runs**: A2s, A1b, A2s3, A2p2, seeds 81-86, two draws (48 cases): PROP and SB at 6 + 0, SB at 8 + 0 (PROP is stored), PROP's 5 + 0
  start, then NOORD and PROP at 5 + 1.
- **Reading**: it generalises if PROP at 5 + 1 beats NOORD with the interval above 0 and no layout is worse on average. If NOORD is
  already above 99%, the panel cannot show a gain, and the reading is "no loss" if PROP is not lower by more than 0.5 points.
- **Prediction**: PROP at 5 + 1 at least 99%, but a gain over NOORD below 0.5 points that may not be shown: these layouts have
  plain homes, and on the main layouts with plain homes NOORD already reached 99.2% and PROP 99.4%.

### P2.1 Transfer: every method on every rule's data
- **Question**: how much of the gain comes from better data, and how much from PROP's identification?
- **Data**: 96 cases at 5 + 1, as logged: no orders, RAND-H (5 repetitions), RAND-F (2), EXC, PROP. The same start, exogenous data and
  noise (P1.3's gates).
- **Methods**: the nine builders and RNJ and RG with the paper's 6-day tolerances on all data; SB on the first repetition of each
  rule; Algorithm 1 from one start and the day end with both starts from the stored day ends of all repetitions. None sees the true
  topology; "best of nine" is shown and labelled as chosen with it. The tolerances were tuned on seeds 81-83, so 84-86 are also
  shown apart.
- **Reading**: the data effect of a method = its accuracy on PROP's data less that on the day without orders. The method effect =
  PROP's identification less SB on the same data. Each is present if its interval is above 0.
- **Prediction**: both present; the builders gain little from any data.

### P2.2 Value of evidence x 1/4 and x 4
- **Question**: how do accuracy and cost move with the one economic parameter?
- **Runs**: the 48 M cases, full closed loop, at a quarter and four times the reference; the reference is stored (P1.2M).
- **Reading**: accuracy counts as insensitive if both means are within 0.5 points of the reference. Meters gained over NOORD per 1000 CNY
  give the marginal value. Also order hours, participants, use of the caps.
- **Prediction**: spending rises with the value; accuracy at x 4 within 0.3 points of the reference; a visible loss at x 1/4.

### P3.1 More days under more noise
- **Question**: does a longer record repair what noisier voltage meters cost?
- **Rule of thumb under test**: the evidence for a line grows as T / sigma^2, so noise x 1.5 needs 8 x 2.25 = 18 days. It assumes that
  voltage noise is independent between readings and dominates the residual, that every day has the same load variation, and
  that fixed meter errors and model error play no part. The last two do not hold exactly here.
- **Cases**: 32, four of each layout. **The customers' data are only 20 days long, so just 10 of the 96 cases can be observed for
  18 days from their own start.** Rule, fixed before any run: a layout's cases with 18 days from their own start come first, then its
  cases in seed order until there are four; a case without 18 days begins on the data's second day. The 10 keep their stored
  8-day results. The other 22 need new 8-day runs, at normal noise and at x 1.5.
- **Runs**: PROP and SB at noise x 1.5 with 8, 12 and 18 days, and at normal noise with 8 days. The lengths are nested.
- **Reading**: the record repairs the loss if 18 days at x 1.5 are not below 8 days at normal noise by more than 1 point and the interval
  holds 0. The scaling is supported if, in addition, the median ratio of the true lines' evidence between the two is between 0.8 and 1.25.
- **Prediction**: repaired; the ratio a little below 1.

### P4.1 Vote pool and swaps removed
- **Question**: what do these two parts do for PROP? They were measured before only with older versions.
- **Runs**: 96 cases at 8 + 0 and 6 + 0. *Votes*: the first tree chooses among every line any builder proposes (normally at least three
  votes). *Swaps*: no pass of swaps. Nothing else changes; PROP is stored.
- **Reading, by purpose**: the pool is there to keep the first problem small: its size, time and solver status, and that no accuracy is
  lost. The swaps are there to repair the tree: accuracy and cabinet lines. A part is needed if removing it loses accuracy with the interval
  below 0 at either length; it is there for speed if only the time or the stopped solves get worse.
- **Prediction**: votes: speed only; swaps: a small loss at 6 + 0. No other part is ablated.

### P4.2 One unmetered load
- **Question**: does PROP still work when part of the load has no meter? (Appendix; secondary.)
- **Runs**: layouts A1 and A2p, seed 81, two draws, a load of 5% or 10% at a cabinet, a line end or the board (24 cases), 8 + 0, PROP and
  SB. The cases without the load are stored.
- **Reading**: accuracy of the metered homes against the same case without the load; how often the load is detected and placed right;
  wrong certificates.
- **Prediction**: detected in all 24; at most 2 points lost.

### P4.3 A greedy union search in place of the node MIQP (GRD81, GRD8286; registered 2026-12-25 before any of its runs; the user: "Yes, run it")
- **Question.** At a node with more than 9 children PROP finds the best new line with an exact search (the node MIQP). Is this exactness needed for the accuracy, or is it enough to search all unions of children in a simple way? An
  earlier version of the method gave the same tree in 46 of 48 cases at eight days. It was never tested with PROP or with fewer days, where a true line gains less.
- **The baseline, PROP-greedy** (arm WGTG; a labelled baseline, never a candidate for the method). PROP with one setting changed, `wide_node_greedy`: the best pair of children first, then the best addition or removal of one child while
  this lowers H (`search.greedy_union`), in line generation and in the swaps. Nodes of at most 9 children are still enumerated in full. First tree, prices, Re-selection, polish, limits and stopping are PROP's. The certificate keeps the
  node MIQP, so certificates mean the same in both. PROP's own node MIQP starts from this greedy union, so in any single search PROP's union is never worse.
- **Runs.** The 96 main cases (seeds 81-86) at 8 + 0, 6 + 0 and 5 + 0: 288 runs. PROP is stored at all three lengths and is not run again. No run budget, as for PROP's stored rows. Every run is refused if its search solved a node MIQP.
- **Same start.** A pair counts only with the same penalty (eta) and, at 8 and 6 days, the same builders' trees. The first tree is built in the same way under time limits, so it can differ by the load of the machine; the pairs with
  another first tree are named (not stored at 5 days).
- **Main comparison.** PROP less PROP-greedy, MAST, the three lengths together, interval over the 24 (seed, size) groups. **Rule:** "the exact search improves the accuracy" if the interval is above 0 and more cases are better than
  worse; "the greedy search is more accurate" if it is below 0; else "no difference shown", with the note whether the interval of every length stays inside -1 to +1 point.
- **Also reported.** Each length, A and M apart; the same trees; cabinet lines, false lines, certificates right and wrong; hours, and the part of PROP's hours that its node MIQPs take. Where the trees differ: H of both on the same data,
  the truth's H, meters, and PROP's stopped MIQPs. SB (no search at wide nodes) stands beside both.
- **What follows for the paper**, fixed now: if the exact search improves the accuracy, contribution 1 says so with the number. If no difference is shown, the paper says that searching all unions gives the accuracy, that a greedy search
  did as well on these cases and how long it took, and that the MIQP adds the proof (its bound and the certificate). PROP does not change in either case.
- **Prediction.** No difference shown, inside one point at every length: the same tree in about 90, 82 and 75 of 96 cases at 8, 6 and 5 days; all together +0.2 points (-0.2 to +0.8); a few cabinet lines more with the exact search at 5 days;
  PROP-greedy takes 55 to 65% of PROP's time.
- **Cost.** At most 135 job-hours (PROP's own time at the three lengths), 82 expected: 2 to 3 server hours, about 10 USD.
- **Limits.** Synthetic feeders of 52 to 74 customers. A greedy search has no bound, so where both agree nothing is proved by it.

### P3.2 Three-phase imbalance and other model mismatch
**Closed by the user, 2026-12-24: no such test.** "our method is designed for typical (LIN)DISTFLOW, rather than phase flow". The paper states the balanced DistFlow model as its scope.

### P1.1b Real feeders, two and three probing days (EDM1, EDM2; registered 2026-12-24 before any of its runs; the user: "Yes, test it")
- **Question.** Does a larger share of probing days raise the accuracy on real feeders? The earlier ladder (E15, method X240, other start days) suggested it: over 8 days in all, seed 81, 65.3% at 8 + 0, 69.9 at
  7 + 1, 71.3 at 6 + 2, 73.9 at 5 + 3. PROP was only tested with one probing day, and that ladder had no days without orders beside it.
- **Runs.** The 14 cases of P1.1 (seven real feeders, two draws, seed 81). Each stored chain goes on from its 5 + 1 day to 5 + 2 and 5 + 3: 28 chains (PROP's orders, and no orders), 56 jobs. Beside them PROP and SB
  at 7 + 0 (28 jobs). PROP and SB at 6 + 0 and 8 + 0 are stored.
- **Small test first.** (1) Three stored days without orders are run again through the new runner: every hour's log and the leading tree must be the stored ones. (2) EDM1 runs F100, draw 0; its second day without orders must equal that of
  the method's own functions on data built by the unpatched code. EDM2, the other 13 cases, is added after both. EDM1 also holds the runs at 7 + 0, which need nothing new.
  *Corrected 2026-12-24 12:40 UTC, before EDM1 started:* the question "new at a node" (the best line that may be missing there) comes from a search with 60 s. Where it stops at that limit its answer depends on the speed of the machine:
  on F101, draw 0, one of 233 questions had another line than in the stored day (status 9 at 60.0 s, seen by running it again); the 232 others and the leading tree were equal in all 24 hours. Both tests therefore leave these questions out.
- **Method.** PROP unchanged: the same code (fbe496d), weights, budget (30000 CNY a day, 2000 an hour), limits, day end from two starts and run budget. Each day starts from PROP's tree at the end of the day before
  and scores all data so far (`multi_day.py`), as the method's own loop over several days does. eta stays that of the 5 passive days. Homes and batteries start each day anew, as in that loop. The day's older end search (VAL0),
  which was only a check beside PROP's own day end, is left out; nothing that PROP delivers uses it.
- **Checks of every day**: the data equal those of the unpatched code for several days, bit for bit; the chain without orders has the passive data; both chains of a case share what no order can change; start tree = PROP's tree of the
  day before; settings, participants, day end and wrong certificates as in P1.1.
- **Main comparison**: PROP 5 + 3 less PROP 8 + 0, on the same eight days, MAST over the 14 cases, interval over the seven feeders. **Rule:** "more probing days help on the real feeders" if the interval is above 0 and more feeders are
  better than worse. **Second comparison, same rule:** PROP 5 + 3 less the same three days without orders; it tells whether the orders are the cause, and not the day ends in between.
- **Also reported**: 5 + 1, 5 + 2, 5 + 3 less no orders, less x + 0 with the same number of days, and SB; every case; the evidence of the lines missing at 5 + 0 day by day; CNY and kWh; proved and stopped solves; wrong certificates.
- **Prediction**: 5 + 3 less 8 + 0: +3 points (-2 to +8); less no orders: +2 (-2 to +6); neither clearly above 0 with only seven feeders. Most of any gain on F34 and F95, little on F36, none on F83 (exact already). At most one wrong certificate.
- **Cost**: 56 days about 245 job-hours and 7 + 0 about 43. The days of a chain follow each other, so the server is busy for about 11 to 12 hours, at most 56 cores in use at the start and 28 later: about 40 USD. The user was told 35 to 45.
- **Limits**: seed 81 only; one draw of homes with batteries or loads that can be shifted; three days at the reference budget; no other method on the probed data. Whatever comes out, PROP is not changed.

## 4. Small tests before the launch
The queue manager was tested on the server with short dummy jobs: order and dependencies, repeats, a wrong job, a failed final
check, a restart with a job still running, a group added later, low memory, and the brake after five failures in a row. All passed.

The job runner was tested on the server beside the real-feeder test, on cases of 52 meters:

| Test | Result |
|---|---|
| Transfer, day without orders (A1): nine builders, RNJ, RG | equal to the stored 6-day rows (same data) |
| Transfer, day of the excitation rule (M1): builders | 17 s, no error |
| PROP without swaps, 8 + 0 (A1) | 4 min; data, builders, eta equal to the stored row; the same tree as PROP |
| SB, 12 days, noise x 1.5, second-day start (A1) | 3.5 min; nested days and scaled noise draws checked |
| PROP with an unmetered load of 5% at a cabinet, 8 + 0 (A1) | 9 min; load modelled, at the true place |
| PROP's 5 + 0 start on another layout (A1b) | 9 min; 52 of 52 meters |
| World check on stored days (A1 without orders, M1 with PROP's and the excitation rule's orders) | 455-456 fields; the two M1 days equal |
| PROP at 6 + 0 (A1) | 14 min; tree, swaps, builders and eta equal to the stored row (773 s against 779 s) |
| PROP without the vote pool, 8 + 0 (A1) | 46 min against 5.6; the same tree; first problem of 195 lines, solved in 2232 s (with swaps off, pool on: 46 lines, 2 s) |
| A day without orders on another layout (A1b) | 26 min; every check passed, 52 of 52 meters |
| A day at a quarter of the value of evidence (M1) | 42 min; every check passed; 52 of 52 meters, 538 CNY (reference 559) |

## 5. Where the estimates come from
**Correction, 2026-12-23 15:25 UTC (before any ablation run of the queue):** the run without the vote pool took eight times PROP's time in the small test,
not twice. Its first problem alone may take up to the hour's limit, so the 192 runs without the pool may need 210 to 260 job-hours
instead of 121: 90 to 140 more, 5 to 9 USD. The 32 runs of seed 81 measure it before seeds 82-86 start.

Mean hours of a run on the server: PROP at 8 + 0 0.24, at 6 + 0 0.39 (up to 3.0), at noise x 1.5 0.81 (up to 3.6); other layouts 0.29;
SB 0.10-0.16; a 5 + 0 start 0.77; a probing day with day end and checks 0.4-2.4 by layout (P1.3's 640 jobs). Assumed: 12 and 18 days at
noise x 1.5 take 1.3 and 1.6 times 8 days; the ablation without votes twice PROP; four times the value of evidence 1.2 times
the reference. The real feeders at 5 and 6 days: a guess until P0 has finished.

Probing days 2 and 3 (P1.1b), 2026-12-24, both tests before EDM2 was added:

| Test | Result |
|---|---|
| 1. Three stored first days without orders, run again by the new runner (F100, F36, F101; draw 0) | all 24 hours and the leading tree equal, but for the timed questions; 6 to 14 min in place of 50 to 55, as the unused end search is left out |
| 2. Second day without orders of F100, draw 0: the runner against the method's own functions on data from the unpatched code | the same: 24 of 24 hours, the leading tree equal |
| Checks of that day (data for 7 days, world, settings, no orders) | passed; data equal bit for bit |

EDM1 started 12:45 UTC, EDM2 13:02 UTC. A day with orders cannot be repeated exactly: on F100, draw 0, all 24 order problems of the day stop at their time limit, in the stored run and in a repeat. In hour 0
every score, weight and forecast of the repeat was equal and the order was not; from then on the data differ. So one chain is one sample of PROP's orders, and the reading rests on the 14 cases together.

PROP-greedy (P4.3), 2026-12-25, on the PC before the launch: A1 (seed 81, draw 0) at 8, 6 and 5 days and M1 at 8 days, about 4 minutes each. No node MIQP in the search, only in the certificate; penalty, builders and first tree equal to PROP's
stored rows (first tree and builders not stored at 5 days); the same final tree as PROP in all four. The reader was tested on these rows, and on a changed tree for the part on differing trees. Launched 2026-12-25 02:55 UTC.

## Changes after the launch

- **2026-12-23 19:26-19:36 UTC, EDP2.** Feeders F34 and F95 held: a solver fault in the builders' input (`../P3/NOTE_RHAT.md`). Decided 2026-12-24, see below.
- **2026-12-23 22:18 UTC, NOI81 -> NOI81b.** One job stopped with "the days are not nested". The check in `jobs.py` asked for voltages equal to the last bit. The AC power flow
  repeats its passes until the worst hour of the whole record has settled (1e-11), so a longer record can get one pass more. In 2 of the 32 cases (M2s_1 seed 81, M2s_0 seed 85) the
  first 8 days then differ by at most 1.7e-13 in V^2 (about 1e-10 of the noise); powers and source voltage are equal. The other 30 cases are equal in full. The check now allows
  1e-11 for the voltages and still wants everything else equal; a shift of 1e-9 is refused. Data, runs, settings and readings are unchanged. The 105 jobs that had not started
  run in group NOI81b with the corrected check, the 15 others are copied into it; NOI8286 follows NOI81b.
- **2026-12-24, the repaired R-hat (registered before any repeated run; the user: "Repair and repeat").** Two new groups, both with `rhat_repair.py` (`PIPE_REPAIR=1`), from the new folder ~/PIPEin4:
  - **RFR**: the 18 passive real-feeder runs whose data set had a wrong R-hat (PROP and SB; F34 at 8, 12, 16 days, F95 at 8 days, both draws; F83 draw 1 at 12 days), about 33 job-h.
  - **EDP3**: the 20 held probing jobs of F34 and F95, unchanged but for the repair, 93 job-h (part of the 240 planned for P1.1).
  - *What changes.* Only the R-hat of a data set where the solver's answer does not have the objective that the solver reports. From it come six of the nine simple builders, RNJ and RG, and so the
    first trees of SB and PROP. PROP's formulation, scores, search, limits and certificates are the same. A sound R-hat is returned bit for bit, so no other run needs repeating.
  - *Gate.* The repair must solve all 17 faulty data sets (9 passive, 8 with 5 or 6 days) and leave three sound ones equal to the last bit. (F34, draw 0, 6 days
    counts from the test of 2026-12-23 with the same code: the barrier alone takes 38 minutes there.) The groups' final check wants a repair in the log of
    every run that starts from a faulty data set.
  - *Reading.* The registered readings, unchanged: the passive table (`../P3/PLAN_REAL_FEEDERS.md`) with the 18 repeated rows in place of the old ones, and P1.1 over all 14 cases. The old numbers
    (PROP 69.3 / 77.8 / 82.5%, SB 44.5 / 46.1 / 48.8%) stay on record beside the new ones; the new ones go into the paper, whichever way they move.
  - *Prediction.* PROP's three pooled means move by less than 2 points and SB's by less than 3; the comparison with SB does not change its word at any length. F83 stays exact.
  - *Limit.* PROP's run budget counts wall time, so a repeated run can also differ by the load of the machine. A change of PROP on one case is therefore not proof of an effect of the repair.
- **2026-12-24 02:31 UTC, LAY8286 -> LAY8286b.** One job (PROP's day on A2p2, draw 1, seed 86) stopped with "PARTICIPANTS CHECK FAILED". The day has no order: its start tree is exact, no question was open in any of
  the 24 hours, and the paired day without orders ends with the same tree. The check took a PROP day without orders for a fault, which had never occurred before. It now accepts such a day only if no question was open in
  any hour, and refuses it otherwise. Data, runs, settings and readings are unchanged. The 156 jobs that had not started run in group LAY8286b with the corrected check (~/PIPEin4); the 83 finished
  or running ones are copied into it; the stopped job keeps its day and goes on from there. Such a day counts as PROP's result, with 0 CNY.
