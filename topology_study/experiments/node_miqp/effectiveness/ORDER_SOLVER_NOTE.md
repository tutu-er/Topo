# The order solver's "unbounded" hour, and what was found on the way

Written 2027-01-02. Asked for by the user: reconstruct the hour, find the cause, look for more of them, say whether results are affected, and keep numerical faults apart from errors of the formulation. Nothing in either algorithm, its parameters or the solver's settings was changed.

**Answer.** It is a numerical fault of the solver, not an error of the formulation. It happened once in 27,178 stored order problems. The day's decision, to buy nothing in that hour, was right: no order would have been worth its price. No stored result is affected.

Two other things were found on the way. One is a matter of reporting (section 3). **The other may need a change of the method and is the user's decision (section 4): nothing was done about it.**

## 1. The hour

PROP, V = 78.125, M1_1, seed 84, hour 18, one open question ("new at L17", 0.43 short of its target). The stored day was replayed on the server with its own orders. All 19 hours up to this one agree with the log in the leader, the open questions, their gaps, kappa, weights and the value of the order (`diagnostics/order_quality.py`, `rebuild`). Solved again, hour 18
gives the same "unbounded" on the server and on the PC.

What happens (`probe_order_exact.order_miqp`):

1. The evidence of an order is bounded from above by a piecewise linear curve. The first solve is optimal: no order is worth more than 0.000005 CNY. Its solution is "buy nothing", and the curve is 0.0000013 above the true value there.
2. That is more than the refinement's tolerance of 0.000001, so a breakpoint is added at this point and the problem is solved again. Now "buy nothing" is worth exactly 0.
3. Gurobi keeps the first solution as its best known answer, with the old value of 0.000005, although it breaks the new curve by 0.0000013 (the solver's own warning says so; its tolerance is 0.000001). Its presolve then looks only for something better, finds that nothing is left, and reports "unbounded".

Changing one thing at a time between the two solves:

| second solve | outcome |
|---|---|
| as in the runs | unbounded |
| the first solution forgotten (`reset`) | optimal, 0.000003 CNY |
| dual reductions off | optimal |
| presolve off | optimal |
| tighter feasibility tolerance (1e-9) in both solves | optimal, 0 |
| the second problem written to a file and solved alone, 13 settings | optimal, 0, every time |

**Why the formulation is not at fault.** The problem has a finite optimum by construction: the counted evidence of each question has its open gap as an upper limit, so no order here can gain more than 1.59 CNY. Valuing every combination of offers that costs less than that, 10,267 of them, without any solver shows that none has a positive value.

## 2. Others of the same kind

Every stored day was searched, each distinct day once (3,486 days):

| problems | optimal | time limit | anything else |
|---|---:|---:|---:|
| PROP's orders | 9,189 | 17,988 | **1**, this hour |
| EXC's two problems | 12,335 | 1 | 0 |
| tree problems of the day ends | 183,944 | 11,893 | 0 |

The fault needs a first solution that is over the refined curve by a little more than the solver's tolerance, in a problem whose true optimum is not better. Where it strikes after a good order had been found, that order is still the solver's answer and is valued exactly, so at most a further improvement is lost.

From now on the validation package names every order problem that ends in any other way than "optimal" or "time limit", and refuses its group until the hour has been examined (`validation/settings.py`, `check_solver`). This hour is the only one on its list.

## 3. Reporting: why some gaps are unknown

536 of the 27,178 order problems have no finite bound in the log. They are reported apart, as "unknown". Two causes were seen, and in both the solver did have a bound that the code did not keep:

- **No solution was found in the time.** One such hour was solved again (V = 19.53, M2p_0, seed 86, hour 0, 12 open questions): after 20 seconds the solver had a bound of 59 CNY but no solution, not even "buy nothing", because the code gives it a starting point only when its short list has found an order that pays. The code then records "no bound" and buys nothing. In a longer
  solve the same problem was solved after 215 seconds: no order pays there, so nothing was missed in that hour.
- **Only the last round is recorded.** When an earlier round was solved and a later one stopped early or failed, the earlier valid bound is dropped. This is what turned the hour of section 1 into "unknown": its first round had proved 0.000005 CNY.

How many of the 536 belong to each cause cannot be read from the logs. By value of V: 161 at 19.53, 152 at 78.1, 89 at 312.5, 62 at 625, 30 at 1,250, 17 at 2,500, 14 at 5,000, 9 at 20,000, 2 at 80,000 (each distinct stored day once, all studies together). In 535 of them no order was placed. So at low V an order that pays may sometimes have been missed;
the results hold this, because they are measured on the days as they were run. Keeping the smallest bound over the rounds would repair the record without changing any order. It is not done: the runs of this study keep their code.

## 4. Found on the way: gain that is counted but does not arrive (the user's decision)

**What.** In hours 0 to 2 the PC rebuilt another predicted gain for the same stored order than the server had logged (168 against 140 CNY in hour 0). The server's own rebuild gives the logged value exactly. The cause is customer 46. It has no active power in the whole record, so the record says nothing about its own service cable. The fit then returns some value between the
bounds, and which one depends on the computer.

That alone would be harmless. But the prediction of an order (`ptid/method/probe.py`, `prediction`) uses this arbitrary value, and eq. 13 counts no uncertainty for the response to an order (it counts that of the passive part only). The leader and its rival get different arbitrary values (example: 0.998 pu in the leader, 0.000 in a rival, from the same record), so an order to
this customer seems to tell them apart. In truth both can fit the reading by choosing another cable.

**How common.** 109 of the 2,988 customers in the 48 M cases have (almost) no active power in the record (mean below 0.1% of the median customer's); 42 cases have at least one. About 10% of the money that PROP orders goes to them at V = 20,000 (2,847 of 27,423 CNY), 11% at 1,250 and 17% at 312.5.

**Does the counted evidence arrive?** Read from the stored days of all 48 cases: the evidence e that an order was predicted to bring on a question (units of H, questions with e of at least 1), and how far the question's gap moved in the next hour, in either direction. k is the delivered share: 1 as predicted, 0 nothing; evidence for the rival counts as evidence.

| orders of PROP, V = 20,000 | questions | median e | median move | k [95%] |
|---|---:|---:|---:|---:|
| the first order to such a customer, hour 0 | 392 | 13.1 | 0.27 | 0.00 [0.00, 0.00] |
| the first order to such a customer, later | 129 | 12.3 | 0.27 | 0.00 [0.00, 0.00] |
| again to such a customer | 41 | 2.5 | 2.0 | 0.56 [0.14, 0.81] |
| no such customer, later hours | 161 | 2.0 | 2.0 | 0.73 [0.51, 0.95] |

At V = 20,000, two thirds of all the gain that PROP credits to its orders (989 of 1,485) belongs to first orders to such customers, and nothing of it arrives. At hour 0 this is the order in 39 of the 48 cases. Hours with such a first order are 6% of the ordering hours at V = 20,000 and 24% at V = 78.1.

*Checked by calculation for hour 0 of all 48 cases* (added 2027-01-02, 17:45 UTC; the predictions rebuilt from the stored days, every one equal to its log). At V = 20,000, 40 cases order from such a customer. If only its own cable may differ freely between the two trees, the gain credited in these cases falls from 571 to 132 units of H (23%). In the other 8 cases it does not change (21.4). At V = 1,250 and 312.5 it is 41 cases each, and 23% and 22% are left.

*Corrected on 2027-01-02, 15:25 UTC.* The first version of this section measured the arrived gain with its sign, so evidence for the rival counted as a loss. That was unfair to the other orders (it gave them a share of 0.35 instead of 0.73). It also named the covariance of the fitted cables as the cause; in the code the response to an order has no uncertainty at all.

**What it means.**

- *The stored results stand.* Accuracy, certificates and spending are measured on the simulated days as they ran. The final trees are fitted to the readings, not to predictions. The passive results, NOORD, RAND-H and EXC do not use this prediction at all.
- *It more likely holds PROP back than helps it:* some of its money, and often its first hour, go to orders that teach a cable instead of answering a question. Whether PROP would do better without it is **not known** and was not tested.
- *It is a matter of the method*, not of the record: a repair changes which orders PROP places, and would need new probing days. So nothing was changed, and the runs of P2 and P3 go on with PROP as it is.

The user chose to have a test planned (2027-01-02): `PLAN_CABLE_TEST.md`.
