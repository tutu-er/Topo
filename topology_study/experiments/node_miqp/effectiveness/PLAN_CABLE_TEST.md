# Plan: does PROP order better when it stops trusting a cable that the record does not show?

Written 2027-01-02, asked for by the user ("Plan the test"). **This is a plan. No code of PROP is changed and no day has been run.** Each stage below starts only on the user's own yes.

## 1. The question

Some microgrids cover their own load, so their net power is almost zero in the whole record. The record then says nothing about their own service cable. PROP still counts on that cable when it predicts what an order will show. The test asks:

1. Does the repaired prediction stop crediting orders with evidence that does not come?
2. Does PROP then identify more, at the same V?

## 2. What goes wrong today

For each question PROP compares the leader with a rival. Both trees are fitted to the same record, and the difference of their predicted responses to an order is the evidence that the order is credited with (eq. 13). Two things meet:

- **The fitted value is arbitrary.** Without power through the cable every value fits equally well, and the fit returns one or another. Example (M0_0, seed 81, hour 0, customer 14): 0.998 pu in the leader, 0.000 in some rivals, 0.97 in others.
- **Its uncertainty is not counted.** Eq. 13 holds the uncertainty of the fitted cables for the passive part of the prediction only, and not for the response to the order.

So an order to this customer seems to tell the trees apart, although each of them can fit the coming reading with another cable. The stored days show the effect (48 cases; e: predicted evidence of an order on a question, in units of H; move: how far the question's gap moved in the next hour, in either direction; questions with e of at least 1):

| orders of PROP at V = 20,000 | questions | median e | median move | delivered share k [95%] |
|---|---:|---:|---:|---:|
| first order to such a customer, hour 0 (39 cases) | 392 | 13.1 | 0.27 | 0.00 [0.00, 0.00] |
| first order to such a customer, later hours | 129 | 12.3 | 0.27 | 0.00 [0.00, 0.00] |
| a later order to the same customer | 41 | 2.5 | 2.0 | 0.56 [0.14, 0.81] |
| all other orders, later hours | 161 | 2.0 | 2.0 | 0.73 [0.51, 0.95] |

k is 1 when the evidence comes as predicted and 0 when nothing comes. It counts evidence for the rival as evidence too. At V = 1,250, 312.5 and 78.1 the first two rows give k = 0.00 as well, and the last row 0.67 to 0.71.

There is a second effect. PROP lowers its trust in all its orders when predicted evidence does not come. In the hour after such a first order the median trust factor is 0.39, against 1.00 in the other cases. At V of 78 and more it is back at 1.00 one hour later; at V = 19.5 it takes until hour 3.

**Where it can matter.** The share of the ordering hours, and of the ordered money, that goes to hours with such a first order:

| V | 20,000 | 5,000 | 1,250 | 312.5 | 78.1 | 19.5 |
|---|---:|---:|---:|---:|---:|---:|
| ordering hours, % | 6 | 7 | 9 | 13 | 24 | 42 |
| ordered money, % | 6 | 7 | 9 | 14 | 21 | 36 |

So an effect on accuracy is most likely at low V, and hardly to be seen at the default.

## 3. The repair: one change, fixed now

*Rule.* For customer i let rho = r + x tan(phi) be the response of its own cable to an order. The record gives rho a standard deviation, from the readings' information about this cable alone. It is the same number for every tree. **When it is above 0.1 pu, the own cable of customer i is left out of the difference between the leader and a rival.** 0.1 pu is not a new setting: it is the
largest response that the code already allows a cable in an order's prediction (`RB_MAX`). A standard deviation above it means that the record does not even narrow the cable within the allowed range.

- The rest of the order's effect, through the lines that the customer shares with others, is credited as today. This is the part that tells the trees apart.
- After the first order the readings fix the cable, the standard deviation falls below the limit, and the customer is treated as today.
- Nothing else changes: Algorithm 1, the questions, weights, V, the cap, the voltage check, the order problem and its 20 seconds, and the certificates.

Called **PROP-C** below (C for cable). There is one version and no variant of it. I looked at one other limit, 0.029 pu (the spread of a value about which only the range 0 to 0.1 is known). It gave nearly the same credit to the orders (102.5 in all against 98.9), but it also took in about half of all customers, many of whose cables the record does show. With 0.1, 64 of the 498 customers of seed 81 are above the limit at the start of the day. So 0.1 is kept, and it is not changed after any result.

*Checked by calculation on stored hours* (seed 81, hours 0 to 2 of the eight V = 20,000 days, the logged orders; no day simulated):

| stored orders | hours | credited today | credited with the rule | ("free", see below) |
|---|---:|---:|---:|---:|
| with an order to a customer above the limit | 12 | 150.2 | 43.2 | 41.2 |
| all other orders | 12 | 55.6 | 55.6 | 55.6 |

(Credited: the gain counted over all open questions, in units of H, weighted as in the order problem.) The credit of the other orders does not change at all. When the order problem of these hours is solved again with the rule, it buys other offers in 10 of the 12 hours of the first row and in 0 of the 12 of the second.

*A stricter repair was looked at and left out:* let the cable differ freely in each tree and count only what is left. It credits almost the same as the rule above (column "free"), but it makes the order problem harder to solve in 20 seconds.

*What speaks against the repair.* A first order teaches the cable, and later orders to the same customer then do deliver (k = 0.56). PROP-C does not count this benefit either, so it may order from such customers later or never. It can therefore turn out worse, and this is why it needs a test on real closed-loop days.

## 4. Stage A: code and checks, no new day

On a new branch from the code of the runs (d10a7409), behind a switch that is off by default. PROP's production code is not touched.

| check | must hold |
|---|---|
| A1 | switch off: every test passes, and the rebuilt stored hours of seed 81 give the logged values |
| A2 | switch on, no customer above the limit: every prediction is equal to the last digit |
| A3 | switch on: the predicted evidence of the stored orders of hour 0 is the same on the PC and on the server (today it is not: 168 against 140 CNY in one hour) |
| A4 | switch on: in the stored first orders (hours 0 to 2, all 48 cases) the median predicted evidence falls from about 13 to below 2 |
| A5 | switch on: where such an order is still credited with e of at least 1, that evidence did come in the stored days: delivered share k of at least 0.5 |

A5 is the real test of the rule before any money is spent: if it fails, leaving out the own cable is not enough. If one of the five fails, the test stops here and I report. Time: one to two hours, most of it for the rebuilt hours; no server cost worth naming.

## 5. Stage B: seed 81, 32 days

Eight M cases, 5 + 1, same starts, world, noise and checks as the study of V.

| days | V = 78.125 | V = 20,000 | why |
|---|---:|---:|---|
| PROP-C | 8 | 8 | the test |
| PROP unchanged, run again | 8 | 8 | how far two runs of the same setting differ (20-second limit); known from earlier limits only: 1 of 16 cases, 3 customers |
| PROP, NOORD | stored | stored | compared with |

*Why these two values.* 20,000 is the default and must not get worse. At 78.125 PROP still misplaces 10 customers on seed 81 and 37 on all 48 cases, and a quarter of its ordering hours are first orders, so there is something to gain. At 312.5 and above PROP has 0 or 1 error left on seed 81, and no gain could be seen. The value is chosen for this reason, before any day of PROP-C.

*Read in this order:*

1. **Valid:** all checks of the study pass (records, cap, orders, certificates, same world).
2. **The mechanism, the main result of this stage:** k of PROP-C's orders, all and first orders apart. *It works* when first orders to such customers hold at most 10% of all the gain that PROP-C credits to its orders (two thirds for PROP at V = 20,000), or when their delivered share k is at least 0.5.
3. **Accuracy, shown but not judged:** MAST, misplaced customers, complete paths, certificates, settled money, next to both runs of PROP. Eight cases cannot show a difference in accuracy.

*Going on to stage C* depends on 1 and 2, not on whether the accuracy looks good. One exception: if PROP-C misplaces at least 5 customers more than the worse of the two PROP runs at either V, I stop and report first.

## 6. Stage C: seeds 82 to 86, 80 days (a new yes)

PROP-C at both values, 40 cases each. Paired with PROP's stored days over all 48 cases, 95% intervals over the 24 groups, as in P1.

| result | reading |
|---|---|
| **better** | at V = 78.125 the interval of MAST, PROP-C less PROP, is above 0, and at V = 20,000 its lower end is above −0.5 points |
| **worse** | at either value the interval is below 0 |
| **no difference shown** | anything else |

Beside it, without a rule: complete paths, certificates (correct and wrong), settled money, tree and order problems stopped, and the same without the days whose search missed the true tree.

*What 48 cases can show.* PROP misplaces 37 customers at V = 78.125. In P1, a step that corrected 22 customers was shown, one of 18 was not (11 cases better, 3 worse), and one of 8 was (4 better, none worse). So a gain of fewer than about 10 to 20 customers can well end as "no difference shown".

## 7. What follows, in each case

- **No difference or worse:** PROP stays as it is. The paper names the point as a limitation, with the table of section 2.
- **Better:** you decide whether PROP-C replaces PROP. That is a large step. Every result with orders of PROP would have to be made again, and so would the matched days of RAND-H and EXC, because their money is taken from PROP's. That is about the size of the present study (some 2,000 job-hours, about 40 hours of the server, about 140 USD). The passive results and NOORD stay valid.

## 8. Cost and time

| stage | days | job-hours | on the server | about |
|---|---:|---:|---:|---:|
| A | 0 | - | light checks only | 0 USD |
| B | 32 | 43 | 5 h (the longest day is 4.6 h) | 3 USD beside the running study, 17 USD on its own |
| C | 80 | 108 | 3 to 5 h | 7 USD beside other work, up to 17 USD on its own |

The present study comes first. It should end about 2027-01-03, 17:00 UTC. Stage B can join the same queue with the lowest priority, so that it uses only free cores and needs no new start of the server. If it comes later, it needs a new start, which is your decision each time.

## 9. Limits kept

Seeds 81 to 86 only, 93 and 94 untouched. M cases only, 5 + 1 only. No other V, no second variant, no tuning of the limit, whatever stage B shows. No freeze and no change of the default. A result for or against is reported as it comes.
