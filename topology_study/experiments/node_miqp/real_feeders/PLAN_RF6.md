# RF6, step 1: can targeted orders make the weak lines visible? (a calculation)

Registered 2026-12-25, before any number of it (the user: "Targeted probing"). It runs on the PC, without the server, without a search for trees and without a change of PROP. It uses the true network to place the
orders. So it is an oracle: it says what the best placed orders could show, not what a method would reach. If even these orders show too little, a closed-loop test is not worth its cost.

## Question

RF0 to RF5 found that the errors sit at short end lines (F34, F95, F36, one line of F100) which the passive readings hardly show. Three days with PROP's own orders gave +5.3 points over eight passive days, not a clear gain. Is that because the orders
went to the wrong customers, or because the participants have too little power?

## Setting

- Cases: F34 and F95 (main), F36 and F100, two draws each, lines from 0.5 mOhm on, record from its first hour. F83, F101 and F397 have no line of this kind and are left out.
- **8 passive days, then probing days on days 9, 10 and 11 of the record.** Beside them: the same days without orders (8 + 3 ordinary days), and 8, 12, 16, 20 passive days.
- Participants, offers, delivery, rebound and limits are PROP's: 40% of the customers, a quarter of these with a battery (3 kW, 6 kWh), the others a deferrable load (2 kW up, a quarter of their demand down); at most 12 customers an hour; at most 25% of the
  mean demand moved an hour; 2000 CNY an hour; voltage band. Every day starts with fresh participants, as in P1.1b.
- **Weak line**: a true line whose D (rise of RSS/2 on error-free readings when it is left out) at 8 days is below its price beta + 4.6.

## The orders

An hour's order is planned from the readings so far and the forecast (the same hour of the past days), as PROP does it, but with the true tree in place of the leader. The questions are (a) every true line against the tree without it, target beta + 4.6;
(b) every customer against its closest wrong place, target 4.6. The order maximises the sum of (customers concerned) x (share of the target reached), over the offers, by a MIQP to 1% or 20 s. The questions' trees are fitted again every
hour on the error-free readings. Plans:

| plan | orders for |
|---|---|
| none | no orders |
| all | all open questions of the feeder together: the plan a method could at best have |
| one | one weak line only, one run a line: how much can be shown about this line at most |
| PROP's own | the logged orders of P1.1b (5 passive days from E15's start day, 3 days; F34 and F95), with "none" and "all" on the same days |

Two sensitivities, on "all": every customer takes part (not realistic, it separates "who takes part" from "how much power"), and twice the power cap.

## Measures

1. D of every weak line on error-free readings after the days; does it reach beta (pays) and beta + 4.6 (clear).
2. Customers whose closest wrong place is within 3 (RSS/2, error-free).
3. Accuracy on the noisy readings, **from the truth**: start at the true tree, move or exchange customers and drop lines as long as H falls; MAST of where this ends. It is optimistic, because a real search does not start at the truth. It is also computed for the
   passive lengths, where PROP's real accuracy is known, so its optimism can be seen.
4. Cost (CNY, kWh) and the customers used.

## Rule, fixed now (F34 and F95, four cases, plan "all", three days)

- **Worth a closed-loop test**: at least half of the weak lines are clear, AND measure 3 is at least 5 points above "none" on the same days.
- **Not worth it**: fewer than a quarter of the weak lines are clear, OR measure 3 gains less than 2 points.
- Otherwise **unclear**; then the comparison with ordinary days decides what I recommend: three probing days should be worth at least eight ordinary days (measure 3 at 8 + 3 at least that at 16 days).

*Added 2026-12-25 14:43 UTC, after measures 1 to 3 of the main cases were seen (they give "unclear"; the rule above is not changed by this):* measure 3 starts with every true line in place. So it cannot show what a line
that has become visible is worth to PROP, whose errors on F34 and F95 are often whole missing lines. **Measure 5**: from PROP's own tree of the 8 passive days, PROP's selection step with its prices on the readings of each plan,
with the true lines among the candidates; then customers are moved as in measure 3. It is also computed at 12, 16 and 20 passive days, where PROP's real accuracy is known.

## Predictions

- Orders for one line alone add 5 to 15 to its D in three days, three ordinary days 1 to 3.
- Plan "all" makes about half of the weak lines of F34 and F95 clear, none of F36's lines of 12 and 16 customers.
- Measure 3: about 4 points above "none" on F34 and F95; near 16 passive days.
- PROP's own orders gave less than a third of the evidence on the weak lines that "all" gives.
- With every customer taking part the evidence at least doubles; the power cap matters less than who takes part.
