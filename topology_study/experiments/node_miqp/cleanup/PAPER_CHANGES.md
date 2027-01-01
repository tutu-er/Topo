# Paper changes for the adopted probing settings

Written 2026-12-28, after the user's "Yes, adopt them". **Not applied to `paper/procedure.tex` yet:** its probing tables, figures and benchmarks still come from the old settings, so the method text must change together with them. Section names refer to v34.

## Method text, ready to paste

1. **Feedback** (after the posterior of kappa). Old: "$\kappa_R$ is its mean, kept within $[0.25,1]$: the share ...". New:

       $\kappa_R$ is its mean, or 1 if the mean is larger: the share of the predicted evidence that arrives, whichever tree it favours. The mean is always positive.

2. **Value of an order.** Old: "$\psi=20\,000/m$~CNY converts score units to money." New:

       The coefficient $\psi=4348$~CNY per score unit sets the trade-off between evidence and spending. It is a tuning
       coefficient, not an estimate of what a wrong tree costs. Dividing by $\psi$ gives the same decision with the
       single price $\lambda=1/\psi$ on spending.

3. **Offers, limits and the order MIQP.** Old: "... and at most 12 customers. It moves at most 25\% of the customers' mean demand on the passive days, stays within 2000~CNY per hour and 30\,000~CNY per day, and keeps ...". New:

       An order $u\in\Uset_h$ takes at most one offer per customer. Its total power is at most $\bar P$, a limit set by
       the operator; here $\bar P$ is $0.2$~kW per metered customer, rounded to 1~kW. It keeps the transformer within its
       rating and every voltage within $[0.96,1.035]$~pu, with a margin of 2.33 standard deviations, under the leader
       \emph{and} every question. The operator can add a limit on the customers or on the spending; we use none and
       report both as outcomes.

4. **Algorithm, day loop.** "If some $\delta_R>0$ and budget is left" becomes "If some $\delta_R>0$".

## Settings to correct

- Table of cases, row "Limits": 0.2 kW per customer, rounded to whole kW and at least 1 kW (10, 11, 14 or 15 kW in the cases); no limit on customers or spending; transformer and voltage unchanged.
- Implementation table, row "Orders": "$\kappa_R\le1$; $\psi=4348$~CNY per score unit; at most 0.2~kW per customer".
- Table of exact and approximate parts: "model and range of $\kappa_R$" becomes "model of $\kappa_R$".
- State as assumptions: the operator knows each participant's largest possible change and the power factor of its device.

## Results text that no longer holds, or must be measured again

- Every PROP probing number, for A and M: take them from the new days (CLN81, CLN8286).
- RAND-H, RAND-F, EXC: take them from BMK81 and BMK8286. psi study, other layouts, every method on every rule's data: new runs (PLAN_AB.md). The search ablations (E2) use passive days and stay.
- "Which limits bind" (94% and 59% of the cap; the 12-customer limit in 31% of hours): measure again.
- "The budgets therefore never bind": remove; there are none.
- psi study: M cases only, old settings; the A cases were never tested.
- Common start: "All methods start from the same passive result. After the first order, batteries, offers and candidate trees may develop differently, so later menus are not identical."
- Unchanged: passive results, SB, the passive baselines and the no-order day.
- The Gurobi formulation comparison in the appendix uses stored problems under the old limits: keep it, labelled so.
