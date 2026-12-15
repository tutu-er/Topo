# Does the previous leader need another root search?

The answer depends on the decision rule. **If a change must earn $m=4.6$ against the incoming tree, even the
best single root replacement falls short on all 48 development days.** The largest upper bound on the gain is
below 3.74. If smaller improvements may change the point estimate, VAS gains six meters in total over VAL,
with four improvements and one loss. All five replacements leave the new line uncertified.

This comparison fixes the 5 + 1 data from VAS (five passive days and one probing day, seeds 81–83), the leader
after the final climb, and the tree from a fresh search on the same readings. The five changes are listed
below. The leader's single-leaf polish took no step on any of the 48 days.

| case | H original leader | H swapped leader | fall in H | reaches m? | H new tree | new tree beats original by | swapped = new tree? | VAL's polish moves |
| --- | ---: | ---: | ---: | --- | ---: | ---: | --- | ---: |
| A2p_1 s81 | 5434.520 | 5431.439 | 3.081 | no | 5431.439 | 3.081 | yes | 0 |
| M2p_1 s81 | 5436.176 | 5435.681 | 0.495 | no | 5435.681 | 0.495 | yes | 0 |
| M1_1 s83 | 3826.572 | 3826.249 | 0.323 | no | 3826.249 | 0.323 | yes | 0 |
| M1_0 s82 | 3720.168 | 3717.075 | 3.093 | no | 3717.075 | 3.093 | yes | 0 |
| M2p_0 s83 | 5365.614 | 5362.093 | 3.521 | no | 5361.592 | 4.022 | no | 0 |

The day's final tree in these cases (MAST: meters kept of all; cabinet lines exact of the case's):

| case | VAL: MAST | VAL: cabinet lines | VAL: false lines | VAS: MAST | VAS: cabinet lines | VAS: false lines | VAS-M: MAST | VAS-M: cabinet lines | VAS-M: false lines |
| --- | --- | --- | ---: | --- | --- | ---: | --- | --- | ---: |
| A2p_1 s81 | 73 / 74 | 1 of 2 | 1 | 74 / 74 | 2 of 2 | 0 | 73 / 74 | 1 of 2 | 1 |
| M2p_1 s81 | 73 / 74 | 1 of 2 | 1 | 74 / 74 | 2 of 2 | 0 | 73 / 74 | 1 of 2 | 1 |
| M1_1 s83 | 52 / 52 | 1 of 1 | 0 | 51 / 52 | 0 of 1 | 1 | 52 / 52 | 1 of 1 | 0 |
| M1_0 s82 | 51 / 52 | 0 of 1 | 1 | 52 / 52 | 1 of 1 | 0 | 51 / 52 | 0 of 1 | 1 |
| M2p_0 s83 | 69 / 74 | 0 of 2 | 2 | 73 / 74 | 0 of 2 | 2 | 69 / 74 | 0 of 2 | 2 |

All 48 cases (only the 5 above differ between the rules):

| rule | MAST % (kept / meters) | right paths % | behind cabinets % | cabinet lines exact | false lines | exact trees |
| --- | --- | ---: | ---: | --- | ---: | ---: |
| VAL | 99.13 (2962 / 2988) | 90.5 | 83.2 | 51 of 60 | 10 | 38 |
| VAS | 99.33 (2968 / 2988) | 92.7 | 87.0 | 53 of 60 | 8 | 40 |
| VAS-M | 99.13 (2962 / 2988) | 90.5 | 83.2 | 51 of 60 | 10 | 38 |

## Which tree is the reference?

Write $B$ for the leader after the climb, $R$ for its refinement, and $A$ for the tree found by a fresh search.
Lower scores are better. Measure both gains on exactly the same day-end data, leaves and fit.

$$
d=H(B)-H(R),\qquad a=H(B)-H(A).
$$

VAS keeps a root change if it lowers $H$, then requires each polish move to improve by **more than** $m$.
It compares the fresh search with the **refined** tree. Thus

$$
T_{\rm VAS}=
\begin{cases}
A & a>d+m,\\
R & a\le d+m .
\end{cases}
$$

This follows by subtracting $H(B)$ from the test $H(A)<H(R)-m$. The final test charges $m$ for switching
from $R$ to $A$. It imposes no charge on the earlier move from $B$ to $R$. In particular, when $0<d<m$
and $A=R$, retaining the refined leader returns a changed tree even though the same proposal would lose
against $B$ at margin $m$. This occurred four times. In the fifth case $a=4.022$ and $d=3.521$, so the
fresh tree improves on $R$ by only 0.501. It changes two supports of $B$ and lies outside the one-line search.

A single margin against $B$ has a different mathematical meaning. For a specified list of eligible outputs
$\mathcal D$ containing $B$, minimise

$$
H(T)+m\,\mathbf 1\{T\ne B\},\qquad T\in\mathcal D,
$$

retaining $B$ on a tie. With $\mathcal D=\{B,R,A\}$ this keeps $B$ exactly when $\max(d,a)\le m$.
Otherwise it takes the best alternative. This rule treats an identical tree the same way regardless of how
it was generated. VAS-M in the table gates the **swap** at a gain of at least $m$ and then applies the
usual comparison against the refined leader. The rules agree here. They can differ on ties or when both
alternatives beat $B$ by more than $m$ and $A$ beats $R$ by at most $m$.

## What the node bound excludes

In all 48 rows the procedure removed an existing root line $L$ and proposed a union on the resulting tree
$F=B\setminus\{L\}$. Let $\mathcal U$ contain all unions of two to $c-1$ root children of $F$.
Reinserting $L$ is feasible. With the old line removed, every replacement has the same number of lines.
The extra price for a new line therefore does not enter this comparison.

Let $b$ be a valid lower bound on $\min_{S\in\mathcal U} H(F\cup\{S\})$. Allowing deletion as well, the
largest possible improvement $\Gamma$ satisfies

$$
0\le \Gamma= H(B)-\min\!\left\{H(F),\min_{S\in\mathcal U} H(F\cup\{S\})\right\}
 \le H(B)-\min\{H(F),b\}.
$$

The recorded gain in the root scan uses **$F$** as the reference. In these rows the selected union was
inserted and no subsequent edit changed it. Writing $g=H(F)-H(R)$ and $g^{\rm up}=H(F)-b$, we get

$$
H(F)-H(B)=g-d,\qquad
\Gamma\le\max\{d-g,\ d+g^{\rm up}-g\}.
$$

Deletion alone costs at least 32.43 units in all 48 rows. The five changed lines show the distinction between
the cost of removing the previous line outright and the much smaller benefit of moving its boundary.

| Case | Deletion cost $g-d$ | Observed gain $d$ | Union solver gap in $H$ | Upper bound with rounding allowance | Root child moved |
| --- | ---: | ---: | ---: | ---: | --- |
| A2p_1 s81 | 52.62 | 3.081 | 0.0000 | 3.083 | One meter in |
| M2p_1 s81 | 52.90 | 0.495 | 0.0000 | 0.497 | One meter in |
| M1_1 s83 | 51.73 | 0.323 | 0.0000 | 0.326 | One meter out |
| M1_0 s82 | 39.66 | 3.093 | 0.2614 | 3.357 | One meter in |
| M2p_0 s83 | 43.11 | 3.521 | 0.2164 | 3.739 | Four-meter subtree out |

The bound column uses the displayed $H(B)$ (three decimals) and the logged solver lower bound (four decimals).
We add 0.00055 for these roundings, allow 0.001 for the reported reconstruction agreement and round
up to the next 0.001. The maximum before allowances is $5365.614-5361.8770=3.7370$. The reconstructed
original scores for five changed trees are taken from the first table, not saved separately in the rows.
The largest bound among the other 43 rows is 0.5463 before these allowances. All 48 root solves returned
status 2 at the configured relative
tolerance of $10^{-4}$. Thirteen logged a positive absolute gap, at most 0.5463. The conclusion uses the
lower bounds, conditional on their numerical validity, and is unchanged by the remaining gaps.

### A reverse comparison limits the certificate

Suppose $R=F\cup\{S\}$ changes the meters of $L$ and the other lines stay fixed. Removing $S$ from $R$ gives
the very same $F$. The old union $L$ therefore belongs to the node flip test for $S$. Consequently

$$
\underline e^{\rm node}_S(R)\le e^{\rm node}_S(R)\le H(B)-H(R)=d .
$$

For $d<m$ the replacement cannot pass the node part of the certificate. All five changes meet these
conditions. In the four singleton changes a reverse one-meter move also restores $B$. Further edits,
different observations, or a change only to the unmetered leaf require a new check of membership in the
reverse neighbourhood.

### How much of this search was used?

Across the 48 roots, $\sum(2^c-c-2)=4{,}187{,}352$ union choices are represented implicitly, with $11\le c\le18$.
Only 712 are legal changes of one child of $L$ in total. The solver returned $L$ on 43 days and one such
change on the other five. In each of those five, the day-end question log already contains a question
about the moved meter or subtree, with the same gap to the displayed precision.

For the restricted set consisting of $L$ and its legal one-child changes, let $J_{\rm small}$ be its minimum
score and $J_{\rm all}$ the full union minimum. Since the recorded union belongs to the smaller set,

$$
0\le J_{\rm small}-J_{\rm all}\le H(R)-b .
$$

The largest displayed right side is 0.5463 (below 0.547 with rounding of the logged score and bound).
This bounds the **score** loss on these fixed inputs. Ties or small positive gaps could still change the
tree. No reduced search has been run. The 48 root MIQPs account
for 725.25 solver seconds in total, about 15.1 seconds per day. This measures the root solves alone.

## Evidence and checks

- Rows: phase O's follow-up (O4), `phaseO/o_x5_VAS_s81.jsonl` and `phaseO/o_x5_VAS_s8283.jsonl`, the 48 VAS day ends
  at 5 + 1 (seeds 81-83).
- Fixed per case: the full day's data, rebuilt from VAS's own logged hourly orders as `probed_baselines.probed_data`
  rebuilds a rung (the world each row ran in); the previous leader going into the day's end
  (`end_trace.prev.before`); the new tree (`end_trace.new.final`). The rebuild reproduces the logged H of the new tree
  and of the refined leader within 0.001, and VAS's final tree is the logged one in 48 of 48.
- The rules, on the same model, leader and new tree:
  - VAL: the leader refined by the polish at m alone.
  - VAS: as logged, the leader's root swap (kept when H falls at all), then the polish at m.
  - VAS-M: the root swap's change kept only when H falls by at least m from the original leader, else VAL's leader.
  - Each then keeps the refined leader unless the new tree beats it by strictly more than $m$.
- The bounds above are an arithmetic check of those rows. No new solver run or simulated day was used.
  All 48 day rows point to clean code at 857dd2f3. Nine days had a time-limited solve elsewhere in the
  day-end topology search. The root bounds concern only the specified node, with all other supports fixed.
- The first three tables come from the archived fixed-data reconstruction. The original table generators
  (`leader_fixed.py`, `leader_report.py`) are outside the repository.

To repeat the arithmetic, use each row's `splits.1.days[0].end_trace`. Take $B$, $R$, and $A$ from
`prev.before`, `prev.final`, and `new.final`. Take $H(B)$ from `prev.H` when the leader is unchanged and
from the first table for the other five rows. Use `prev.root_swap.gain` and `max_gain` for $g$ and $g^{\rm up}$.
Read $b$ and the absolute solver gap from the unique `prev_root_swap` node entry in `solve_log`. The direct
check $H(B)-b$ and the expression $d+g^{\rm up}-g$ agree within 0.001. To count legal toggles, if $L$ uses
$j$ of $c$ children there are $j\,\mathbf 1\{j>2\}+(c-j)\,\mathbf 1\{j<c-1\}$ such changes.

## Consequence for the choice of rule

For a common margin, only two fresh searches beat $B$ by more than 4.6 (8.687 and 16.507).
Both changed supports outside the single root search. The common rule, VAL and VAS-M give the same 48
outputs. In VAS, 46 days kept the refined leader, but just 41 kept the incoming tree unchanged. The five
smaller changes add $1+1-1+1+4=6$ meters overall, a gain of 0.20 percentage points in pooled MAST accuracy
on development data. The one four-meter change accounts for four of the six and leaves both cabinet
lines inexact. The measured advantage is sensitive to the decision
rule and the few affected cases. The comparison concerns only the end of a probing day. Passive trees
use the same steps in all three variants.
