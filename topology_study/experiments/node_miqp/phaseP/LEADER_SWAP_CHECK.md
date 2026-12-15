# Does the previous leader need another root search?

**On the 48 development days, adding the recorded root candidate changes no final tree at any common
margin $t\ge0$.** Changing the day-end margin from 4.6 to zero changes nine trees. These two effects can be
separated because the four rules in the Phase P plan use the same reference tree. VAS uses a different
reference. Its five changes relative to VAL gain six meters in total, with four improvements and one loss.

Even an exact search over the same single root edit could not improve the entering leader by 4.6 on
these inputs, conditional on the recorded lower bounds. The largest upper bound is below 3.74. At zero
margin the remaining gaps can matter. All five observed replacements leave the changed line uncertified.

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

Write $T_0$ for the leader after the final climb and mapping to the day's leaves. Compare three trees
on the same observations, weights, variance estimate and leaf set.

- $T_L$ is the result of polishing $T_0$ with single-leaf moves gaining strictly more than $m=4.6$.
- $T_N$ comes from a fresh search. It excludes the final root and deletion steps in this comparison.
- $T_R$ comes from a root step on $T_0$ followed by the same polish. The two refinements start in parallel
  from $T_0$. A lower score for $T_R$ than for $T_L$ is not guaranteed.

### When does the extra candidate change the tree?

Use a common day-end margin $t\ge0$ against $T_L$. The hourly comparison, polish and line certificates
keep their own margin $m$. Rules A (VAL) and B (VAL-0) compare $T_L,T_N$ at $m$ and zero respectively.
C and D add $T_R$ at those same margins. Define

$$
d_N=H(T_L)-H(T_N),\qquad d_R=H(T_L)-H(T_R).
$$

For either set of candidates minimise $H(T)+t\,\mathbf 1\{T\ne T_L\}$. On ties keep $T_L$ first,
then prefer $T_N$ to $T_R$ as in the ordered list in `leader_fixed.py`. Adding $T_R$ changes the tree
**if and only if**

$$
d_R>\max\{t,d_N\}.
$$

Indeed the improvement over retaining $T_L$ is $[d_N-t]_+$ without the root candidate and
$[\max\{d_N,d_R\}-t]_+$ with it, where $[x]_+=\max(0,x)$. Subtracting gives the exact extra improvement
$[d_R-\max\{t,d_N\}]_+$. Zero extra improvement leaves the old winner in place. In particular, a candidate
that fails to change the choice at zero margin cannot change it at any nonnegative common margin.

In 43 records $T_R=T_L=T_0$. In four others $T_R=T_N$, and in M2p_0 s83 the fresh tree scores 0.501
lower than the root candidate. Hence $d_R\le\max(0,d_N)$ in **all 48**. This proves A = C, B = D and
equality of the entire two margin sweeps for the logged proposals.

### Why does VAS nevertheless change five trees?

VAS takes $T_R$ as the reference regardless of the improvement over $T_L$. It returns $T_N$ precisely
when $H(T_N)<H(T_R)-m$, or $d_N>d_R+m$. Thus when $T_N=T_R\ne T_L$ and $0<d_R<m$, VAS returns
the changed topology and rule C keeps $T_L$. This occurred four times. In M2p_0 s83 the fall of 0.501
from $T_R$ to $T_N$ is below $m$. VAS keeps $T_R$, A and C keep $T_L$, and B and D select $T_N$.

VAS-M uses $T_R$ only if the root step changed $T_0$ and $H(T_0)-H(T_R)\ge m$. Otherwise it uses
$T_L$. It then requires a gain strictly above $m$ from the fresh search against that reference.
It agrees with A here. A tie at $m$ in the first test or a better fresh tree within $m$ of a qualifying
root candidate can distinguish these rules elsewhere.

### All possible changes of the common day-end margin

Let $\Delta$ be the largest of zero and the available gains. If $W$ is the best alternative, the rule
returns $W$ for $t<\Delta$ and $T_L$ for $t\ge\Delta$. With fixed candidates, any additive metric $M$,
such as the count of meters retained in agreement with the truth, therefore satisfies

$$
M(t)=\sum_i M_i(T_{L,i})+
\sum_{i:\Delta_i>t}\big[M_i(W_i)-M_i(T_{L,i})\big].
$$

The only changes between zero and $m$ occur at gains in $(0,m]$. When a threshold is reached, all cases
with that gain return to the leader. Individual accuracy differences may have either sign, so this
identity gives no monotonicity of accuracy. The reported gains are differences of three-decimal scores,
suitable for locating the affected cases. Use the unrounded fits for equality tests.

## What the node bound excludes

In all 48 rows the procedure removed an existing root line $L$ and proposed a union on the resulting tree
$F=T_0\setminus\{L\}$. Let $\mathcal U$ contain all unions of two to $c-1$ root children of $F$.
Reinserting $L$ is feasible. Every replacement has the same number of lines. The line penalty cancels
between replacements, and the search applies no extra entry charge here.

Let $b$ be a valid lower bound on $J^\star=\min_{S\in\mathcal U} H(F\cup\{S\})$. Allowing deletion as well,
the largest possible improvement $\Gamma$ satisfies

$$
0\le\Gamma=H(T_0)-\min\{H(F),J^\star\}
\le H(T_0)-\min\{H(F),b\}.
$$

The recorded gain in the root scan uses **$F$** as the reference. In these rows the selected union was
inserted and neither polish changed its input. Thus $T_L=T_0$ and $d=d_R=H(T_0)-H(T_R)$.
Writing $g=H(F)-H(T_R)$ and $g^{\rm up}=H(F)-b$, we get

$$
H(F)-H(T_0)=g-d,\qquad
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

The bound column uses $H(T_0)$ (three decimals) and the solver lower bound (four decimals). We add 0.00055
for these roundings and 0.001 for the reported reconstruction agreement, then round up to the next 0.001.
The maximum before allowances is $5365.614-5361.8770=3.7370$. The five pre-swap scores are from the first
table. The largest bound among the other 43 rows is 0.5463 before these allowances. All 48 root solves
returned status 2 at the configured relative tolerance of $10^{-4}$. Thirteen logged a positive absolute
gap, at most 0.5463. The numerical validity of the lower bounds and score reconstruction is assumed.

### When would a more accurate solve matter?

Before a possible further polish, a bound on the *extra* penalised improvement over the two-candidate
rule is

$$
U(t)=\left[\min\{H(T_L)-t,H(T_N)\}-\min\{H(F),b\}\right]_+ .
$$

Substitute the best possible root score into the extra improvement formula above. If $U(t)=0$, the
unrefined root candidate cannot win, including ties. A known upper bound on any subsequent improvement
must be subtracted from the root score bound before applying this test to a longer procedure.

At $t=0$, seven fresh trees already beat the lower bound on the single edit even with the rounding
allowance. For instance M2p_0 s83 gives $5361.592<5361.8770$. On this case the new search improves on
the best possible single replacement. For the other cases, zero observed gain from adding $T_R$ does
not settle all possible zero-margin comparisons. Since the logged candidate never wins under a
common margin, $\min\{H(T_L)-t,H(T_N)\}\le H(T_R)$. Here $H(F)>H(T_R)$, so the extra improvement from
a more accurate root solve is at most $H(T_R)-b$, below 0.547 with logged-score rounding.

### A reverse comparison limits the certificate

Suppose $T_R=F\cup\{S\}$ changes the meters of $L$ and the other lines stay fixed. Removing $S$ from
$T_R$ gives the very same $F$. The old union $L$ therefore belongs to the node flip test for $S$.
Consequently

$$
\underline e^{\rm node}_S(T_R)\le e^{\rm node}_S(T_R)\le H(T_0)-H(T_R)=d .
$$

When $d<m$ the replacement cannot pass the node part of the certificate. All five changes meet these
conditions. In the four singleton changes a reverse one-meter move also restores $T_0$. Further edits,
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
0\le J_{\rm small}-J_{\rm all}\le H(T_R)-b .
$$

The bound controls the score loss on these inputs. Ties or small positive gaps could still change
the tree. The 48 root MIQPs account for 725.25 solver seconds in total, about 15.1 seconds per day.
This measures the root solves alone. The reduced search has not been run.

## How many meters can one root edit affect?

For two trees $X,Y$ on the same meters, let $D(X,Y)$ be the minimum number of meters deleted from both
to make them agree, always retaining the auxiliary leaf at the transformer. The true tree is $Z$.
The union of deletions that align $X$ with $Y$ and $Y$ with $Z$ aligns $X$ with $Z$. Applying this
triangle inequality in both directions gives

$$
\left|\operatorname{kept}(X,Z)-\operatorname{kept}(Y,Z)\right|\le D(X,Y),
\qquad \operatorname{kept}(X,Z)=n-D(X,Z).
$$

Suppose that two trees differ only by the root children grouped under one line. Let $a$ meters be
exclusive to the old group, $b'$ exclusive to the new one, and $r$ common to both. Let $a_*,b'_*$ be
the sizes of the largest child in each exclusive part, zero for an empty part. Work with the meter
trees after removing any unmetered leaf and merging duplicates. Assume each changed group is a proper
union of at least two children of the same flattened root. Then

$$
D(X,Y)=\min\{a+b',\ r+(a-a_*)+(b'-b'_*)\}.
$$

If a common meter survives, any surviving exclusive meter would make a pair grouped below the root
in just one tree. Delete both exclusive parts to get agreement in this case. If no common meter survives,
at most one child in each exclusive part can remain for the same reason. Keeping the largest such child
on each side attains the second cost because groups reduced to one child duplicate that child's support.
The first deletion is always feasible, including when there is no common meter.

For a single child of size $w$ moved in or out, the formula reduces to $\min(w,r)$. Here the five distances
are 1, 1, 1, 1 and 4 in first-table order. They bound the absolute changes in kept meters, and every bound
is attained, with signs $+,+,-,+,+$. A path is defined by all downstream sets containing a meter. Hence
every meter in the union of the old and new groups has a changed path description, including those shared
by both groups. The respective counts are 31, 31, 37, 37 and 36, totalling 172. This counts changed
descriptions, irrespective of whether either path agrees with the truth.

## What changes when the margin is removed?

Of 48 fresh trees, 35 equal $T_L$, two score worse, nine improve by at most $m$, and two improve by more
than $m$ (8.687 and 16.507). Those last two differ outside the single-root neighbourhood. A and C select
two fresh trees. B and D select eleven. The nine approximate breakpoints, in increasing order, are

$$
0.323,\quad 0.495,\quad 0.884,\quad 1.322,\quad 3.081,\quad
3.093,\quad 3.318,\quad 3.357,\quad 4.022 .
$$

VAS retains the refined leader 46 times, but the incoming tree is unchanged only 41 times. VAS differs
from A in five cases and from B in five cases. The five changes relative to A add $1+1-1+1+4=6$ meters
overall, a gain of 0.20 percentage points in pooled MAST accuracy. The four-meter move accounts for four
of the six and leaves both cabinet lines inexact. This gain belongs to the sequential rule. The switch
counts for B alone do not establish its accuracy or its certificate errors.

## Evidence and checks

- The first three tables come from the fixed-data report at `5c9e3e5a`. Its input rows are O4's
  `phaseO/o_x5_VAS_s81.jsonl` and `phaseO/o_x5_VAS_s8283.jsonl`, with clean execution code at `857dd2f3`.
  Nine fresh day-end searches had at least one time-limited node solve. The bounds concern only the
  specified root, holding all other supports fixed.
- The original reconstruction used each logged hourly order with `probed_baselines.probed_data`.
  The reported fits reproduce the fresh and refined scores within 0.001 and VAS's final trees in 48/48.
  The scripts `diagnostics/leader_fixed.py` and `diagnostics/leader_report.py` were archived at `96795f0d`
  on the computation branch. The A–D plan is in `EXPERIMENTS.md` at `2e52b990` and its rule implementation
  at `5c98c385`. The accuracy and full certificate criteria use both 81–83 and 84–86, 96 cases together.
- This derivation uses only existing trees, scores, statuses and bounds. To check it, use each row's
  `splits.1.days[0].end_trace`. Take $T_0,T_R,T_N$ from `prev.before`, `prev.after_finish` and `new.final`.
  Here `prev.after_finish` agrees with `prev.final` and $T_L=T_0$. Use `prev.H` for the unchanged leaders
  and the first table for the five changed leaders. Use `new.H` for the fresh tree, `prev.root_swap.gain`
  and `max_gain` for $g$ and $g^{\rm up}$. Read $b$ and the absolute gap from the unique `prev_root_swap`
  node in `solve_log`. The direct check $H(T_0)-b$ and $d+g^{\rm up}-g$ agree within 0.001.
- To count legal changes, if $L$ uses $j$ of $c$ children, its one-child changes number
  $j\,\mathbf 1\{j>2\}+(c-j)\,\mathbf 1\{j<c-1\}$. For the meter counts use the union and symmetric
  difference of `prev.root_swap.taken_out` and `prev.root_swap.line`. The restriction convention is
  in `ptid/method/mast.py`.
