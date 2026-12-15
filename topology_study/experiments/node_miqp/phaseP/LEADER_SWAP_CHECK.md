# Does the previous leader need another root search?

**On 48 development days, adding the recorded root candidate changes no tree at any common margin
$t\ge0$.** Changing the margin from 4.6 to zero changes nine trees. It gains two meters in the pooled
maximum agreement subtree (MAST), 161 correct paths and six exact cabinet lines. Six cases improve in
MAST and three worsen. The same nine changes include both a gain of five and a loss of eight meters.

The independent tree counts agree with all 48 cases in the subsequent Phase P archive at `1302e23b`.
Its six rules certify the same 25 true cabinet lines and no false ones. The original logs contain 26
correct certificates. One repeated node check accounts for the difference, as detailed below.
The recorded alternatives also limit the proposed comparison over all trees. Combining separate
residual bounds by line count gives less than 1.540 towards the margin of 4.6 on any of those 25 lines.

VAS gives priority to the refined leader. Relative to VAL it gains six meters, with four improvements
and one loss. It keeps 2,968 meters, one more than the maximum over **all** nonnegative common margins
on these fixed candidates. This comparison isolates the decision rule. It gives no reason to select a
new threshold from these 48 days.

Earlier node solves already exclude a direct root improvement of 4.6 on all 48 days, assuming
valid numerical bounds. On 31 days they exclude **any** improvement, even before the fresh
tree is considered. The repeat solves on those days used 323.82 of the 725.25 root solver seconds.
The five actual replacements all leave the changed line uncertified.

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
identity gives no monotonicity of accuracy. The nine-case table uses the six-decimal breakpoints from
the rebuilt fits. The earlier root table uses three-decimal scores. Use unrounded fits for equality tests.

### Can any common margin reproduce the VAS outputs?

The answer can be checked without the true trees. In each case mark the desired output, here the
logged VAS tree. Count an unreachable output once in $u$. For example, $T_L$ is the only reachable
tree when $\Delta=0$. Set aside these constant cases. For each remaining reachable target, write
**keep** if it requires $t\ge\Delta$ and **switch** if it requires $t<\Delta$. Let $K(t),S(t)$ count
those two types up to and including gain $t$, and $K$ count all keep cases. The minimum number of
disagreements is

$$
\min_{t\ge0} N(t)=u+K-\max_{t\ge0}\big[K(t)-S(t)\big].
$$

Indeed the failed switches number $S(t)$ and the failed keeps number $K-K(t)$. There is a second way
to read the same minimum. A switch with a smaller or equal gain than a keep conflicts with it. One
member must disagree, so disjoint pairs give a lower bound. Sort by increasing gain, switches first
on ties. Match each keep to an unmatched earlier switch if available. A keep goes unmatched precisely
when the running excess of keeps over switches reaches a new maximum. The count of unmatched keeps
is thus the maximum above, including zero for the empty prefix. The tie convention ensures a maximum
occurs at a complete gain level. This proves that $u$ plus the largest number of disjoint conflicting
pairs attains the minimum.

On these 48 records the VAS choice in M2p_0 s83 is unreachable. The root tree is distinct from both
$T_L$ and the best alternative $T_N$. Four conflicting pairs use eight different cases, shown by their
row numbers in the nine-case table below.

$$
 (1,3): 0.323<0.884,\quad (2,4): 0.495<1.322,\quad
 (5,7): 3.081<3.318,\quad (6,8): 3.093<3.356.
$$

VAS switches on the left and keeps on the right of every pair. At least five trees must therefore
differ for any common margin, with or without $T_R$. Both A and B attain five, in different cases.
Each mismatch costs at least one deletion when aligning the output to VAS. After the eighth return
to $T_L$ and before the ninth, all five differences are one-meter moves, attaining that lower bound
of five deletions as well. The corresponding distances summed over all cases are 8 for A and 22 for
B. These compare two estimates directly. Their distances to the true trees are different quantities.

### Which conclusions depend on the score scale?

Keep the candidate trees, readings, leaf set, spatial weights and coefficient boxes fixed. Rescore
them with a positive variance multiplier $c$ and a common charge $\beta'$ per optional line. Let
$d=H(T_L)-H(F)$ and $j=k(F)-k(T_L)$ for an alternative $F$. The same coefficients minimise each
tree's residual loss. The original normalised residual saving is $d+\beta j$. Therefore the gain
$d'$ after rescaling and its switch test are

$$
c\,d'=d+(\beta-c\beta')j,\qquad
d'>t\quad\Longleftrightarrow\quad d+\beta j>c\beta'j+ct.
$$

The effects of pricing and of the residual scale can thus be separated exactly.

- **The extra root candidate still cannot change the answer, at any nonnegative margin.** In 47
  records it duplicates another candidate. In M2p_0 s83 all three trees have the same line count.
  The fresh tree's advantage over the root candidate stays $0.501/c>0$ up to the original score
  rounding. This covers every positive $c$ and every common line charge on these fixed trees.
- **The 48 choices of each of A–D, VAS and VAS-M are locally constant under rescoring.** Two
  separate sufficient intervals are $0.90\le c\le1.12$ at the original charge, and
  $-1.20\le\beta'-\beta\le0.85$ at the original variance. These intervals apply one change at a
  time. They do not concern the certificates or a new search with changed parameters.

To verify the second claim, use $\beta=\ln(144n)-1.96$ and count the optional supports in each
candidate. Of the 13 fresh trees different from $T_L$, six preserve the count, six add one and
one adds two. For a switch at $t$, check the affine inequality above at each endpoint. For VAS use
$d_N-d_R$ in place of $d_N$ since $k(T_R)=k(T_L)$. A root change passes VAS-M's first test only
when $d_R\ge cm$, which fails on both intervals. Duplicate trees need no score comparison. Allowing
0.002 uncertainty in each displayed score difference leaves at least 0.014 slack in the scaled
inequalities that distinguish different outputs.

For example, at fixed $\beta$ a positive crossing occurs at $c=(d+\beta j)/(t+\beta j)$ when
the denominator is nonzero. The closest crossings below and above 1 across all six rules are
about 0.8956 (M2p_1 s83, $t=m$) and 1.1223 (M2s_0 s82, $t=0$), each for $j=1$. At fixed variance
the closest changes in charge are $-1.244$ and $+0.884$ in those same cases. At equality the
common-margin rule retains $T_L$. The intervals describe fixed-tree comparisons only.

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
gap, at most 0.5463. This calculation assumes the displayed starting scores approximate the
original fits within the stated allowance and the lower bounds are numerically valid on those
fits. The original log alone also suffices to rule out 4.6, as shown below.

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
allowance. In particular, M2p_0 s83 gives $5361.592<5361.8770$. This removes the case responsible for
the largest bound on $\Gamma$. Among the other 41, the largest $H(T_L)-b$ including the allowance is

$$
3720.168-3716.8135+0.00155=3.35605\qquad\text{(M1_0 s82)}.
$$

Since deletion costs more than 32.43, a common margin **at least 3.35605** excludes any gain from
adding even the best single root edit alongside $T_N$, under the same numerical assumptions. The
separate observed breakpoint for M2p_1 s83 is 3.356372. Thus the whole interval with the largest
pooled meter count in the sweep is already covered by this bound, before any further polish.

For smaller margins an exact solve could in principle change the selection. Since the logged candidate
never wins under a common margin, $\min\{H(T_L)-t,H(T_N)\}\le H(T_R)$. Here $H(F)>H(T_R)$, so any extra
improvement is at most $H(T_R)-b$, below 0.547 with logged-score rounding.

### What was already known before solving the root again?

The root edit compares the original tree with deletion and with **different** unions.
Let $b_-$ be a lower bound for the latter, with $L$ excluded. Any lower bound for all
unions also works. Keep the largest applicable bound. An earlier flip test covers these
unions if no permitted change is missing. This holds here because all leaves are metered.
Define $a=\min\{H(F),b_-\}$. Then

$$
 \Gamma\le[H(T_0)-a]_+,\qquad
 U_-(t)=\left[\min\{H(T_L)-t,H(T_N)\}-a\right]_+ .
$$

Every changed tree before polishing costs at least $a$. The unchanged option has gain
zero and leads to the same $T_L$ after the same polish. This proves both bounds, with
$U_-(t)$ bounding the extra improvement of a direct root edit under the common rule.
If $a\ge H(T_0)$, the strict root step must return $T_0$. The same polish then gives
the same output even under VAS. Otherwise a later polish could improve a changed tree.
An upper bound $u$ on that gain would replace $a$ by $a-u$ in $U_-(t)$.

**Which earlier solves match?** A score bound applies to its retained supports, data,
coefficient box and admissible unions. A match in the number of children is insufficient.

- On 36 days the removed line was a cabinet line. The last round of the climb had
  already tested every union except that line, on the same full-day data. Use that
  flip bound. On 31 of these days it exceeds $H(T_0)$ by at least 0.05825 after
  rounding. Deletion also loses. This rules out any improvement in 31 of 48, including
  nine repeat solves with positive reported gaps. Of the 31 bounds, 20 reach the
  stronger node margin of 4.6. A line certificate still requires the meter check.
- The other 12 days all have 55 meters. Here the largest line contains just one other
  line, and there is no cabinet flip for it. On each day the fresh search ended on
  $T_0$ before polishing. Its last pass was unchanged. The swap of $L$ in that pass
  already searched the full set of eligible unions. The worst remaining gain from this
  bound is 0.18965 in N0_1 s83. On the other 11 days it is at most 0.00105.

**Numerical checks on the original records.** Use $h_R,h_N$ for the logged scores of
$T_R,T_N$. Round a three-decimal score up by 0.0005 and a four-decimal lower bound down
by 0.00005. On the 43 unchanged days $H(T_0)=H(T_R)$. In the five changed cases the
last question list used $T_0$ and contained the returned $T_R$. Thus $d=H(T_0)-H(T_R)$
is minus its stored end gap, within 0.005. In the order of the first table these upper
bounds on $d$ are 3.085, 0.495, 0.325, 3.095 and 3.525. They also give
$H(F)-H(T_0)=g-d>32.43$ on every day. An implementation can score $F$ and $T_0$
directly before the repeat solve. The reconstruction here uses the saved scores to
audit which previous lower bounds suffice.

| Earlier solve and observed trees | Days | Upper bound on $\Gamma$ | Upper bound $U_-(0)$ | Bound on $J_{\rm small}-J_{\rm all}$ after combining solves | Repeat solver s |
| --- | ---: | ---: | ---: | ---: | ---: |
| Flip, unchanged | 31 | 0 | 0 | 0 | 323.82 |
| Last swap, unchanged | 12 | 0.18965 | 0.18965 | 0.00105 | 326.41 |
| Flip, changed to $T_N$ | 4 | 3.34735 | 0.25235 | 0.25235 | 57.59 |
| Flip, changed to a third tree | 1 | 4.04615 | 0.02015 | 0.21655 | 17.43 |

The first two bounds are maxima using only lower bounds available before the repeat.
The third uses the stronger bound for different unions after adding the repeat. It
compares the one-child set defined below with all unions. Times are sums of recorded
solver runtimes. They exclude refitting, checking and other searches. No faster
algorithm was timed.

In M2p_0 s83 the earlier bound is 5361.5724. The largest possible gain on the leader
is at most $5362.093+3.525-5361.5724+0.00055=4.04615$. Against the fresh tree it is
at most $5361.592-5361.5724+0.00055=0.02015$. The repeat's lower bound of 5361.8770
closes this last comparison. In M1_0 s82 the earlier bound of 3716.8232 is stronger
than the repeat's 3716.8135. This gives

$$
 3717.075+3.095-3716.8232+0.00055=3.34735,\qquad
 3717.075-3716.8232+0.00055=0.25235 .
$$

Consequently the earlier solves alone exclude a direct gain of 4.6 on all 48 days.
Adding the repeat bounds excludes any extra improvement alongside $T_N$ at **every
common margin of at least 3.34735**. The result uses original observations throughout.
For comparison, using the repeat alone with the two-decimal question gaps gives
$\Gamma\le3.525+0.216395<3.742$ from $d+g^{\rm up}-g$. The tighter 3.74 above uses
the reconstructed leader scores. None of these bounds applies to reoptimising the
other supports or to unrestricted polishing after a different edit.

**Joint changes in the variance and charge.** For exchanges the number of lines is
unchanged, so every gain divides by $c$. Even allowing $0.90\le c\le1.12$ and
$-1.20\le\beta'-\beta\le0.85$ simultaneously, $4.04615/0.90<4.496$. A deletion
costing $D$ now costs $(D+\beta)/c-\beta'>27.3$ since $D>32.43$ and $\beta<7.32$.
Thus the direct gain still falls below 4.6. Individual choices across line counts can
change under joint perturbations. With $c=1.12$ and $\beta'-\beta=0.85$ the fresh
gain in M2s_0 s82 goes from 0.884049 to about $-0.835$, changing B. The two
one-parameter intervals above apply separately.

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
score and $J_{\rm all}$ the full union minimum. Take $b_-$ to be the strongest matched lower bound
for unions other than $L$. Since $L$ and the recorded union both belong to the smaller set,

$$
0\le J_{\rm small}-J_{\rm all}
\le \min\{H(T_0),H(T_R)\}-\min\{H(T_0),b_-\}
\le [H(T_R)-b_-]_+\le0.25235 .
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
two fresh trees. B and D select eleven. VAS retains the refined leader 46 times, but the incoming tree
is unchanged only 41 times. VAS differs from both A and B in five cases each.

### Accuracy on the fixed trees

All entries below are counts. The denominators are 2,988 meters, 1,656 meters behind cabinets, 60 true
cabinet lines and 48 trees. The first column counts the meters retained after the minimum deletions
needed to agree with the true tree. Extra groups include all sizes.

| Rule | Meters kept | Right paths | Right behind cabinets | Exact cabinet lines | Extra groups | Exact trees |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A = C = VAS-M | 2962 | 2703 | 1378 | 51 | 10 | 38 |
| B = D | 2964 | 2864 | 1535 | 57 | 5 | 42 |
| VAS | 2968 | 2769 | 1440 | 53 | 8 | 40 |

The B row is a direct calculation from the archived candidates and feeder definitions. The independent
counts for A and VAS reproduce the first three tables. MAST accuracy is 99.13% for A, 99.20% for B and
99.33% for VAS. In MAST, B against A gives 6 better, 3 worse and 39 ties, with net changes of $+3,+3,-4$
on seeds 81, 82 and 83. B against VAS gives 3 better, 2 worse and 43 ties. B loses four meters in total
against VAS but gains 95 correct paths and four exact cabinet lines.

The eight layout names describe four distinct meter trees. The pairs N0 and M0, A1 and M1, A2p and
M2p, A2s2 and M2s have 55, 52, 74 and 68 meters, respectively. Each pair shares a `feeder.topo` value
and the same full set of true meter groups across 12 records. In this order the changes from A to B are
$0,+3,-1,0$ in meters kept and $0,+6,+122,+33$ in correct paths. Removing the 52-meter
tree leaves a net loss of one meter. This dependence on the tree limits the pooled comparison.

Each row below changes from $T_L$ to $T_N$ when the margin is reduced from $m$ to zero. Gains are
the stored breakpoints. Signed changes are B minus A. The last column is the total kept as the margin **rises**
from zero to that breakpoint, so the case in that row has just reverted to $T_L$.

| Case | Gain in H | Kept A | Kept B | Change kept | Right paths | Cabinet lines | Extra groups | Total kept after reversion |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| M1_1 s83 | 0.323222 | 52 | 51 | -1 | -37 | -1 | +1 | 2965 |
| M2p_1 s81 | 0.494624 | 73 | 74 | +1 | +31 | +1 | -1 | 2964 |
| M2s_0 s82 | 0.884049 | 68 | 67 | -1 | -3 | 0 | +1 | 2965 |
| A1_0 s82 | 1.321707 | 49 | 52 | +3 | +6 | 0 | -1 | 2962 |
| A2p_1 s81 | 3.080945 | 73 | 74 | +1 | +31 | +1 | -1 | 2961 |
| M1_0 s82 | 3.092653 | 51 | 52 | +1 | +37 | +1 | -1 | 2960 |
| M2s_0 s81 | 3.318449 | 67 | 68 | +1 | +36 | +1 | -1 | 2959 |
| M2p_1 s83 | 3.356372 | 70 | 62 | -8 | +3 | +1 | 0 | 2967 |
| M2p_0 s83 | 4.022252 | 69 | 74 | +5 | +57 | +2 | -2 | 2962 |

The two remaining positive gains, 8.687 and 16.507, add one and six kept meters. Crossing those
breakpoints in increasing order gives totals of 2,961 and 2,955. Together with the initial total of
2,964 and the nine rows, these exhaust every nonnegative margin. The best attainable total of 2,967
on this list falls short of VAS's 2,968. VAS can return a middle-scoring tree, as in M2p_0 s83. A single
charge for leaving $T_L$ can select only $T_L$ or the best alternative.

### Why one case loses eight meters while correcting three paths

**A useful distance formula.** Let $X$ be a tree and insert one line $G$ formed by grouping children
of its parent $P$. If $w_{\max}$ is the size of the largest child grouped in $G$, then

$$
D(X,X+G)=\min\{|G|-w_{\max},\ |P\setminus G|\}.
$$

The second cost is infinite if $P$ is the physical root, since its auxiliary leaf must survive.
Indeed, after restricting both trees the new group must disappear or duplicate an existing support.
This happens if only one grouped child survives, or if no ungrouped child survives at $P$. If at least
two grouped children and one ungrouped child survive, the new line is still distinct. The formula
uses the smallest cost of the two ways to remove this distinction.

**M2p_1 s83.** The entering tree omits a four-meter subtree from an 18-meter group that should have
22 meters. The archived question `L26 flip 8` adds meters 45–48 (zero-based) and produces the true
tree $Q$. Its logged end gap is about $-3.99$ from $T_L$. The fresh result is exactly $T_N=Q+G$,
with an extra group $G$ of 19 inside a different, correct group of 31. Its five children have sizes
1, 4, 4, 5 and 5. Thus

$$
D(T_L,Q)=4,\qquad D(T_N,Q)=\min(19-5,31-19)=12 .
$$

B loses eight kept meters (70 to 62). It corrects 22 paths while making 19 others inexact, a net
gain of three (52 to 55). The story is also visible in the scores. Deleting $G$ gives
$H(Q)-H(T_N)\simeq-3.99+3.356372\simeq-0.63$. The alternative beats every A–D candidate on this day. Its
deletion directly rules out certification of $G$. The recorded root step reconsidered the larger
31-meter line, whereas the improving edit corrected the other cabinet. Four generation solves in the
fresh search reached their time limit, and one polish move followed. The records do not isolate which
step led to $G$ surviving.

**The other cases.** M2p_0 s83 moves back the four-meter subtree and corrects meter 28's assignment,
giving five more kept meters. In A1_0 s82 two correct groups of three replace their union. Deleting
either three-meter group aligns the trees, while fewer than three deletions leave both groups and
an outside sibling represented. In M2s_0 s82 the extra group of three lies inside one of four and
costs one kept meter. The remaining five differences move one meter each.

### Already scored alternatives outside the final candidate list

The last question list is comparable directly on the 45 days with `targets.lead` equal to `T` and
`targets.lead_tree` equal to $T_0$. The other three are left out of this comparison. In three of
the 45, a retained question scores strictly below the best of $T_L,T_N,T_R$ by more than rounding
can explain. The logged `toward` values are changes against $T_L$ on those days.

| Case | Last retained question | H relative to leader | Change kept | Change right paths |
| --- | --- | ---: | ---: | ---: |
| N0_1 s81 | new at root | -0.55 | -8 | -13 |
| A2p_1 s83 | add 71 72 73 | -2.49 | +2 | 0 |
| M2p_1 s83 | L26 flip 8 | -3.99 | +4 | +22 |

These are examples of omitted alternatives. Taking a lower score from the question list can also
hurt accuracy, as in N0_1 s81. The comparison leaves the prespecified rules unchanged.

### Checking every false cabinet line by an explicit rival

A cabinet line contains at least two other optional lines. To exclude a wrong certificate it suffices
to find a single eligible rival within $m$ for every false cabinet line. The table gives **upper**
bounds on the exact minimum gap, in score units rounded for display. A negative value is a better
rival. The sizes refer to the assessed tree. A dash means the support is absent from that rule's
false cabinet lines.

| Case | A (size, gap) | B (size, gap) | VAS (size, gap) | Witness |
| --- | --- | --- | --- | --- |
| M2s_0 s81 | 35, -3.318 | — | 35, -3.318 | Recorded one-meter gap |
| A2p_1 s81 | 30, -3.081 | — | — | $T_R$ |
| M2p_1 s81 | 30, -0.495 | — | — | $T_R$ |
| M1_0 s81 | 40, 2.775 | 40, 2.775 | 40, 2.775 | Recorded one-meter gap |
| M1_1 s83 | — | 36, 0.323 | 36, 0.323 | Recorded one-meter gap |
| M1_0 s82 | 36, -3.093 | — | — | $T_R$ |
| M2p_0 s83 | 36, -3.521 and 21, 1.79 | — | 32 and 21, -0.501 each | A uses $T_R$ and `L26 meter 28`. VAS uses $T_N$. |
| A2p_1 s83 | 18, 1.39 | 18, 1.39 | 18, 1.39 | `L25 flip 4` |
| M2p_1 s83 | 18, -3.99 | 19, -0.63 | 18, -3.99 | `L26 flip 8`, also the deletion of $G$ in B |

There are 9 false cabinet lines under A, 4 under B and 7 under VAS. Every one has a feasible rival
with a rise below 4.6. Hence **none can pass both certificate tests** on these fixed fits. This uses
the witness gaps, including those for lines too small to appear in `extra_big`. It does not infer a
full check from the row's `wrong` field, which only covers extra groups larger than half the feeder.

### Correct certificates in the fixed-data report

The later Phase P archive supplies the decisions missing from the first calculation. Using the
report's rule for selecting outcomes, **A, B, C, D, VAS and VAS-M certify the same 25 true cabinet
lines**. This holds case by case, including the identities of the lines. Of these 25 certificates,
22 come from 37 cases whose earlier results were reused, one from the two cases where all rules
switched, and two from the nine cases where the rules differ. No wrong certificate is reported.

The small gaps explain why a more accurate tree can leave the set of certificates unchanged.
On M2p_0 s83 both true cabinet lines appear under B. The 31-meter line passes the node check.
Moving meter 28 from the 22-meter group to the 31-meter group costs 0.5012. Both fail
the one-meter test. In M2s_0 s81, the 36-meter line has a reverse move costing at most 3.318
and its best one-meter rival costs only 2.701. The 48-meter group passes both tests.
The other correct certificate among the five B outputs different from VAS is the 37-meter
group in A1_0 s82. The remaining lines in M2s_0 s82 and M2p_1 s83 fail the one-meter test.

**Why the original logs give 26.** O4 has 26 correct VAS certificates. In A2p_0 s81 every
rule picks the same fresh tree, with a gain of about 8.687. Its 22-meter group passed both tests
in the original record. On the same tree in the Phase P reconstruction its one-meter gap is
still 4.867332 to six decimals, but the node decision changes from true to false. In `probe_cert.py`
at `857dd2f3`, `end_trace.solve_log` is captured before `outcome` runs. The recheck saves only the
node flags for these true lines. Neither record gives this check's numerical bound and stop reason.
Its cause is unresolved. The change cancels in every paired difference between the six rules.

- The calculation at `5c98c385` saved new certificate outcomes for 11 cases, including both
  unanimous switches. The report's `certs_of` uses those outcomes whenever present. This gives 25.
- `rule_rows` keeps the old result when the selected tree equals the logged VAS tree. With the
  same saved outcomes on the changed trees, this convention gives 26 for each rule. Restricting
  rechecks to the nine cases of genuine choice, as in `leader_fixed.py` at `5adcc024`, would also
  give 26 **if the other nine outcomes were held fixed**. This is an accounting calculation.
  A new run can return different lower bounds. The statement in the report that the two extra
  cases change no number misses this one-certificate difference.
- For comparisons across seed groups, apply one convention to both. The wrong-certificate count,
  the margin decision and the comparison with XD on these seeds agree under both conventions.

### Which true cabinet groups can be required by the data?

Count each group once per case. Of the 60 true cabinet groups, 50 appear under all
six rules, eight appear under only some rules and two never appear. Those two are the
22-meter group in A2p_1 s83 and the 37-meter group in M1_0 s81. Among the eight in
dispute A finds one, B seven and VAS three. All 25 reported certificates lie among
the common 50. Thus B's net six extra cabinet groups come entirely from the disputed
set. Each of the eight fails the meter test whenever found.

A stronger question asks for the minimum cost of losing a group $G$ while allowing
**every** other line to change. On a fixed fit with reported tree $T$ define

$$
 E_G(T)=\min_{F:\,G\notin\mathcal G(F)}H(F)-H(T).
$$

Here $\mathcal G(F)$ contains the distinct proper meter groups in $F$. The candidate
pool imposes no restriction. If an archived tree $V$ omits $G$, then
$E_G(T)\le H(V)-H(T)$. This test is relative to the score of $T$. It needs no claim
that a search found the best tree.

- On each of the nine disputed days the scores of the rules' outputs span at most
  4.023 after rounding. Count the union of all outputs' groups minus their intersection
  separately for each day. This gives 22 varying groups, 18 meeting the cabinet definition (at least two strict subgroups). Of these 18, eight are true.
  Every one of the 22 has another reported tree omitting it at cost below 4.6.
- On these all-meter trees a move crossing $G$ removes it. The moved meter changes
  side, so the old support changes. A smaller support cannot restore the old group
  when the meter moves out, and a larger one cannot shrink into it when the meter
  moves in. This also follows by enumerating `meter_options` on the 12 distinct
  tree-group pairs with a true line and a sub-margin meter gap. All 10,509 distinct
  results counted within those pairs omit the group. Thus 24 of A's 51 true lines,
  29 of B's 57 and 25 of VAS's 53 have direct one-meter witnesses against this
  stronger claim.
- One further common line has a node witness. In A2s2_1 s83 the 36-meter group has
  meter gap 4.713, but the final climb's 15-child flip solve gives an alternative
  costing at most $4925.0473-4920.986+0.00055=4.06185$. This uses the feasible
  incumbent as an upper bound. The original score and incumbent are taken to their
  logged precision, with the same numerical assumptions as for the root comparison.

At most **26, 27 and 27** true cabinet groups under A, B and VAS respectively can
therefore have $E_G(T)\ge4.6$ on the recorded fits. The actual counts could be lower
than the 25 local certificates. Appendix B of `procedure.tex` gives a lower bound in
the other direction, based on the shared responses of triples of meters. Computing
those responses needs the measurement matrices. The recorded alternatives already
give a limit on the value of that calculation.

### What a bound for each group loses when the bounds are combined

**None of the 25 local certificates can reach 4.6 through the line-count bound
alone on the recorded fits.** This result uses the feasible scores below. It holds
even if the separate residual bounds in Appendix B of the paper are as tight as
possible. The obstacle is how those bounds are combined. The true cost $E_G(T)$
of omitting the group can be higher.

Fix one of these all-meter outputs $T$, with $r$ optional groups. Let $P_C$ be any
lower bound on the fitted residual term $H(F)-\beta k(F)$ for **every** tree $F$
omitting $C$. For the paper's triples one uses $P_C=H_{\rm sat}+p_C$.
The line-count lower bound for omitting $G$ is

$$
 L_G=\min_{D\subseteq\mathcal G(T),\ G\in D}
 \left\{\beta(r-|D|)+\max_{C\in D}P_C\right\}.
$$

Here $D$ is the set of groups removed. A rival must pay for the $r-|D|$ retained
groups. This expression gives no credit for lines the rival adds. It is the same
bound as sorting the penalties in the paper. For a fixed number of removals, take
$G$ and the other groups with the smallest penalties.

For a recorded rival $V$ omitting $C$, let $h_V$ bound its score from above. Then

$$
 P_C\le h_V-\beta k(V),\qquad
 w_C=\min_{V\ {\rm recorded,\ omitting}\ C}\{h_V-H(T)+\beta(r-k(V))\}.
$$

Use $w_C=+\infty$ when the records give no such tree. Substitution gives an upper
bound on **the lower bound itself**,

$$
 L_G-H(T)\le c_G=\min_{D\ni G}\left\{\max_{C\in D} w_C-\beta |D|\right\}.
$$

To evaluate it, scan the finite distinct values $t\ge w_G$ of the $w_C$. At each
value take all groups with $w_C\le t$. Adding one more group below that cutoff
reduces the charge without increasing the maximum. Different witnesses may be used
for different groups. They do not have to omit the groups simultaneously. This is
why $c_G$ cannot be used as an upper bound on $E_G(T)$.

For the table we used the three day-end trees $T_0,T_N,T_R$ and the final climb's cabinet
flip incumbents. A flip contributes a witness only for the specific group it forbids.
Its count is $k(T_0)$. The numerical comparison assumes valid feasible scores and a
correct refit of the reported tree, as for the earlier root comparison. The worst
rounding allowance on a difference is 0.001 for two three-decimal scores or 0.00055
for a four-decimal incumbent and a three-decimal score. All 48 records use 144 slots,
$p_s=2$ and $\beta=\ln(144n)-1.96$. The 25 labels come from the fixed-data report.
The comparisons here are on the original O4 fits. Three of the labels came from
repeated checks (A1_0 s82, A2p_1 s82 and M2s_0 s81). If the reconstructed readings
change the fit, the comparison needs new scores or an error allowance.

The 25 common certificates occur in 21 cases. The table lists group sizes in meters.
The two columns headed $D$ give the sizes that attain the minimum for $c_G$. Commas
separate distinct groups. Both certificates on a two-certificate row give the same
result. A represents A, C, VAS and VAS-M for these columns, B represents B and D.
The two upper bounds are rounded **up** to three decimals. The last column gives the
minimum value of $q$ required by the test below, for either column.

| Case | Certified sizes | $D$ for A | $D$ for B | $c_G$ for A | $c_G$ for B | Minimum $q$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A1_0 s81 | 37 | 37 | 37 | -0.774 | -0.774 | 1 |
| A1_0 s82 | 37 | 6,37 | 3,3,37 | -7.067 | -5.745 | 2 |
| A1_0 s83 | 37 | 37 | 37 | 1.540 | 1.540 | 1 |
| A1_1 s82 | 37 | 37 | 37 | 0.980 | 0.980 | 1 |
| A2p_0 s82 | 22,31 | 22,31 | 22,31 | -5.316 | -5.316 | 2 |
| A2p_1 s82 | 31 | 3,22,31 | 3,22,31 | 1.881 | 1.881 | 1 |
| A2s2_0 s81 | 48 | 36,48 | 36,48 | -8.200 | -8.200 | 2 |
| A2s2_0 s82 | 48 | 36,48 | 36,48 | -8.927 | -8.927 | 2 |
| A2s2_0 s83 | 48 | 36,48 | 36,48 | -5.150 | -5.150 | 2 |
| A2s2_1 s81 | 48 | 36,48 | 36,48 | -5.748 | -5.748 | 2 |
| A2s2_1 s82 | 36,48 | 36,48 | 36,48 | -4.198 | -4.198 | 2 |
| A2s2_1 s83 | 48 | 36,48 | 36,48 | -7.679 | -7.679 | 2 |
| M1_1 s82 | 37 | 37 | 37 | -0.488 | -0.488 | 1 |
| M2p_0 s81 | 22 | 22,31 | 22,31 | -6.068 | -6.068 | 2 |
| M2p_0 s82 | 22,31 | 22,31 | 22,31 | -4.162 | -4.162 | 2 |
| M2p_1 s82 | 31 | 22,31 | 22,31 | -7.875 | -7.875 | 2 |
| M2s_0 s81 | 48 | 35,48 | 36,48 | -9.261 | -5.943 | 2 |
| M2s_0 s83 | 48 | 36,48 | 36,48 | -8.300 | -8.300 | 2 |
| M2s_1 s81 | 36 | 36,48 | 36,48 | -9.601 | -9.601 | 2 |
| M2s_1 s82 | 48 | 36,48 | 36,48 | -1.553 | -1.553 | 1 |
| M2s_1 s83 | 36,48 | 36,48 | 36,48 | -8.161 | -8.161 | 2 |

For example, in A2p_1 s82 the selected tree has 28 optional lines and the previous leader has
27. The latter lacks three groups of the selected tree and introduces two. With its
score higher by at most 16.508, it gives $c_G\le16.508-2\beta<1.881$. In M2p_0 s82
the two replacements cost at most 5.02795 and 10.46495. Using both yields
$c_G\le10.46495-2\beta<-4.162$ for either group. A negative entry says the guaranteed
score can fall below the reported score. It does not exhibit an improving tree.

### One more feasible rival and the effect of changing the score scale

The largest entry in the table can be reduced using one extra record. In A2p_1 s82
the last climb logged node sizes 13, 15, 8, 10 and 6. The first two are flips. The
8-child insertion at the 24-meter line gave a feasible score of 5559.3927. Any
union added at this node is strictly inside the 24-meter line. The selected tree
has three groups missing from the previous leader. The groups of three and 22 cross
that line and the group of 31 is disjoint. All $2^8-8-2=246$ legal unions therefore
leave all three groups out. The resulting tree has 28 optional lines, including
three absent from the selected tree. Hence the
upper bound for that row becomes

$$
 5559.3927-5540.010+0.00055-3\beta = 19.38325-3\beta < -2.558 .
$$

The highest remaining bound is A1_0 s83 at $8.50025-\beta<1.540$.
To test sensitivity, retain the selected trees, witnesses and omissions in each row.
Multiply the variance by $c$ and use charge $\beta'$. The quantity $w_C$ compares
residuals alone, so its upper bound scales by $1/c$. With $d$ groups in the row
and $t$ their largest original $w_C$, the new bound is $t/c-d\beta'$.
Every row has $t>0$. Over $0.90\le c\le1.12$ and
$-1.20\le\beta'-\beta\le0.85$ jointly, the maximum occurs at $c=0.90$ and
$\beta'=\beta-1.20$. It is below 3.684 for all 25 lines under all six rules,
still below the margin. This checks the bound for fixed trees and scores rescaled
as specified. Changing both parameters can alter the actual choices.

### A comparison that charges for new lines

If a rival adds $u$ groups outside $\mathcal G(T)$, its score is at least
$L_G+\beta u$. Let $B_q$ be a valid lower bound on all trees omitting $G$ that add
fewer than $q$ groups. Combining the two cases gives
$H(F)\ge\min\{B_q,L_G+\beta q\}$ for every tree omitting $G$.
Reaching 4.6 therefore requires $c_G+\beta q\ge4.6$. Take the smallest nonnegative
integer meeting this condition. The counts are six lines requiring at least $q=1$
and 19 requiring at least $q=2$. On the latter 19 the largest $c_G+\beta$ is below
3.152. With the same fixed trees and joint changes of scale as above, applying
the test to $t/c-(d-1)\beta'$ still requires at least $q=2$ for 14 of the 25
lines under B and D and 15 under the other four rules. The actual value of $L_G$
could require a larger $q$.

For $q=1$ the restricted solve may delete any subset of the reported lines. For
$q=2$ one further solve allows one new line and any deletions. Appendix B gives the
binary selection constraints. This partition and the table are mathematical checks
of the proposed bound. The additional solves have not been run. The original 25
local certificates and the upper counts of 26, 27 and 27 concern different tests.

### All outcomes between the two registered margins

At any common margin $0\le t\le4.6$ each case gives its A or B tree. This follows from the single
breakpoint per case. Every false cabinet line therefore has a witness in the table above and the
wrong-certificate count is zero throughout. The case-by-case equality of the true certificates
under A and B proves that the same 25 survive across this whole interval under the report's convention.

| Returns to the leader | Kept | Right paths | Right behind cabinets | Exact cabinet lines | Extra groups | Exact trees | Correct certificates |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 2964 | 2864 | 1535 | 57 | 5 | 42 | 25 |
| 1 | 2965 | 2901 | 1572 | 58 | 4 | 43 | 25 |
| 2 | 2964 | 2870 | 1541 | 57 | 5 | 42 | 25 |
| 3 | 2965 | 2873 | 1544 | 57 | 4 | 43 | 25 |
| 4 | 2962 | 2867 | 1538 | 57 | 5 | 42 | 25 |
| 5 | 2961 | 2836 | 1507 | 56 | 6 | 41 | 25 |
| 6 | 2960 | 2799 | 1470 | 55 | 7 | 40 | 25 |
| 7 | 2959 | 2763 | 1434 | 54 | 8 | 39 | 25 |
| 8 | 2967 | 2760 | 1431 | 53 | 8 | 39 | 25 |
| 9 | 2962 | 2703 | 1378 | 51 | 10 | 38 | 25 |

The first column counts breakpoints already reached in the nine-case table, including equality.
The 2,967 maximum lies between the eighth and ninth breakpoints, about $[3.356372,4.022252)$. Only
two rows survive comparison by meters kept and right paths together. The first return gives
2,965 and 2,901, the eighth gives 2,967 and 2,760. Every other row is at least matched in both
counts and strictly exceeded in one. VAS at 2,968 and 2,769 exceeds the eighth row in both. Its
trade-off with the first row is three additional meters kept for 132 fewer correct paths. This is
a description of these data. The planned choice remains between zero and 4.6.

### Consequences for the registered comparisons

XD at $5+1$ has the same 48 final meter trees as VAS in these archives, on separately generated days.
Against its own $6+0$ (VA), B has 14 better, 3 worse and 31 tied cases, a net 24 meters. XD against
its own $6+0$ has 14 better, 1 worse and 33 ties, a net 30 meters. The difference in losses is already
two cases, the full allowance in the recorded comparison.
On these 48 cases the archived comparison with XD passes for B and D and fails for A and C.

For the pooled 96-case decision, the first 48 contribute $+2$ meters, $+3$ wins minus losses,
$+6$ cabinet lines and zero difference in wrong certificates for B against A. Therefore seeds 84–86
must contribute at least $-2$ meters, at least $-3$ wins minus losses, at least $-6$ cabinet lines
and no increase in wrong certificates. These conditions are jointly necessary and sufficient for the
first decision in the recorded plan, conditional on the first counts. The root candidate contributes
zero in both A versus C and B versus D on 81–83. It must therefore earn a strictly positive net meter
gain on 84–86 without increasing wrong certificates at the chosen margin. Comparison with XD is separate.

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
- The direct check uses `phaseP/rules_s8183.json` and `phaseP/DAY_END_RULES_s8183.md` at
  `1302e23b`. Match by feeder name, compare `trees`, `final`, `meas`, `outcomes`, `logged_certs`
  and `breakpoints`. The run used `5c98c385`. The report used `5adcc024`. The largest displayed
  `err_new` and `err_prev` are each 0.0005. All 48 entries have `load=false` and `polish_L=0`.
  For the closest crossings under rescoring use the six-decimal gains. In M2p_1 s83 subtracting
  the two rounded scores gives 3.357, while rounding the actual difference to three decimals gives 3.356.
- True supports come from the same 48 feeder names in `phaseO/o_6d_XD_s81.jsonl` and
  `phaseO/o_6d_XD_s8283.jsonl`. Match `feeder.name` to the VAS row. Following `main_cases.Case.truth`,
  number the children in `feeder.kids` consecutively from meter zero. A child with entries $(a,b)$
  has $a+b$ meters and a nested group of its first $a$ meters. Include all such groups of size at
  least two, the children of size at least two and each `roots[].line`. No row has a hidden load
  or a separate cabinet partition. The true set so obtained agrees with all 40 logged exact VAS
  trees across the eight layouts. It reproduces the F1 score at each of the 48 starts and ends.
  For the passive comparison take `arms.VA.tree` and `arms.XD.tree` in the same files. XD at
  $5+1$ comes from `phaseO/o_x5_XD_s81.jsonl` and `phaseO/o_x5_XD_s8283.jsonl`.
- The day-end questions use `targets.end` and the last nonempty `hourly[].toward`, with indices
  from `probe_cert.questions` and `alternatives` at `857dd2f3`. Sort supports and children by
  size, breaking ties lexicographically. A `flip j` toggles child $j$ after flattening the line.
  The saved starts at `49e9c13f` and day outcomes carry no `load` result. Both use $p_s=2$.
  For the direct comparison check that the saved question leader, climbed tree and $T_0$ agree.
  The 0.01 rounding of a question gap is too small to affect any of the listed strict comparisons.
- This derivation uses only existing trees, scores, statuses and bounds. To check it, use each row's
  `splits.1.days[0].end_trace`. Take $T_0,T_R,T_N$ from `prev.before`, `prev.after_finish` and `new.final`.
  Here `prev.after_finish` agrees with `prev.final` and $T_L=T_0$. Use `prev.H` for the unchanged leaders
  and the first table for the five changed leaders. Use `new.H` for the fresh tree, `prev.root_swap.gain`
  and `max_gain` for $g$ and $g^{\rm up}$. Read $b$ and the absolute gap from the unique `prev_root_swap`
  node in `solve_log`. The direct check $H(T_0)-b$ and $d+g^{\rm up}-g$ agree within 0.001.
- To recover the earlier solves, use the code at `857dd2f3`. In `probe_cert.probing_day`
  the log starts afresh before `day_end`. In the last `climb` round, `questions` calls
  `node_label` for each cabinet line in canonical order, then `new_lines` for nodes with
  at least five children. Reconstruct these child counts from `targets.climbed`. Match
  this **suffix** of the `other` solves just before `first_tree`. All 48 size sequences
  agree. Three logs include earlier rounds. On each of the 36 matches, removing the
  selected line reproduces the retained family of `prev_root_swap`. The only excluded
  union in `node_label` is $L$.
- For the 12 other days, `new.before` equals $T_0$ with 16 root children. The final
  pass must have a log entry. An unlogged pass would start with at most nine children
  at every node, or generation would log a solve. An addition would trigger a logged
  reselection. A swap at a junction with at most nine exposed children cannot create a
  16-child node. The last pass index is 0 on seven days and 1 on five, below the last
  allowed index 7. The stop is therefore an unchanged pass. All accepted edits within
  it strictly decrease $H$, so none occurred. As in `search.node_swap` sort lines by
  decreasing cardinality and then lexicographically. Keep exposed widths above nine.
  All 13 widths match the log on each day. The root line chosen by `node_ladder.question`
  is the lexicographically last among the largest. Its solve is fourth, with 18 children.
- For the five original score differences match `targets.end` to $T_R$. In table order
  the labels are `L27 meter 61` twice, `L17 meter 27` twice and `L27 flip 9`. The first
  four labels specify the meter. Enumerating destinations across the indicated line as
  in `node_probe2.meter_options` gives 11, 11, 6 and 13 distinct trees. Exactly one per
  case reproduces the logged changes in meters kept and right paths, and it equals $T_R$.
  The flip directly specifies the returned four-meter change. The truth is used only to
  identify these archived questions. Computing a bound online requires just the fitted
  scores and a matching lower bound.
- To count legal changes, if $L$ uses $j$ of $c$ children, its one-child changes number
  $j\,\mathbf 1\{j>2\}+(c-j)\,\mathbf 1\{j<c-1\}$. For the meter counts use the union and symmetric
  difference of `prev.root_swap.taken_out` and `prev.root_swap.line`. The restriction convention is
  in `ptid/method/mast.py`.
