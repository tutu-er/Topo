# An exact mixed-integer convex formulation for hourly Probe procurement

The hourly Probe scheduler buys power adjustments from households to distinguish between competing feeder topologies. Its original objective is generally nonconcave in the adjustment powers. When each household offers a finite set of power levels, we can write the same procurement problem as a **mixed-integer convex optimization problem**. Every executable order keeps its original score. Allowing fractional choices then gives an upper bound on what any order could achieve.

## The hourly objective

Fix the forecast, the competing topologies and the available offers at the start of one hour. Let $u_i$ be household $i$'s signed power adjustment. For competing topology $j$, write $z_j(u)=b_j+A_j u$ for its voltage-prediction difference from the leading topology, scaled by the inverse square root of the forecast error covariance. Thus $b_j$ is the difference under passive observation, and $A_j$ describes how the order changes that difference. The implementation computes the squared length of this vector using the inverse covariance directly. [Voltage separation and evidence score](../../ptid/method/probe.py#L59)

In these standardized units, write the expected evidence for one competitor as

$$
g_\delta(z)=\mathbb E\!\left[\min\!\left\{\delta,\tfrac12\lVert z\rVert^2+\xi^\top z\right\}\right],
\qquad \xi\sim\mathcal N(0,I).
$$

The cap $\delta$ is the evidence still needed to reach the decision threshold. This expression reproduces the existing score because $\xi^\top z$ has mean zero and variance $\lVert z\rVert^2$. Let $V(u)=\sum_j g_{\delta_j}(z_j(u))$. The scheduler maximizes $J=\psi[V(u)-V(0)]-C$, where $\psi>0$ is the monetary value assigned to one evidence unit and $C$ is the purchase cost. [Hourly procurement model and constraints](hourly_probe_en.md)

## Why the reformulation works

**First, subtract a quadratic to obtain a concave function.** For a single competitor,

$$
g_\delta(z)-\tfrac12\lVert z\rVert^2
=\mathbb E\!\left[\min\!\left\{\delta-\tfrac12\lVert z\rVert^2,\ \xi^\top z\right\}\right].
$$

For each realization of $\xi$, the first term inside the minimum is concave and the second is linear. Their pointwise minimum is concave, and taking its expectation preserves concavity. For the sum over competitors, choose

$$
L=\lambda_{\max}\!\left(\sum_j A_j^\top A_j\right),
\qquad H(u)=V(u)-\tfrac L2\lVert u\rVert^2.
$$

Then $H$ is concave. The largest eigenvalue ensures that $L\lVert h\rVert^2\ge\sum_j\lVert A_jh\rVert^2$ in every adjustment direction $h$. The hourly sensitivities therefore determine $L$ directly.

**Next, add the quadratic back using the offer choices.** Let $x_{ia}$ select offer $a$ from household $i$, with power $p_{ia}$ and cost $c_{ia}$. Include a zero-power, zero-cost offer and choose exactly one offer per household. Then $u_i=\sum_a p_{ia}x_{ia}$. For every binary selection,

$$
u_i^2=\sum_a p_{ia}^2x_{ia}.
$$

Both sides equal the square of the selected power level. The reformulated net value is therefore

$$
\widetilde J(x)=
\psi\left[H(u)+\tfrac L2\sum_{i,a}p_{ia}^2x_{ia}-V(0)\right]
-\sum_{i,a}c_{ia}x_{ia}.
$$

This objective is concave in $x$ because $u$ is linear in $x$ and the remaining terms are linear or constant. On every executable order, $\widetilde J(x)=J$. The budget, household-count, total-power, transformer and voltage constraints keep their existing meanings. The binary offer choices make this a **mixed-integer** problem.

## Why a continuous solution can be too optimistic

Consider one household offering $-1$, $0$ or $+1$ kW. For illustration, take $z(u)=u$, $\delta=1/2$, $\psi=1$ and zero purchase cost. Then $L=1$ and $V(0)=0$.

| Offer selection | Net power $u$ | $u^2$ | Weighted sum of squared offers | Reformulated net value |
| --- | ---: | ---: | ---: | ---: |
| Choose zero | 0 | 0 | 0 | 0 |
| Choose either signed offer in full | $\pm1$ | 1 | 1 | $0.5-1/\sqrt{2\pi}\approx 0.101$ |
| Assign half to each signed offer | 0 | 0 | 1 | $0.5$ |

The best executable order scores about **0.101**. The fractional row has the same net power as the zero order, yet the linear term credits it with half of each squared offer. It scores **0.5** in the relaxation. This gap explains why solving the continuous problem once can leave an integer decision unresolved.

## How to certify an order

An **outer-approximation** solver can use the concavity of $H$ to place a linear upper bound on it. Each such bound is valid everywhere and touches $H$ at the order where it was computed.

1. Use a mixed-integer linear model with the offer constraints and the current upper bounds to propose a complete order. The evidence caps provide an initial bound $V(u)\le\sum_j\delta_j$.
2. Score that order with the original evidence function. Keep the best feasible net value $B$, including the zero-order fallback. Add a supporting plane for $H$ at the evaluated order.
3. Stop when the global upper bound $U$ on net value, including the fallback, satisfies $U-B\le\varepsilon$. No feasible order in that hour's menu can improve the predicted net value by more than $\varepsilon$.

With exact master solves, each evaluated order receives its exact score in the upper model, so a finite menu gives finite termination. The guarantee concerns the frozen hourly forecast and the generated offers.

The repository also implements a certified order solver that bounds each competitor's evidence as a function of its squared separation. The formulation derived here would instead add a supporting plane for the aggregate function $H$ in the household powers. Its runtime remains to be tested against the existing solver. [Implemented order solver](../../ptid/runs/probe_order_exact.py#L270) · [Formulation and benchmark results](ORDER_MIQP.md)
