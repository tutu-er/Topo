# The hourly order as an exact, certified MIQP (2026-11-29)

Code: `ptid/runs/probe_order_exact.py` (`kappa_bends`, `kappa_upper`, `order_miqp`), checks in
`ptid/tests/test_probe_order.py`, benchmark in `ptid/runs/probe_order_bench.py`.

## The hour's problem

Choose an order u (at most one offer per customer) to maximise

J(u) = psi sum_j [kappa(delta_j, q_j(u)) - kappa(delta_j, q_j(0))] - c(u),

where q_j(u) = (d_j + G_j u)' W_j (d_j + G_j u) is the expected separation from rival j, delta_j = M - (rival j's current
evidence gap) and kappa(delta, q) = E min(delta, Z), Z ~ N(q/2, q). The orders also satisfy the budget, the homes limit,
the 25% cap on the moved power, the transformer limit and every tree's voltage band.

## Lemma (shape of kappa)

kappa''(q) = phi(b) / (4 sqrt q) [1/q - (delta/q + 1/2)^2], b = (delta - q/2)/sqrt q.

The sign of the bracket is that of sqrt q - q/2 - delta. Its roots in s = sqrt q are 1 +- sqrt(1 - 2 delta), so:
1. for delta >= 1/2, kappa(delta, .) is concave on (0, inf) (max_q (sqrt q - q/2) = 1/2);
2. for 0 < delta < 1/2, kappa(delta, .) is concave on (0, q-], convex on [q-, q+] and concave on [q+, inf), with
   q+- = (1 +- sqrt(1 - 2 delta))^2.

At q = 0, kappa = 0 with slope 1/2, and kappa <= min(delta, q/2) everywhere.

## Formulation

The offers become binaries, and each q_j is a quadratic in them. Each evidence term is bounded above by a function
that is exact at chosen touch points:
- delta >= 1/2: tangents of kappa (all valid by part 1), with q_j <= the quadratic;
- delta < 1/2: a piecewise-linear bound, made of tangents on the two concave pieces and chords on the convex piece
  (all valid by part 2), with q_j = the quadratic.

Gurobi maximises psi sum t_j - cost over the whole menu. Its bound is an upper bound on the true optimum; the order it
returns, rescored with kappa, is a lower bound. Each round adds every rival's q at the solution as a touch point, so the
bound equals the truth at that order. Since the orders are finite, the rounds end at a proven optimum (or the time
limit).

## Results

**First bound** (tangents of kappa(max(delta, 1/2), .), so loose for delta < 1/2), 96 AC hours
(`miqp_tangent_bound.json`):

| customers | problems | shortlist reaches optimum | MIQP reaches optimum | proven optimal (gap < 0.01%) | mean certified gap | median MIQP s |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 16 | 16 (exact) | 15 (exact) | 4 | 7.18% | 0.11 |
| 5 | 16 | 16 (exact) | 16 (exact) | 4 | 5.92% | 0.30 |
| 6 | 16 | 16 (exact) | 16 (exact) | 4 | 5.69% | 0.61 |
| 8 | 16 | 16 (exact) | 16 (exact) | 4 | 5.69% | 1.84 |
| 12 | 16 | 16 (best found) | 16 (best found) | 2 | 13.22% | 18.68 |
| 20 | 16 | 15 (best found) | 15 (best found) | 0 | 26.73% | 20.68 |

In one 20-customer hour the MIQP beat the shortlist (1,334 against 1,284).

**Where the gap came from.** In four diagnosed hours the whole gap came from rivals with delta < 1/2 (nearly decided
rivals, evidence gap above 4.1). The first hour's gap was 86.3, all of it theirs.

**Bend-aware bound** (part 2), the same four hours: gap 0.0, 0.2, 0.0 and 0.1 (at most 0.01%), all proven optimal,
with the same orders. The full rerun of the 96 hours is pending (CPU time).
