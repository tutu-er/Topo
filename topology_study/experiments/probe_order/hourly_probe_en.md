# Hourly procurement for multi-customer Probe

## Method description

At the start of each hour, the scheduler uses the measurements collected so far to update the current feeder topology and its competing alternatives. It forecasts how each fitted topology would respond to the available active-power adjustments. An adjustment provides evidence when the predicted voltage responses differ enough to be distinguished from measurement noise and parameter uncertainty. The N11 simulation chooses and applies the order within the current hour, then appends the resulting measurements for the next decision. [Hourly simulation loop](../../ptid/runs/node_probe2.py#L182)

Let \(x_{ia}\in\{0,1\}\) indicate whether the scheduler accepts offer \(a\) from customer \(i\). Each offer has a signed power adjustment \(p_{ia}\) and a positive cost \(c_{ia}\) for one hour. The joint order is \(u_i=\sum_a p_{ia}x_{ia}\) and its purchase cost is \(c(u)=\sum_{i,a}c_{ia}x_{ia}\). The scheduler seeks an order that maximizes predicted net information value.

\[
J(u)=\psi\,[V(u)-V(0)]-c(u).
\]

Here \(V(u)\) is the expected evidence across the remaining alternatives and \(V(0)\) is the expected evidence from passive observation in the same hour. The coefficient \(\psi\) expresses an evidence unit in monetary terms. For alternative \(j\), the remaining score gap to the decision threshold is \(\delta_j=m-e_j\), where \(e_j\) is its current score difference from the leading tree. The forecast separation is

\[
q_j(u)=(d_j+G_j u)^\top\Sigma_j^{-1}(d_j+G_j u),
\qquad
V(u)=\sum_j\kappa(\delta_j,q_j(u)).
\]

The vector \(d_j\) is the baseline voltage-prediction difference and \(G_j\) is the difference between the two fitted responses to active-power changes. The covariance \(\Sigma_j\) accounts for measurement noise and fitted-parameter uncertainty. Under the working forecast model, \(\kappa(\delta,q)=\mathbb{E}[\min(\delta,Z)]\) for \(Z\sim\mathcal N(q/2,q)\). Taking the expectation after applying the cap limits the credit to the evidence still needed for that alternative. The quadratic separation and the capped expectation give a nonlinear objective whose continuous relaxation is generally nonconcave.

A feasible nonzero order contains at most one offer per customer. It also satisfies the hourly customer limit, device headroom, hourly and remaining daily budgets, the aggregate absolute adjustment limit, the forecast transformer active-power limit, and the voltage band under the current tree and all active alternatives. The zero order is available with \(J(0)=0\).

## Source code

The following Python blocks reproduce the relevant functions from the repository. They use the constants, imports, and data structures of the linked modules. The examples at the end run directly from the study directory.

### Evidence and offer generation

`separation()` returns the baseline difference, the sensitivity difference, and the inverse covariance. `term()` uses \(m-e\) in the T0 formulation benchmarked here. The function also contains the existing T2 branch. [Evidence functions](../../ptid/method/probe.py#L59)

```python
def kappa(delta, q):
    """E min(delta, Z) for Z ~ N(q/2, q): the expected evidence (Lemma 4), counted up to delta."""
    if q <= 0.:
        return min(delta, 0.)
    s = math.sqrt(q)
    a = (q/2-delta)/s
    cdf, pdf = .5*(1+math.erf(a/math.sqrt(2))), math.exp(-a*a/2)/math.sqrt(2*math.pi)
    return q/2-(q/2-delta)*cdf-s*pdf


def separation(lead, rival, sigma2):
    """Eq. 13 for one target: q(u) = (d0 + G u)' Sinv (d0 + G u). Returns (d0, G, Sinv)."""
    Sigma = sigma2*np.eye(len(lead["s"]))+.5*lead["cov"]+.5*rival["cov"]
    return lead["s"]-rival["s"], lead["ds"]-rival["ds"], np.linalg.inv(Sigma)


def term(state, q, m, variant):
    """One target's share of J before psi: the evidence expected towards its decision."""
    e = state["high"]
    if variant == "T2" and state["kind"] == "nested":
        return kappa(m+e, q)/(1+math.exp(e))
    return kappa(m-e, q)
```

For each customer and direction, the implementation intersects the feasible voltage interval with device headroom, the budget, and the applicable forecast transformer limit. It then samples four equally spaced points above the lower bound, including the upper bound. [Offer generator](../../ptid/method/probe.py#L210)

```python
def feasible_ranges(model, lead, rivals, fc, up, down, budget, base_kw, ps):
    """Continuous intervals from the common offer, forecast, voltage and purchase limits."""
    for i in range(model.n):
        for sign, room, price in ((1., up[i], ps.price_up), (-1., down[i], ps.price_down)):
            low, high = band_interval([lead, *rivals.values()], i, sign, fc, model.sigma2, ps)
            high = min(high, room, budget/(base_kw*price), ps.transformer-fc["pcc"] if sign > 0 else math.inf)
            if high > low:
                yield i, sign, price, low, high


def feasible_blocks(model, lead, rivals, fc, up, down, budget, base_kw, ps):
    """The four one-hour offers at each feasible meter and sign."""
    for i, sign, price, low, high in feasible_ranges(model, lead, rivals, fc, up, down, budget, base_kw, ps):
        for k in range(1, ps.sizes+1):
            a = low+(high-low)*k/ps.sizes
            if a > 1e-12:
                yield i, sign*a, base_kw*price*a
```

### Sequential order construction

The greedy selector starts from zero and considers each unused customer's offers. For a candidate addition \(a\), it calculates the weighted marginal evidence value \(g(a\mid u)=\psi[V(u+a)-V(u)]\). A candidate is eligible if the enlarged order is feasible and \(g(a\mid u)>c(a)\). With `ratio=True`, the code ranks eligible additions by \(g(a\mid u)/c(a)\). With `ratio=False`, it ranks them by the enlarged order's \(J(u+a)\), equivalent at that step to the marginal net value \(g(a\mid u)-c(a)\). Each accepted addition changes the next round's marginal values. The original N11 `greedy12` uses `ratio=True` and a default limit of twelve customers. [Greedy implementation](../../ptid/runs/node_probe.py#L87) · [N11 hourly call](../../ptid/runs/node_probe2.py#L216)

```python
def band_ok(preds, u, fc, sigma2):
    """Every tree's predicted V0^2 - V^2 stays inside the voltage band (with z sigma_V of margin) under order u,
    and the PCC stays within the transformer rating."""
    sv = np.sqrt(sigma2)/2
    lo, hi = fc["v0sq"]-(PS.band[1]-PS.z*sv)**2, fc["v0sq"]-(PS.band[0]+PS.z*sv)**2
    if fc["pcc"]+u.sum() > PS.transformer:
        return False
    return all(np.all((t["y"]+t["dy"]@u >= lo) & (t["y"]+t["dy"]@u <= hi)) for t in preds)


def choose_order(model, lead, rivals, now, fc, up, down, budget, meters, ratio=False, max_total=None):
    """Eq. (15) over orders of at most `meters` participating homes in one hour, built greedily: the best one-home
    offer, then the home whose offer raises J most, while J rises. meters=1 is the draft's one-meter block.
    ratio=True ranks the offers by their expected evidence per CNY (psi * value gain / price) instead of by J, still
    adding a home only when its value gain exceeds its price: with the daily cap binding, ranking by J spends the cap in
    the first hours on the dearest offers. max_total (pu): the hour's orders together move at most this much power
    (None: no limit). Returns (J, u or None, cost, homes)."""
    seps = [(now[k], *probe.separation(lead, rivals[k], model.sigma2)) for k in rivals]
    value = lambda u: sum(probe.term(s, (d0+G@u)@S@(d0+G@u), M, PS.variant) for s, d0, G, S in seps)
    zero = np.zeros(model.n)
    passive = value(zero)
    offers = list(probe.feasible_blocks(model, lead, rivals, fc, up, down, budget, BASE_KW, PS))
    preds = [lead, *rivals.values()]
    u, cost, J, homes = zero.copy(), 0., 0., []
    for _ in range(meters):
        best, now_value = None, value(u)
        for i, a, c in offers:
            if i in homes or cost+c > budget+1e-9:
                continue
            if max_total is not None and np.abs(u).sum()+abs(a) > max_total+1e-12:
                continue
            v = u.copy()
            v[i] += a
            if not band_ok(preds, v, fc, model.sigma2):
                continue
            gain = PS.psi*(value(v)-now_value)
            Jv = PS.psi*(value(v)-passive)-(cost+c)
            if gain <= c or Jv <= J:
                continue
            rank = gain/c if ratio else Jv
            if best is None or rank > best[0]:
                best = (rank, Jv, i, a, c)
        if best is None:
            break
        _, J, i, a, c = best
        u[i] += a
        cost += c
        homes.append(int(i))
    return (J, u, cost, homes) if homes else (0., None, 0., [])
```

### Exact enumeration on the same discrete offer menu

For each customer, enumeration includes every generated offer and the option to purchase nothing. The implementation visits their Cartesian product in batches. It tests feasibility on each **complete** order, so it can find combinations that require two additions together to become worthwhile. The result is optimal over the generated discrete menu and the fixed hourly forecast. [Benchmark implementation](../../ptid/runs/probe_order_exact.py#L36)

```python
def expected_gain(delta, q):
    """Vector form of Eq. (15)'s per-rival term (T0), for a batch of orders."""
    q = np.maximum(q, 0.)
    s = np.sqrt(q)
    a = np.divide(q/2-delta, s, out=np.zeros_like(q), where=s > 0.)
    value = q/2-(q/2-delta)*ndtr(a)-s*np.exp(-a*a/2)/math.sqrt(2*math.pi)
    return np.where(s > 0., value, min(delta, 0.))


def menu(case, budget):
    ps = node_probe.PS
    groups = defaultdict(lambda: [(0., 0.)])
    for i, a, c in probe.feasible_blocks(case.model, case.lead, case.rivals, case.forecast,
                                         case.up, case.down, budget, BASE_KW, ps):
        groups[i].append((a, c))
    return groups


def predictions(case):
    ps = node_probe.PS
    sv = math.sqrt(case.model.sigma2)/2
    root = case.forecast["v0sq"]
    low, high = root-(ps.band[1]-ps.z*sv)**2, root-(ps.band[0]+ps.z*sv)**2
    trees = [case.lead, *case.rivals.values()]
    ys = np.concatenate([tree["y"] for tree in trees])
    dy = np.vstack([tree["dy"] for tree in trees])
    return low, high, ys, dy


def exact(case, budget):
    """Enumerate all complete orders. Include zero even when its voltage is outside the band."""
    groups = menu(case, budget)
    indices = list(groups)
    options = [np.asarray(groups[i]) for i in indices]
    dims = [len(a) for a in options]
    total = math.prod(dims)
    best, feasible_count = (0., np.zeros(case.model.n), 0.), 1
    if not indices:
        return (*best, total, feasible_count, len(indices))
    low, high, y, dy = predictions(case)
    ps = node_probe.PS
    terms = [(M-case.now[k]["high"], *probe.separation(case.lead, rival, case.model.sigma2))
             for k, rival in case.rivals.items()]
    for start in range(1, total, BATCH):
        keys = np.unravel_index(np.arange(start, min(start+BATCH, total)), dims)
        u = np.column_stack([a[key, 0] for a, key in zip(options, keys)])
        c = sum(a[key, 1] for a, key in zip(options, keys))
        allowed = ((c <= budget+1e-9)
                   & (np.abs(u).sum(1) <= case.max_total+1e-12)
                   & (np.count_nonzero(u, axis=1) <= HOMES)
                   & (case.forecast["pcc"]+u.sum(1) <= ps.transformer))
        u, c = u[allowed], c[allowed]
        v = y+u@dy[:, indices].T
        allowed = np.all((v >= low) & (v <= high), axis=1)
        u, c = u[allowed], c[allowed]
        feasible_count += len(u)
        if not len(u):
            continue
        value = -c
        for delta, d, G, W in terms:
            diff = d+u@G[:, indices].T
            q = np.sum((diff@W)*diff, axis=1)
            value += ps.psi*(expected_gain(delta, q)-probe.kappa(delta, float(d@W@d)))
        i = int(np.argmax(value))
        if value[i] > best[0]:
            full = np.zeros(case.model.n)
            full[indices] = u[i]
            best = float(value[i]), full, float(c[i])
    return (*best, total, feasible_count, len(indices))
```

## Running the examples

Run the following Python from the `topology_study` directory. The two individual offers are uneconomical in this example. Together they produce a positive predicted net value, so the exact solution buys both.

```python
from ptid.runs.probe_order_exact import compare, toy_case

case = toy_case([[0.07, 0.07], [0.0, 0.0]], [1.0, 1.0])
result = compare(case, budget=8.0, scalar=True)

for rule in ("exact", "ratio", "net"):
    row = result[rule]
    print(rule, round(row["net_cny"], 3), row["order_kw"])
```

```text
exact 1.861 {0: 1.0, 1: 1.0}
ratio 0.0 {}
net 0.0 {}
```

To reproduce the full study, save the new results to a separate JSON file.

```powershell
python -B -m ptid.runs.probe_order_exact --out probe_order_rerun.json
```

| Eligible customers | Combinations per problem | Exact median | Ratio greedy median | Net-value greedy median |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 729 | 4.3 ms | 8.5 ms | 9.7 ms |
| 5 | 59,049 | 19.6 ms | 13.1 ms | 12.6 ms |
| 6 | 531,441 | 100.3 ms | 16.0 ms | 15.6 ms |

The benchmark used 48 fixed hourly procurement problems from two AC-simulated feeders. Net-value greedy matched the exact objective in 28 cases with a mean relative gap of 5.60%. Ratio greedy matched in 17 cases with a mean relative gap of 13.36%. The comparison uses a shared forecast and offer menu at each hour. The archived N11 closed-loop results use ratio greedy. [Experiment protocol](README.md) · [Per-order results](results.json)
