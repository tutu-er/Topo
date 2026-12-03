"""Open question 1 (EXPERIMENTS.md): can M2p_1 s81 leave the compromise by one-line moves, and can probing make it?
The user's pattern (2026-12-03): truth {1,2,3}, {4,5,6}; found {2,3,4}, then {5,6}; swap {2,3,4} to {2,3}; swap {5,6} to
{4,5,6}. On the real case, from the truth less both cabinet lines (T0) with the compromise X that the root's node MIQP
returns:
  1. H (score units, relative to the truth) after each step of that path, for both ways round: X's part in one cabinet
     plays {2,3}, the other cabinet's part outside X plays {5,6}, that whole cabinet {4,5,6}. A one-line move is taken
     only when it lowers H (an added line at the root also pays the wide-node price);
  2. probing: on the first 7 days' model, the evidence that each hour of day 8 gives between the trap (T0 + X) and its
     rivals (the truth; T0 with one cabinet line), passively and with the method's order for the hour (shortlist of 6,
     the day's caps), summed over the day.
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/m2p1_escape_check.py
"""
from types import SimpleNamespace

import numpy as np

from ptid.method import probe
from ptid.method.search import greedy_union, node_miqp, node_price
from ptid.method.sets import basis, canonical, children
from ptid.runs import main_cases as mc, node_probe, probe_cert as P
from ptid.runs.node_study import M, Simulator, model_of, score
from ptid.runs.probe_order_exact import shortlist_exact

f = mc.make_main("M2p", 81, 1, "dev")
n, true = f.n, canonical(f.truth()[0])
C31, C22 = sorted((tuple(C) for C in f.root_lines()), key=len, reverse=True)
T0 = [C for C in true if C not in (C31, C22)]
kids = children(canonical([*basis(n), *T0]), n)[tuple(range(n))]
m8 = model_of(Simulator(f).history())[0]
h0 = score(m8, true)
H = lambda T: score(m8, canonical(T))-h0
wide = node_price(m8, len(kids), .5)*m8.N/2
g = greedy_union(m8, T0, kids)
X, _, status = node_miqp(m8, T0, kids, 300., start={a for a, k in enumerate(kids) if g and set(k) <= set(g)} or None)
line = lambda S: tuple(sorted(S))
print(f"root of {len(kids)} children; X: {len(X)} meters (status {status}), {len(set(X) & set(C31))} in the 31-meter "
      f"cabinet, {len(set(X) & set(C22))} in the 22-meter one, {len(set(X) - set(C31) - set(C22))} elsewhere; "
      f"wide-node price {wide:.2f}", flush=True)
print(f"start T0 + X: H {H([*T0, X]):+.2f}   (T0 {H(T0):+.2f}; T0 + 31 {H([*T0, C31]):+.2f}; T0 + 22 {H([*T0, C22]):+.2f}; "
      f"truth 0)", flush=True)
for inside, outside in ((C31, C22), (C22, C31)):
    a, rest = line(set(X) & set(inside)), line(set(outside) - set(X))
    steps = [("T0 + X", [*T0, X])]
    if len(rest) >= 2:
        steps.append((f"add the {len(outside)}-meter cabinet's part outside X ({len(rest)} meters)", [*T0, X, rest]))
        steps.append((f"swap X to its part in the {len(inside)}-meter cabinet ({len(a)} meters)", [*T0, a, rest]))
        steps.append((f"swap that outside part to the whole {len(outside)}-meter cabinet", [*T0, a, outside]))
    else:
        steps.append((f"swap X to its part in the {len(inside)}-meter cabinet ({len(a)} meters)", [*T0, a]))
        steps.append((f"add the whole {len(outside)}-meter cabinet", [*T0, a, outside]))
    steps.append((f"swap the {len(a)}-meter part to the whole {len(inside)}-meter cabinet (the truth)", [*T0, inside, outside]))
    print(f"\npath with X's part in the {len(inside)}-meter cabinet as {{2,3}}:", flush=True)
    prev = None
    for label, T in steps:
        h = H(T)
        add = prev is not None and len(canonical(T)) > len(canonical(prev_T))
        note = "" if prev is None else (f"  step {h-prev:+.2f}" + (f" (+ wide price {wide:.2f})" if add else "")
                                         + ("  REJECTED: raises H" if h-prev+(wide if add else 0) > 0 else ""))
        print(f"  {label}: H {h:+.2f}{note}", flush=True)
        prev, prev_T = h, T

print("\nprobing day 8 on the first 7 days' model (evidence in score units):", flush=True)
data = Simulator(f).hours(0, f.hours-24)
m7 = model_of(data)[0]
up, down = node_probe.participants(f)
cap = P.order_cap(data, f)
mc.probe_settings((12, 2000, 30000, 20000), ())
lead_T = canonical([*T0, X])
rivals = {"truth": true, "T0 + 31": canonical([*T0, C31]), "T0 + 22": canonical([*T0, C22])}
h7 = {k: score(m7, T) for k, T in [("lead", lead_T), *rivals.items()]}
print("  7-day H against the trap: " + ", ".join(f"{k} {h7[k]-h7['lead']:+.2f}" for k in rivals), flush=True)
tot0, tot = {k: 0. for k in rivals}, {k: 0. for k in rivals}
cost = 0.
for hour in range(24):
    fc = dict(probe.forecast(data, data["P"], data["Q"], f.hours-24+hour), tan=P.ORDER_TAN)
    pred = {"lead": probe.prediction(m7, lead_T, fc), **{k: probe.prediction(m7, T, fc) for k, T in rivals.items()}}
    case = SimpleNamespace(model=m7, lead=pred["lead"], rivals={k: pred[k] for k in rivals}, forecast=fc, up=up,
                           down=down, max_total=cap, weight={},
                           now={k: dict(high=M-(h7[k]-h7["lead"]), kind="inside") for k in rivals})
    _, u, c = shortlist_exact(case, 2000.)
    cost += float(c)
    for k in rivals:
        d0, G, Sinv = probe.separation(pred["lead"], pred[k], m7.sigma2)
        tot0[k] += float(d0@Sinv@d0)/2
        tot[k] += float((d0+G@u)@Sinv@(d0+G@u))/2
for k in rivals:
    print(f"  trap against {k}: one passive day {tot0[k]:.1f}, one probing day {tot[k]:.1f}", flush=True)
print(f"  the day's orders cost {cost:.0f} CNY; one hour's cap {cap*mc.BASE_KW if hasattr(mc, 'BASE_KW') else cap:.1f}", flush=True)

# 3. The trap as "a line missing inside it" (the user, 2026-12-03): the node MIQP's best new line inside X (the probing
#    day's question "new at X"), X's part in each cabinet added inside X, then the swap of X for the other cabinet.
kx = children(canonical([*basis(n), *T0, X]), n)[X]
inside, _, st = node_miqp(m8, [*T0, X], kx, 300.)
print(f"\nnode X has {len(kx)} children (wide-node price {node_price(m8, len(kx), .5)*m8.N/2 if len(kx) > 9 else 0:.2f}); "
      f"its best new line ({st}): {len(inside)} meters, {len(set(inside) & set(C31))} in the 31-meter cabinet; "
      f"T0 + X + it {H([*T0, X, inside]):+.2f}", flush=True)
for part_of, other in ((C31, C22), (C22, C31)):
    a = line(set(X) & set(part_of))
    print(f"  add X's {len(a)} meters in the {len(part_of)}-meter cabinet inside X: {H([*T0, X, a]):+.2f}; swap X for the "
          f"{len(other)}-meter cabinet: {H([*T0, a, other]):+.2f}; then the whole cabinet: 0", flush=True)
