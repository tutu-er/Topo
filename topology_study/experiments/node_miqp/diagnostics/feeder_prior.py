"""E15: the structural prior measured on the EDP feeders (the user, 2026-12-06: "it is probably the line cost do not fit
these real cases; In our proposed method, there is a lambda with 1.96; We can add some similar prior knowledge here").

lambda = ln(1/a), a = (nodes with 3 or more children) / (two-child nodes), set from 84 reference feeders (paper,
Proposition "Structural penalty"). Here each EDP feeder below its transformer is reduced as the case note reduces 39_7
(loaded buses, junctions with two or more loaded branches) with the 1 milliohm drop (a shorter cable merges its node
into its parent), and a is counted twice: with the buses as leaves (the reference's junction count) and with the
meters as leaves (the trees Algorithm 1 searches). Also: line sizes and children per node. Calibration feeders: not
Stage M (reserved), not E15's seven; E15's seven shown apart. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/feeder_prior.py
"""
import collections
import math
import sys

sys.path.insert(0, "experiments/node_miqp/diagnostics")
import feeder_screen as S
from ptid.cases.edp import stage_m_transformers
adj, tx, at, _ = S.network()
reserved = stage_m_transformers()
e15 = {"39_7", "37_1", "47_1", "45_1", "37_4", "48_3", "48_4"}
def tree(head, lv, floor):
    parent, r_in, order = {head: lv}, {head: 0.}, [head]
    for u in order:
        for v, r, _ in adj[u]:
            if v not in parent and v != lv and v not in tx:
                parent[v], r_in[v] = u, r; order.append(v)
    kids = collections.defaultdict(list)
    for v in order[1:]: kids[parent[v]].append(v)
    down = {}
    for v in reversed(order): down[v] = at.get(v, 0) + sum(down[c] for c in kids[v])
    n = down[head]
    keep = {v for v in order if at.get(v) or sum(1 for c in kids[v] if down[c]) >= 2}
    # kept nodes with their cable to the nearest kept ancestor; merge those below `floor` (ohm) into the ancestor
    node_of = {head: head}
    for v in order[1:]:
        if v not in keep or not down[v]: continue
        r, u = r_in[v], parent[v]
        while u not in keep and u != head: r, u = r + r_in[u], parent[u]
        node_of[v] = (u, r)
    rep = {head: head}
    for v in order[1:]:
        if v in node_of:
            u, r = node_of[v]
            rep[v] = rep[u] if (r < floor or down[v] == n) else v
    line_kids, meters_at = collections.Counter(), collections.Counter()
    for v in order:
        if v in rep:
            meters_at[rep[v]] += at.get(v, 0)
            if v != head and rep[v] == v: line_kids[rep[node_of[v][0]]] += 1
    nodes = {rep[v] for v in rep}
    lines = [v for v in nodes if v != head and 1 < down[v] < n]
    return n, nodes, line_kids, meters_at, lines, down
for title, pick in (("calibration (not Stage M, not E15)", lambda t, h: t not in reserved and h not in e15),
                    ("E15's seven", lambda t, h: h in e15)):
    cA, cB, sizes, ws, nf, nm, nl = collections.Counter(), collections.Counter(), [], [], 0, 0, 0
    for lv, t in sorted(tx.items()):
        for head, _, name in adj[lv]:
            if head in tx or not name.lower().startswith("feeder") or not pick(t, head): continue
            n, nodes, lk, ma, lines, down = tree(head, lv, 1e-3)
            if n < 2: continue
            nf += 1; nm += n; nl += len(lines); sizes += [down[v] for v in lines]; ws += [ma[v] + lk[v] for v in nodes if ma[v] + lk[v] >= 2]
            for v in nodes:
                a = ma[v] + lk[v]                        # meters + child lines
                b = (1 if ma[v] else 0) + lk[v]          # the bus's meters as one leaf + child lines
                if a >= 2: cA[min(a, 3)] += 1
                if b >= 2: cB[min(b, 3)] += 1
    ratio = lambda c: max(c[3], .5) / max(c[2], 1)
    print(f"{title}: {nf} feeders, {nm} meters, {nl} lines (1 milliohm floor; {nl/nm:.3f} lines per meter)")
    print(f"   meters as leaves: nodes with 2 children {cA[2]}, 3+ {cA[3]}: a = {ratio(cA):.2f}, lambda = ln(1/a) = {math.log(1/ratio(cA)):.2f}")
    print(f"   buses as leaves:  nodes with 2 children {cB[2]}, 3+ {cB[3]}: a = {ratio(cB):.2f} (3+ counted at least 0.5), lambda = {math.log(1/ratio(cB)):.2f}")
    import numpy as np
    s = np.array(sizes); w = np.array(ws)
    print(f"   line sizes (meters below): median {np.median(s):.0f}, share with 2-4 meters {np.mean(s <= 4):.2f}, 5-9 {np.mean((s >= 5) & (s <= 9)):.2f}, 10+ {np.mean(s >= 10):.2f}")
    print(f"   children per node (meters + lines): median {np.median(w):.0f}, share above 9 (wide) {np.mean(w > 9):.2f}")
