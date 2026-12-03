"""M2p_1 (seed 81) has two cabinets side by side, of 31 and 22 meters. S's first tree on 8 days crosses no true line
(vote_pool.jsonl: 0 crossing, 0 of 2 cabinet lines blocked), yet its final tree holds a 32-meter line across both
cabinets (m2p1_check.txt). Is that line generation's single best line at the root when both cabinet lines are missing
(their compromise), while the best pair is the two cabinet lines? Draft Remark 1: lines that pay only together.
From the truth less both cabinet lines, at the root, on 8 days and on 7:
  - the best single new line (node_miqp, eq. 10) and H with it;
  - each cabinet line added alone;
  - the best two sibling lines in one solve (node_miqp_multi, lines=2) and H with them.
H is relative to the truth (half-BIC units); the wide-node price is in it for each line found at the root.
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/m2p1_sibling_check.py
"""
import time

from ptid.method.sets import basis, canonical, children
from ptid.method.search import node_miqp, node_miqp_multi, node_price
from ptid.runs import main_cases as mc
from ptid.runs.node_study import Simulator, model_of, score

f = mc.make_main("M2p", 81, 1, "dev")
n, true = f.n, canonical(f.truth()[0])
cabinets = [tuple(C) for C in f.root_lines()]
crosses = lambda A, B: bool(set(A) & set(B)) and not (set(A) <= set(B) or set(B) <= set(A))
T0 = [C for C in true if C not in cabinets]
family = canonical([*basis(n), *T0])
kids = children(family, n)[tuple(range(n))]
print(f"truth less the cabinet lines: {len(T0)} lines; the root has {len(kids)} children", flush=True)


def what(L):
    if L in cabinets:
        return f"the {len(L)}-meter cabinet line"
    cut = [len(C) for C in true if crosses(L, C)]
    return f"a {len(L)}-meter line" + (f" crossing true lines of {cut} meters" if cut else "")


for days, data in ((8, Simulator(f).history()), (7, Simulator(f).hours(0, f.hours-24))):
    model = model_of(data)[0]
    price = node_price(model, len(kids), .5)*model.N/2 if len(kids) > 9 else 0.
    h = lambda T: score(model, canonical(T))-score(model, true)
    print(f"\n{days} days: truth less the cabinet lines {h(T0):+.2f}; wide-node price per root line {price:.2f}", flush=True)
    for C in cabinets:
        print(f"  + the {len(C)}-meter cabinet line alone: {h([*T0, C])+price:+.2f}", flush=True)
    print(f"  + both cabinet lines: {h([*T0, *cabinets])+2*price:+.2f}", flush=True)
    t0 = time.time()
    line, _, status = node_miqp(model, T0, kids, 120.)
    print(f"  best single line (node MIQP, status {status}, {time.time()-t0:.0f} s): {what(line)}, "
          f"{h([*T0, line])+price:+.2f}", flush=True)
    t0 = time.time()
    lines, _, status, bound = node_miqp_multi(model, T0, kids, 300., lines=2, gamma=.5)
    print(f"  best pair (node MIQP, status {status}, {time.time()-t0:.0f} s): "
          f"{'; '.join(what(tuple(L)) for L in lines)}, {h([*T0, *map(tuple, lines)])+len(lines)*price:+.2f}", flush=True)
