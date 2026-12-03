"""M2p_1, 8 days, from the truth less both cabinet lines (m2p1_sibling_check.txt): a cold two-line node MIQP at the
root returned a poor pair in 300 s. Does it find the two cabinet lines when it starts from the best single line X
split in two: the best line A inside X (node MIQP at X's node, X added) and X less A?
H is relative to the truth, with the wide-node price of each line found at the root (half-BIC units).
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/m2p1_pair_start_check.py
"""
import time

from ptid.method.search import greedy_union, node_miqp, node_miqp_multi, node_price
from ptid.method.sets import basis, canonical, children
from ptid.runs import main_cases as mc
from ptid.runs.node_study import Simulator, model_of, score

f = mc.make_main("M2p", 81, 1, "dev")
n, true = f.n, canonical(f.truth()[0])
cabinets = [tuple(C) for C in f.root_lines()]
crosses = lambda A, B: bool(set(A) & set(B)) and not (set(A) <= set(B) or set(B) <= set(A))
T0 = [C for C in true if C not in cabinets]
kids = children(canonical([*basis(n), *T0]), n)[tuple(range(n))]
model = model_of(Simulator(f).history())[0]
price = node_price(model, len(kids), .5)*model.N/2
h = lambda T, k: score(model, canonical(T))-score(model, true)+k*price


def what(L):
    if L in cabinets:
        return f"the {len(L)}-meter cabinet line"
    cut = [len(C) for C in true if crosses(L, C)]
    return f"a {len(L)}-meter line" + (f" crossing true lines of {cut} meters" if cut else "")


idx = lambda L: {a for a, kid in enumerate(kids) if set(kid) <= set(L)}
g = greedy_union(model, T0, kids)
t0 = time.time()
X, _, status = node_miqp(model, T0, kids, 60., start=idx(g) if g else None)
print(f"best single line X (60 s from the greedy union, status {status}, {time.time()-t0:.0f} s): {what(X)}, "
      f"{h([*T0, X], 1):+.2f}", flush=True)
kx = children(canonical([*basis(n), *T0, X]), n)[X]
A, _, status = node_miqp(model, [*T0, X], kx, 60.) if len(kx) > 9 else (None, None, None)
if A is None:                                   # X's node is narrow: its best union by enumeration
    from ptid.method.model import Fitter
    from ptid.method.search import unions
    cand = [U for U in unions(kx)]
    fit = Fitter(model, [*canonical([*basis(n), *T0, X]), *cand])
    A = min(cand, key=lambda U: fit.crit([*T0, X, U]))
B = tuple(sorted(set(X)-set(A)))
print(f"best line A inside X ({len(kx)} children): {what(A)}; X less A: {what(B)}; the pair {{A, X less A}} "
      f"{h([*T0, A, B], 2):+.2f}", flush=True)
for secs in (60., 120.):
    t0 = time.time()
    found, _, status, bound = node_miqp_multi(model, T0, kids, secs, lines=2, gamma=.5, start=[idx(A), idx(B)])
    print(f"two-line node MIQP from {{A, X less A}} ({secs:.0f} s, status {status}, {time.time()-t0:.0f} s): "
          f"{'; '.join(what(tuple(L)) for L in found)}, {h([*T0, *map(tuple, found)], len(found)):+.2f}", flush=True)
t0 = time.time()
found, _, status, bound = node_miqp_multi(model, T0, kids, 60., lines=2, gamma=.5, start=[idx(X)])
print(f"two-line node MIQP from {{X}} (60 s, status {status}, {time.time()-t0:.0f} s): "
      f"{'; '.join(what(tuple(L)) for L in found)}, {h([*T0, *map(tuple, found)], len(found)):+.2f}", flush=True)
