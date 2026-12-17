"""For the cases where OPT's tree keeps fewer meters than D's: the true lines D has and OPT lacks, their size and the
number of children at their parent node in OPT's tree (W2 prices a node of 3-9 children, D only above 9)."""
import json, math, sys
from ptid.runs import main_cases as mc

def rows(p):
    return {json.loads(l)["feeder"]: json.loads(l) for l in open(p, encoding="utf-8") if l.strip()}

def children(tree, P, n):
    inside = [set(C) for C in tree if set(C) < P]
    top = [C for C in inside if not any(C < D for D in inside)]
    loose = P - set().union(*top) if top else P
    return len(top) + len(loose)

opt, d = rows(sys.argv[1]), rows(sys.argv[2])
pick = sys.argv[3]                      # start | day
for c in sorted(opt):
    get = (lambda r: r["splits"]["1"]["start"]["tree"]) if pick == "start" else (lambda r: r["splits"]["1"]["days"][0]["tree"])
    To, Td = get(opt[c]), get(d[c])
    _, _, _, layout, draw, _, seed = c.split("_")
    f = mc.make_main(layout, int(seed[1:]), int(draw), "dev")
    ko = f.n - mc.mast_metrics(To, f)["mast_distance"]; kd = f.n - mc.mast_metrics(Td, f)["mast_distance"]
    if ko == kd:
        continue
    true = {tuple(C) for C in f.truth()[0]}
    so, sd = {tuple(C) for C in To}, {tuple(C) for C in Td}
    roots = {tuple(rl) for rl in f.root_lines()}
    print(f"{layout}_{draw}: kept OPT {ko} / D {kd} of {f.n}")
    for L in sorted((true & sd) - so, key=len):
        par = [set(C) for C in To if set(L) < set(C)]
        P = min(par, key=len) if par else set(range(f.n))
        k = children(To, P, f.n)
        w = 0.5*math.log(2**k - k - 2) if k >= 3 else 0.
        print(f"   true line D has, OPT lacks: {len(L)} meters {'(cabinet)' if L in roots else ''} {list(L)[:6]}{'...' if len(L) > 6 else ''}; "
              f"parent in OPT's tree: {len(P)} meters, {k} children -> W2 price {w:.2f} H{' (D: none)' if k <= 9 else ''}")
    for L in sorted((so - true), key=len):
        print(f"   false line OPT has: {len(L)} meters {list(L)[:6]}{'...' if len(L) > 6 else ''}{' (D has it too)' if L in sd else ''}")
