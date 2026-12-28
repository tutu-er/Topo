"""Arms side by side on the same cases (2026-12-02: arm S, the revised Algorithm 1, against D, L and B on seed 81). Per
case and pooled by set (A: homes, M: microgrid PCCs): MAST accuracy first (the user, 2026-12-04: MAST accuracy is the
accuracy; 1 - the root-preserving MAST distance to the truth / meters, ptid.method.mast), meters with the right path, the
same behind cabinet lines, cabinet lines found / certified, F1, extra lines, minutes, and the stop reason; then the
steps (lines the passes added and the decided step dropped, true or false) and paired sign tests. An arm's tree that
crosses (not laminar: no network) is abandoned, listed and left out (the user, 2026-12-04). Run from topology_study:
    python -B experiments/node_miqp/diagnostics/arm_compare.py ROWS [ROWS ...] [--builders]   (rows of main_cases run;
                                                                    arms merged by feeder, a later file's arm wins)
--builders (2026-12-07, for E7's predictions 1, 4 and 5: SB and the builders beside the proposed tree): each builder's
tree in the rows (`builder_trees`) is one more arm, b:NAME, its cabinet lines found from the rows' `roots` (the builders
whose tree holds the line), its F1 and extra lines from `builder_f1` and `builder_extra`; and b:best by truth, per case
the builder whose tree keeps the most meters in the MAST (chosen with the truth: an upper bound, no method). Then the
cabinet lines found per layout (prediction 5).
"""
import sys
from collections import defaultdict
from statistics import median

from ptid.method.sets import laminar
from ptid.runs import main_cases as mc
from ptid.runs.node_study import read_rows

builders = "--builders" in sys.argv
short = lambda name: name.replace("main_edp_dev_", "").replace("main_edp_test_", "test_")
arms_of, feeders = defaultdict(dict), {}
for arg in [x for x in sys.argv[1:] if x != "--builders"]:     # ROWS or ROWS:SUFFIX (the file's arms renamed, e.g.
    path, _, suffix = arg.partition(":") if not arg[1:3] == ":\\" else (arg, "", "")     # S -> S_fix)
    if arg[1:3] == ":\\" and arg.count(":") > 1:
        path, suffix = arg.rsplit(":", 1)
    for r in read_rows(path):
        name = r["feeder"]["name"]
        feeders[name] = r["feeder"]
        arms_of[name].update({a+suffix: x for a, x in r["arms"].items()})
        if builders and "builder_trees" in r:
            f = mc.case_of(r["feeder"])
            bs = {f"b:{b}": dict(tree=t, found=[b in x["builders"] for x in r["roots"]], f1=r["builder_f1"][b],
                                 extra=[None]*r["builder_extra"][b]) for b, t in r["builder_trees"].items()}
            best = min(bs, key=lambda b: mc.mast_metrics(bs[b]["tree"], f)["mast_distance"])
            bs["b:best by truth"] = bs[best]
            arms_of[name].update(bs)
abandoned = sorted(f"{short(name)} {a}" for name, A in arms_of.items() for a, x in A.items()
                   if not laminar(x["tree"]))
for name, A in arms_of.items():             # a crossing tree is no network: abandoned, not scored
    for a in [a for a, x in A.items() if not laminar(x["tree"])]:
        del A[a]
names = {a for A in arms_of.values() for a in A}
order = [a for a in ("B", "L", "D", "S", "S2") if a in names]+sorted(names-{"B", "L", "D", "S", "S2"})


def measures(f, x):
    behind = sorted({i for rl in f.root_lines() for i in rl})
    right, n = mc.right_paths(x["tree"], f)
    rb, nb = mc.right_paths(x["tree"], f, behind)
    mast = mc.mast_metrics(x["tree"], f)["mast_distance"]
    cert = x.get("certified")
    return dict(right=right, n=n, rb=rb, nb=nb, kept=n-mast, mast=mast, found=sum(x["found"]), cabs=len(x["found"]),
                cert=None if cert is None else sum(cert), f1=x["f1"], extra=len(x["extra"]),
                minutes=x.get("seconds", 0)/60, stop=x.get("stop", ""), wrong_cert=x.get("extra_decided"))


tot = defaultdict(lambda: defaultdict(float))
print("| case | " + " | ".join(order) + " |")
print("| --- |" + " --- |"*len(order))
for name in sorted(feeders, key=lambda s: (s.split("_")[2][0], s)):
    f = mc.case_of(feeders[name])
    group = "M" if f.der else "A"
    cells = []
    for a in order:
        x = arms_of[name].get(a)
        if x is None:
            cells.append("-")
            continue
        m = measures(f, x)
        for k in ("right", "n", "rb", "nb", "kept", "found", "cabs", "f1", "extra", "minutes"):
            tot[group, a][k] += m[k]
            tot["all", a][k] += m[k]
        tot[group, a]["cases"] += 1
        tot["all", a]["cases"] += 1
        if m["cert"] is not None:
            tot[group, a]["cert"] += m["cert"]
            tot["all", a]["cert"] += m["cert"]
            tot[group, a]["has_cert"] = tot["all", a]["has_cert"] = 1
        stop = "" if not m["stop"] else (" stable" if m["stop"].startswith("stable") else " limit")
        cells.append(f"MAST {m['kept']}/{m['n']}, path {m['right']}, cab {m['found']}/{m['cabs']}"
                     + ("" if m["cert"] is None else f" c{m['cert']}") + f", x{m['extra']}, {m['minutes']:.0f}m{stop}")
    print(f"| {short(name)} | " + " | ".join(cells) + " |")

for group in ("A", "M", "all"):
    print(f"\n{group}: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | "
          "extra lines | mean minutes |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for a in order:
        t = tot[group, a]
        if not t["cases"]:
            continue
        cert = f"{t['cert']:.0f}" if t["has_cert"] else "-"
        print(f"| {a} | {100*t['kept']/t['n']:.1f}% | {100*t['right']/t['n']:.1f}% | {100*t['rb']/max(t['nb'], 1):.1f}% | {t['found']:.0f} / {cert} of "
              f"{t['cabs']:.0f} | {t['f1']/t['cases']:.3f} | {t['extra']:.0f} | {t['minutes']/t['cases']:.0f} |")

# The steps (E2's aims, 2026-12-03): the lines the passes added and the lines the decided step dropped, true or false
# against the truth; the first tree's minutes. Rows without passes (builders, SB) are skipped.
from ptid.method.sets import canonical  # noqa: E402

print("\nSteps: | arm | lines added by the passes (true / false) | dropped by the decided step (true / false) | "
      "extra lines | mean minutes of the first tree |")
print("| --- | ---: | ---: | ---: | ---: |")
for a in order:
    s = defaultdict(float)
    for name in feeders:
        x = arms_of[name].get(a)
        if x is None or "passes" not in x:
            continue
        truth = set(canonical(mc.case_of(feeders[name]).truth()[0]))
        added = {C for p in x["passes"] for C in canonical([tuple(C) for C in p.get("added", [])])}
        dropped = set(canonical([tuple(u["line"]) for u in x.get("undecided", [])]))
        s["at"] += len(added & truth); s["af"] += len(added-truth)
        s["dt"] += len(dropped & truth); s["df"] += len(dropped-truth)
        s["extra"] += len(x["extra"]); s["first"] += x.get("timing", {}).get("first_tree", 0)/60; s["cases"] += 1
    if s["cases"]:
        print(f"| {a} | {s['at']:.0f} / {s['af']:.0f} | {s['dt']:.0f} / {s['df']:.0f} | {s['extra']:.0f} | "
              f"{s['first']/s['cases']:.1f} |")

# Paired one-sided sign tests (prediction 1 of main_cases.PREDICTIONS): per evaluation that both arms ran, which arm
# keeps more meters in the MAST (MAST accuracy), finds more cabinet lines, and has more meters with the right path; ties
# are dropped; p = P(X >= wins | p = 1/2).
from math import comb  # noqa: E402

sign_p = lambda w, l: sum(comb(w+l, k) for k in range(w, w+l+1))/2**(w+l) if w+l else 1.
print("\nPaired sign tests (wins / losses / ties over the evaluations both arms ran; one-sided p for the first arm):")
print("| first arm | second arm | MAST accuracy | p | cabinet lines found | p | right paths | p |")
print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |")
for a in order:
    for b in order:
        if a == b:
            continue
        both = [n for n in feeders if a in arms_of[n] and b in arms_of[n]]
        if not both:
            continue
        cmp = {"kept": [0, 0, 0], "found": [0, 0, 0], "right": [0, 0, 0]}
        for n in both:
            f = mc.case_of(feeders[n])
            ma, mb = measures(f, arms_of[n][a]), measures(f, arms_of[n][b])
            for k in cmp:
                cmp[k][0 if ma[k] > mb[k] else 1 if ma[k] < mb[k] else 2] += 1
        if (cmp["kept"][0], cmp["found"][0]) > (cmp["kept"][1], cmp["found"][1]):   # each pair once, the arm that
            print(f"| {a} | {b} | " + " | ".join(                                     # wins more first
                f"{'/'.join(map(str, cmp[k]))} | {sign_p(*cmp[k][:2]):.3g}" for k in ("kept", "found", "right")) + " |")
if builders:                                # prediction 5: cabinet lines found per layout, each arm
    lay = sorted({n.split("_")[3] for n in feeders})
    print("\nCabinet lines found per layout (found of the layout's cabinet lines, pooled over its evaluations):")
    print("| arm | " + " | ".join(lay) + " |")
    print("| --- |" + " ---: |"*len(lay))
    for a in order:
        cells = []
        for L in lay:
            xs = [arms_of[n][a] for n in feeders if n.split("_")[3] == L and a in arms_of[n]]
            cells.append(f"{sum(map(sum, (x['found'] for x in xs)))} of {sum(len(x['found']) for x in xs)}"
                         if xs else "-")
        print(f"| {a} | " + " | ".join(cells) + " |")
# The solver (2026-12-11; the user: "remember to check how the solver working, whether they find the optimal or
# satisfying results"): each node MIQP's Gurobi status in the row's node_solves (2 proved within MIPGap 1e-4, 9 stopped
# by its time limit), the stopped ones' gap in H units as CF1 (solver_census.py: relative gap x N / 2, N = hours x
# meters, the objective ~1 crit unit), against m = 4.6 (a stopped solve that far from its bound is unproved at the
# margin of decision); the wide-node searches (miqp / greedy fallback / skipped); the first tree's minutes (its status
# is not in the rows; its limit is Settings.first_seconds). A proved node MIQP proves one step, not the tree: Algorithm 1
# is a search, so whether a better tree exists is error_census.py's question (data / margin / search), on the server.
M_DECIDE = 4.6


def solver_of(name, x):
    f = feeders[name]
    N = f.get("hours", 0)*f["n"]
    ns = x.get("node_solves", [])
    stopped = [g*N/2 for c, s, st_, g in ns if st_ == 9 and g is not None]
    return dict(n=len(ns), proved=sum(s[2] == 2 for s in ns), stopped=sum(s[2] == 9 for s in ns),
                far=sum(g >= M_DECIDE for g in stopped), gaps=stopped, first=x.get("timing", {}).get("first_tree", 0)/60,
                wide=x.get("wide_searches", {}))


solved = [a for a in order if any(arms_of[n].get(a, {}).get("node_solves") for n in feeders)]
if solved:
    print("\nSolver: | arm | trees | node MIQPs | proved (status 2) | stopped by the limit (9) | stopped with gap >= m "
          "in H units | gap of the stopped in H: median / max | trees with a stopped node MIQP | first tree minutes: "
          "mean / max | wide searches miqp / greedy / skipped |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | --- | --- |")
    for a in solved:
        S = [solver_of(n, arms_of[n][a]) for n in feeders if a in arms_of[n]]
        n_ = sum(s["n"] for s in S)
        g = sorted(x for s in S for x in s["gaps"])
        w = {k: sum(s["wide"].get(k, 0) for s in S) for k in ("miqp", "greedy", "skipped")}
        print(f"| {a} | {len(S)} | {n_} | {sum(s['proved'] for s in S)} ({100*sum(s['proved'] for s in S)/max(n_, 1):.1f}%) | "
              f"{sum(s['stopped'] for s in S)} | {sum(s['far'] for s in S)} | "
              + (f"{median(g):.0f} / {g[-1]:.0f}" if g else "-")
              + f" | {sum(s['stopped'] > 0 for s in S)} | {sum(s['first'] for s in S)/len(S):.1f} / "
              f"{max(s['first'] for s in S):.1f} | {w['miqp']} / {w['greedy']} / {w['skipped']} |")
    print("\nMAST accuracy by whether every node MIQP proved (wins / losses / ties of the first arm; 'proved' = no node "
          "MIQP stopped by its limit in either arm on that case):")
    print("| first arm | second arm | all proved | a stopped node MIQP in either arm |")
    print("| --- | --- | ---: | ---: |")
    for i, a in enumerate(solved):
        for b in solved[i+1:]:
            both = [n for n in feeders if a in arms_of[n] and b in arms_of[n]]
            cnt = {True: [0, 0, 0], False: [0, 0, 0]}
            for n in both:
                f = mc.case_of(feeders[n])
                ka, kb = measures(f, arms_of[n][a])["kept"], measures(f, arms_of[n][b])["kept"]
                proved = not (solver_of(n, arms_of[n][a])["stopped"] or solver_of(n, arms_of[n][b])["stopped"])
                cnt[proved][0 if ka > kb else 1 if ka < kb else 2] += 1
            if both:
                print(f"| {b} | {a} | " + " | ".join("/".join(map(str, (c[1], c[0], c[2]))) for c in (cnt[True], cnt[False]))
                      + " |")
print("\nAbandoned (a crossing tree; not a network): " + (", ".join(abandoned) or "none"))
