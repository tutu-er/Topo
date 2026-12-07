"""Why does the search stop short? (the user, 2026-12-07: "Why there is "Search failure", check if our proposed method
lack the comprehensiveness of searching?") Offline, on E7's trees that the error census (error_census.py) put in the
class "search" (the truth scores better, dH > 0, and a missing line that helps was not dropped by the decided step or
prune). The method, its rows and E7's result are unchanged; nothing here may tune the frozen method.

Algorithm 1's moves (identify.passes, X240): line generation adds one line at a time, a union of a node's current
children (enumerated up to K = 9 children, the node MIQP beyond, 240 s); the selection (the tree MIQP over the pass's
lines and the added ones); the one-line swap at a line's own node; then the end steps (root swap, one-meter polish,
prune, decided step). A line that crosses a line of the tree can never be generated while that line stands.

Per tree X (the found tree) against the truth T, on the model it was made from (the meters as run):
  decided: the truth after the decided step (node_probe2.decided: lines whose removal raises H by less than m dropped
           one at a time), which is what a perfect search would deliver; MAST of X and of it against the truth, X
           against it, and H(X) - H(it);
  priced:  H(X) - H(T) with each line at a node of c > K children charged the wide-node price 0.5 ln(2^c - c - 2)
           (c counted in the tree without that line); a rough total, not the price line generation sees at X;
  scan:    line generation at X once more with a long node MIQP limit (LONG s, not 240): the best single addition
           (H units, after its price) and whether every node was proved: is X stable because of the time limit?
  swap:    one pass of the one-line swap at X, same limit;
  compound: local search over the lines of X and T together from X (identify.local_search: remove one line, or add
           one and remove the lines it crosses): does one such move at a time reach T when T's lines are candidates?
  exact:   the tree MIQP over the lines of X and T (warm from X): is T the best tree those lines make?
  pair:    the pair swap (search.pair_swap, dropped in E3) at X, same limit;
  swapx:   the one-line swap tried on X's wrong lines only (the other lines kept), same limit, and the MAST of the
           decided tree after it;
  swappre: the same on the tree before the decided step and prune (X with its undecided and pruned lines back): does
           the swap pay there too, where the passes ran?
  pairx:   the pair swap's step on each wrong line of X: out, and up to two lines in at its parent (one two-line node
           MIQP started from it), same limit; each wrong line's best replacement and its gain.
Run from topology_study (PYTHONPATH set):
    python -B experiments/node_miqp/diagnostics/search_check.py OUT WORKERS PARTS CENSUS ROWS [ROWS ...]
    python -B experiments/node_miqp/diagnostics/search_check.py --summary OUT [OUT ...]
PARTS: comma list of decided,priced,compound,exact,scan,swapx,swappre,pairx,swap,pair. Rows already in OUT for the same (file, case, tree, part
set) are skipped.
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
import json
import math
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

LONG = 960.          # node MIQP limit here: 4 x X240's 240 s (E3: root solves of 20-24 children prove in 3.5-14 min)
EXACT = 600.         # tree MIQP limit over the lines of X and T
K, GAMMA = 9, .5


def priced(model, tree):
    """H plus each wide-node line's price (score units)."""
    from ptid.method.sets import basis, canonical, children, lines_of
    from ptid.runs.node_study import score
    leaves = model.leaves
    tree = lines_of(tree, leaves)
    h = score(model, tree)
    for C in tree:
        fam = canonical([*basis(leaves), *[D for D in tree if D != C]])
        parent = min((v for v in fam if set(C) < set(v)), key=len)
        c = len(children(fam, leaves)[parent])
        if c > K:
            h += GAMMA*math.log(2**c-c-2)
    return h


def on_meters(tree, n):
    return {C for C in (tuple(sorted(i for i in D if i < n)) for D in tree) if 2 <= len(C) < n}


def check(f, model, X, parts, pre=()):
    from ptid.method import search
    from ptid.method.identify import local_search
    from ptid.method.miqp import tree_miqp
    from ptid.method.model import Fitter
    from ptid.method.sets import canonical, crossing_map, lines_of
    from ptid.runs.node_probe2 import on_leaves
    from ptid.runs.node_study import score
    n, leaves, half = f.n, model.leaves, model.N/2
    Tm = on_meters(canonical(f.truth()[0]), n)
    X = lines_of(on_leaves(canonical(tuple(C) for C in X), model), leaves)
    T = lines_of(on_leaves(sorted(Tm), model), leaves)
    hX, hT = score(model, X), score(model, T)
    out = dict(dH=round(hX-hT, 2), lines_X=len(X), lines_T=len(T), missing=len(Tm-on_meters(X, n)),
               extra=len(on_meters(X, n)-Tm))
    if "priced" in parts:
        out["dH_priced"] = round(priced(model, X)-priced(model, T), 2)
    if "decided" in parts:                          # what a perfect search would deliver: the truth, decided at m
        from ptid.method import mast
        from ptid.runs.node_probe2 import decided
        Td, dropped = decided(model, T)
        Tdm, Xm = on_meters(Td, n), on_meters(X, n)
        out["decided"] = dict(dH=round(hX-score(model, Td), 2), dropped=len(dropped),
                              mast_X=mast.agreement(sorted(Xm), sorted(Tm), n)[0],
                              mast_Td=mast.agreement(sorted(Tdm), sorted(Tm), n)[0],
                              X_vs_Td=mast.agreement(sorted(Xm), sorted(Tdm), n)[0],
                              same=Xm == Tdm)
    if "compound" in parts or "exact" in parts:
        lines = lines_of([*X, *T], leaves)
        fitter, crosses = Fitter(model, lines), crossing_map(lines)
        if "compound" in parts:
            t = time.perf_counter()
            R, v = local_search(fitter, crosses, frozenset(X), math.inf)
            R = lines_of(R, leaves)
            out["compound"] = dict(dH=round(score(model, R)-hT, 2), reaches_truth=on_meters(R, n) == Tm,
                                   missing=len(Tm-on_meters(R, n)), extra=len(on_meters(R, n)-Tm),
                                   seconds=round(time.perf_counter()-t, 1))
        if "exact" in parts:
            r = tree_miqp(model, lines, EXACT, seed=7, warm=frozenset(X), known=fitter.crit(X),
                          tighten_at=fitter.crit(X))
            B = lines_of(r["family"], leaves) if r["family"] is not None else X
            out["exact"] = dict(dH=round(score(model, B)-hT, 2), is_truth=on_meters(B, n) == Tm,
                                missing=len(Tm-on_meters(B, n)), extra=len(on_meters(B, n)-Tm), status=r["status"],
                                bound_dH=None if r["bound"] is None else round(r["bound"]*half-hT, 2),
                                dH_priced=round(priced(model, B)-priced(model, T), 2))
    search.THREADS = 1
    if "scan" in parts:
        search.SOLVES.clear()
        t = time.perf_counter()
        best, info = search.best_addition(model, X, K, LONG, node_gamma=GAMMA, node_warm=True)
        out["scan"] = dict(gain=round(info["gain"]*half, 2), line=None if best is None else len(best),
                           line_true=best is not None and tuple(sorted(i for i in best if i < n)) in Tm,
                           certified=info["certified"], unproved=info["unproved"],
                           limit_hits=sum(s[2] == 9 for s in search.SOLVES), solves=len(search.SOLVES),
                           longest=max([s[1] for s in search.SOLVES], default=0.), seconds=round(time.perf_counter()-t))
    wrong = sorted((C for C in X if tuple(sorted(i for i in C if i < n)) not in Tm), key=lambda C: (-len(C), C))
    from ptid.method import mast
    from ptid.runs.node_probe2 import decided
    mast_of = lambda tree: mast.agreement(sorted(on_meters(tree, n)), sorted(Tm), n)[0]
    if "swappre" in parts:                          # the same swaps on the tree before the decided step and prune
        Xp = lines_of(on_leaves(canonical([*X, *(tuple(C) for C in pre)]), model), leaves)
        wrong_p = [C for C in Xp if tuple(sorted(i for i in C if i < n)) not in Tm]
        search.SOLVES.clear()
        t = time.perf_counter()
        Y, info = search.node_swap(model, Xp, K, LONG, keep=[C for C in Xp if C not in wrong_p])
        out["swappre"] = dict(readded=len(Xp)-len(X), rise=round(score(model, Xp)-hX, 2), wrong=len(wrong_p),
                              swaps=[dict(old=len(s["old"]), new=len(s["new"]), gain=round(s["gain"]*half, 2),
                                          new_true=tuple(sorted(i for i in s["new"] if i < n)) in Tm)
                                     for s in info["swaps"]],
                              mast_after=mast_of(decided(model, Y)[0]), mast_X=mast_of(X),
                              limit_hits=sum(s[2] == 9 for s in search.SOLVES), seconds=round(time.perf_counter()-t))
    if "swapx" in parts:                            # the one-line swap, tried on the found tree's wrong lines only
        search.SOLVES.clear()
        t = time.perf_counter()
        Y, info = search.node_swap(model, X, K, LONG, keep=[C for C in X if C not in wrong])
        out["swapx"] = dict(wrong=len(wrong), mast_X=mast_of(X), mast_after=mast_of(decided(model, Y)[0]), swaps=[dict(old=len(s["old"]), new=len(s["new"]),
                                                          gain=round(s["gain"]*half, 2),
                                                          new_true=tuple(sorted(i for i in s["new"] if i < n)) in Tm)
                                                     for s in info["swaps"]],
                            limit_hits=sum(s[2] == 9 for s in search.SOLVES), solves=len(search.SOLVES),
                            seconds=round(time.perf_counter()-t))
    if "pairx" in parts:                            # the pair swap's step (search.pair_swap) on each wrong line
        from ptid.method.model import Fitter
        from ptid.method.sets import basis, children
        search.SOLVES.clear()
        t = time.perf_counter()
        current, tries = Fitter(model, X).crit(X), []
        for L in wrong:
            rest = [C for C in X if C != L]
            family = canonical([*basis(leaves), *rest])
            parent = min((v for v in family if set(L) < set(v)), key=len)
            kids = children(family, leaves)[parent]
            if len(kids) < 4:
                tries.append(dict(old=len(L), children=len(kids), new=None, gain=None))
                continue
            wide = len(kids) > K
            own = {a for a, kid in enumerate(kids) if set(kid) <= set(L)}
            found, _, status, _ = search.node_miqp_multi(model, rest, kids, LONG, lines=2,
                                                         gamma=GAMMA if wide else 0., start=[own])
            new = [tuple(C) for C in found]
            price = search.node_price(model, len(kids), GAMMA) if wide else 0.
            value = Fitter(model, [*family, *new]).crit([*rest, *new])+(len(new)-1)*price if new else None
            tries.append(dict(old=len(L), children=len(kids), new=[len(C) for C in new], status=status,
                              new_true=[tuple(sorted(i for i in C if i < n)) in Tm for C in new],
                              gain=None if value is None else round((current-value)*half, 2)))
        out["pairx"] = dict(tries=tries, limit_hits=sum(s[2] == 9 for s in search.SOLVES),
                            seconds=round(time.perf_counter()-t))
    if "swap" in parts:
        search.SOLVES.clear()
        t = time.perf_counter()
        _, info = search.node_swap(model, X, K, LONG)
        out["swap"] = dict(swaps=[dict(old=len(s["old"]), new=len(s["new"]), gain=round(s["gain"]*half, 2))
                                  for s in info["swaps"]],
                           limit_hits=sum(s[2] == 9 for s in search.SOLVES), solves=len(search.SOLVES),
                           seconds=round(time.perf_counter()-t))
    if "pair" in parts:
        search.SOLVES.clear()
        t = time.perf_counter()
        _, info = search.pair_swap(model, X, K, LONG, node_gamma=GAMMA)
        s = info["swap"]
        out["pair"] = dict(swap=None if s is None else dict(old=len(s["old"]), new=[len(C) for C in s["new"]],
                                                            gain=round(s["gain"]*half, 2)),
                           tried=info["tried"], limit_hits=sum(s[2] == 9 for s in search.SOLVES),
                           seconds=round(time.perf_counter()-t))
    return out


def job(path, r, trees, parts):
    """The census's search trees of row r: rebuild the model each was made from (the meters as run), then check."""
    from ptid.runs import households, main_cases as mc, probe_cert as P
    from ptid.runs.node_study import Simulator
    from error_census import name_of
    from wrong_cert_check import feeder, model_for
    name, out = name_of(r), []
    if "arms" in r:
        f = feeder(r, 8)
        x = r["arms"][mc.proposed_arm(r["arms"])]
        label = next(t for t in trees if "+0" in t)
        model = model_for(Simulator(f).history(), x["tree"], f.n, r.get("load_modelled"))
        pre = [u["line"] for u in x.get("undecided") or []]+[list(C) for C in x.get("pruned") or []]
        out.append(dict(tree=label, **check(f, model, x["tree"], parts, pre)))
        return [dict(file=Path(path).name, feeder=name, **c) for c in out]
    S = r["splits"]["1"]
    pool, layout, draw, _, seed = name.replace("main_edp_", "").split("_")
    f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
    f = replace(f, hours=S.get("hours") or f.hours, pf=mc.pf_of(S))
    start = f.hours-24
    D = start//24
    sides = [(f"{D} days, start", S["start"]), *((f"{D}+{d+1} end", day) for d, day in enumerate(S["days"]))]
    sim = Simulator(f)
    datas = [sim.hours(0, start)]
    for d, day in enumerate(S["days"]):
        datas.append(P.rebuild_day(f, sim, datas[-1], start+24*d, day["hourly"], households.kind_of(S.get("switches"))))
    for j, (label, x) in enumerate(sides):
        if label in trees:
            model = model_for(datas[j], x["tree"], f.n, x.get("load") is not None)
            pre = [u["line"] if isinstance(u, dict) else u for u in x.get("undecided") or []]
            out.append(dict(tree=label, **check(f, model, x["tree"], parts, pre)))
    return [dict(file=Path(path).name, feeder=name, **c) for c in out]


def summary(*paths):
    """One table over the rows of every OUT given (the fast parts' file and the long parts' file)."""
    by = {}
    for path in paths:
        for c in map(json.loads, open(path)):
            by.setdefault((c["file"], c["feeder"], c["tree"]), {}).update(c)

    def compound(x):
        tail = "yes" if x["reaches_truth"] else "no (%d missing, %d extra)" % (x["missing"], x["extra"])
        return "%+.1f, %s" % (x["dH"], tail)

    def exact(x):
        tail = "yes" if x["is_truth"] else "no (%d missing, %d extra)" % (x["missing"], x["extra"])
        return "%+.1f, %s, status %s" % (x["dH"], tail, x["status"])

    def scan(x):
        return "%+.1f, %s, %d/%d" % (x["gain"], "yes" if x["certified"] else "no", x["limit_hits"], x["solves"])

    def swap(x):
        return ", ".join("%+.1f" % s["gain"] for s in x["swaps"]) or "none"

    def pair(x):
        return "none" if x["swap"] is None else "%+.1f" % x["swap"]["gain"]

    def swapx(x):
        if not x["wrong"]:
            return "no wrong line"
        sw = ", ".join("%+.1f%s" % (s["gain"], " (true)" if s["new_true"] else "") for s in x["swaps"]) or "none"
        return sw if "mast_after" not in x else "%s; MAST %d -> %d" % (sw, x["mast_X"], x["mast_after"])

    def swappre(x):
        sw = ", ".join("%+.1f%s" % (s["gain"], " (true)" if s["new_true"] else "") for s in x["swaps"]) or "none"
        return "%s; MAST %d -> %d" % (sw, x["mast_X"], x["mast_after"])

    def pairx(x):
        out = []
        for t in x["tries"]:
            if t["gain"] is None:
                out.append("%d: -" % t["old"])
            else:
                out.append("%d: %+.1f%s" % (t["old"], t["gain"], " (true)" if t["new"] and all(t["new_true"]) else ""))
        return ", ".join(out) or "no wrong line"

    def dec(x):
        return "%d / %d (%s), dH %+.1f" % (x["mast_X"], x["mast_Td"], "same tree" if x["same"] else
                                           "%d apart" % x["X_vs_Td"], x["dH"])

    print("dH: H(found) - H(truth). decided: MAST meters of the found tree / of the truth after the decided step (what a "
          "perfect search delivers), and H(found) - H(that tree). lost: the meters the search loses against it. compound: "
          "one-line moves over the found and true lines from the found tree. exact: the tree MIQP over those lines. "
          "scan, swap, pair: line generation, the one-line swap and the pair swap at the found tree, 960 s per node MIQP "
          "(best gain in H units after the wide-node price; certified; solves at the limit).\n")
    print("| case | tree | dH | decided | lost | compound | exact | scan | swapx | swappre | pairx | swap | pair |")
    print("| --- | --- | ---: | --- | ---: | --- | --- | --- | --- | --- | --- | --- | --- |")
    for (fl, name, t), c in sorted(by.items(), key=lambda kv: -kv[1]["dH"]):
        d = c.get("decided")
        cells = [fl.removesuffix(".jsonl").replace("e7_", "")+" "+name.replace("main_edp_test_", ""), t,
                 "%+.1f" % c["dH"], "-" if d is None else dec(d),
                 "-" if d is None else str(max(0, d["mast_X"]-d["mast_Td"]))]
        for key, fn in (("compound", compound), ("exact", exact), ("scan", scan), ("swapx", swapx), ("swappre", swappre), ("pairx", pairx),
                        ("swap", swap), ("pair", pair)):
            cells.append("-" if c.get(key) is None else fn(c[key]))
        print("| " + " | ".join(cells) + " |")


def main():
    if sys.argv[1] == "--summary":
        return summary(*sys.argv[2:])
    out, workers, parts, census, files = sys.argv[1], int(sys.argv[2]), set(sys.argv[3].split(",")), sys.argv[4], \
        sys.argv[5:]
    from error_census import name_of
    want = {}
    for c in map(json.loads, open(census)):
        if c.get("cls") == "search":
            want.setdefault((c["file"], c["feeder"]), []).append((c["tree"], c["dH"]))
    keys = {"priced": "dH_priced", "decided": "decided", "compound": "compound", "swapx": "swapx", "pairx": "pairx",
            "swappre": "swappre", "exact": "exact", "scan": "scan", "swap": "swap",
            "pair": "pair"}
    done = set()
    if Path(out).exists():
        done = {(c["file"], c["feeder"], c["tree"]) for c in map(json.loads, open(out))
                if all(keys[p] in c for p in parts)}
    jobs = []
    for p in files:
        for x in open(p):
            if x.strip():
                r = json.loads(x)
                key = (Path(p).name, name_of(r))
                trees = [t for t, _ in want.get(key, []) if (*key, t) not in done]
                if trees:
                    jobs.append((max(dh for t, dh in want[key]), p, r, trees))
    jobs.sort(key=lambda j: -j[0])                    # the largest dH first
    with ProcessPoolExecutor(workers) as pool, open(out, "a") as fo:
        futs = {pool.submit(job, p, r, trees, parts): (p, name_of(r)) for _, p, r, trees in jobs}
        for fu in as_completed(futs):
            p, name = futs[fu]
            try:
                res = fu.result()
            except Exception as e:
                print(f"{Path(p).name} {name}: {e!r}", flush=True)
                continue
            for c in res:
                fo.write(json.dumps(c)+"\n")
                print(f"{Path(p).name} {name} {c['tree']}: " + json.dumps({k: v for k, v in c.items()
                                                                          if k not in ("file", "feeder", "tree")}),
                      flush=True)
            fo.flush()


if __name__ == "__main__":
    main()
