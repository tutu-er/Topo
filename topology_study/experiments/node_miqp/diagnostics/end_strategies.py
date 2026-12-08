"""Search strategies after the end steps, tested on the development seeds only (the user, 2026-12-07: "check the
two strategies respectively, and if plain swap pass has no effect, maybe we should drop it"). Both come from the E7
search check (search_check.py; EXPERIMENTS.md, "Why the search stops short"). Neither is adopted: the method code
(ptid/method) and its rows are unchanged, E7's cases (seeds 91-92) are never used here, and nothing here may tune the
frozen method.

Each strategy starts from a tree that the proposed arm (X240) delivered in a row, on the model that tree was made from
(the meters as run; a probing day's data rebuilt as search_check.py does), with X240's own settings (240 s per node
MIQP, K = 9, wide-node price 0.5, the tree MIQP as in the first solve):
  SW  the plain swap pass after the end steps: the passes' swaps (identify.swaps: each line, largest first, swapped for
      the best union at its parent, pass after pass until none pays) on the delivered tree; when a swap is made, the end
      steps again (finish: the root swap and the one-meter polish; prune; the decided step), then the swaps again; at
      most ROUNDS times.
  EP  whole passes after the end steps (added 2026-12-07, after the branch audit, branch_audit.py and false_origin.py:
      on E7's M2p_0 s92 6 + 0 the 35-meter false line is a pass-0 line that the end steps' one-meter polish changed,
      and no pass follows the end steps): identify.passes from the delivered tree (line generation and the selection,
      the swaps, until a pass changes nothing), then the end steps again; at most ROUNDS rounds. SW is its swaps
      alone.
  RS  an exact re-selection over a pool that holds lines crossing the tree. The candidates: the delivered tree, its
      pruned and undecided lines, the vote pool (the builders' lines with 3 or more votes on the same data, identify's
      line 4), the lines the passes added or swapped in (x + 0 rows record them), and every line's drop-one lines: for
      each line L of 4 or more meters whose parent (L out) has 4 or more children, the best one or two sibling lines at
      that parent (search.node_miqp_multi started from L, as the pair swap does), which may cross L. The tree MIQP over
      all candidates, warm from the delivered tree (identify.solve); when its tree differs, the passes from it
      (identify.passes until a pass changes nothing, the candidates as their pool), then the end steps.
  SP  the split proposal (added 2026-12-07 after T2 and T3, root_split_probe.py): at the root's largest line L, the
      two-line node MIQP with both lines used and their union within d children of L (env SPLIT_D, SPLIT_SECONDS,
      SPLIT_THREADS; T3b: d = 2, 960 s, 4 threads). When the best pair lowers H, it replaces L; then identify.passes
      from it and the end steps. On M2p_1 s81 8 + 0 the true cabinet pair is at d = 2 and lowers H by 28.9, while each
      true line alone raises it, so no one-line step reaches it.
Per tree and strategy: before and after, the MAST meters (the meters kept in the agreement) against the truth, the
wrong and missing lines (meter sizes), H - H(truth), and the benchmark: the MAST meters of the truth after the decided
step (what a perfect search delivers). A rung's x + 1 end tree is changed after its day; the day (planned from the
start tree) is not replayed.

Run from topology_study (PYTHONPATH set):
    python -B experiments/node_miqp/diagnostics/end_strategies.py OUT WORKERS PARTS TREES ROWS [ROWS ...]
    python -B experiments/node_miqp/diagnostics/end_strategies.py --summary OUT [OUT ...]
PARTS: SW, EP, RS, SP, comma-separated. TREES: x+0 (an x + 0 row's tree), start (a rung's x-day start tree), end (a rung's x + 1 end tree),
comma-separated (x+0,start,end). Rows already in OUT for the same (file, case, tree, part) are skipped. With the environment variable ONLY (a
file of "rows file|case|tree" lines), only those trees.
"""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

ROUNDS = 3                   # SW: at most this many rounds of swaps, then the end steps
MIN_METERS, MIN_KIDS = 4, 4  # RS's drop-one lines: the pair swap's rule (search.pair_swap)


def on_meters(tree, n):
    return {C for C in (tuple(sorted(i for i in D if i < n)) for D in tree) if 2 <= len(C) < n}


def end_steps(model, lines, st):
    """main_cases.one's end steps for X240: finish (root swap, one-meter polish), prune, the decided step."""
    from ptid.runs import main_cases as mc
    from ptid.runs.node_probe2 import decided, finish
    lines = [tuple(C) for C in finish(model, lines, st.node_seconds)[0]]
    lines, _ = mc.prune(model, lines)
    lines, _ = decided(model, lines)
    return [tuple(C) for C in lines]


def sw(model, X, st, Tm):
    from ptid.method.identify import swaps
    from ptid.method.sets import canonical
    n, half, rounds = model.n, model.N/2, []
    for _ in range(ROUNDS):
        Y, info = swaps(model, X, [], st)
        if not info["swaps"]:
            break
        Z = end_steps(model, Y, st)
        rounds.append([dict(old=len(s["old"]), new=len(s["new"]), gain=round(s["gain"]*half, 2),
                            new_true=tuple(sorted(i for i in s["new"] if i < n)) in Tm) for s in info["swaps"]])
        if set(canonical(Z)) == set(canonical(X)):
            break
        X = Z
    return X, dict(rounds=rounds)


def ep(model, X, st, Tm):
    """EP: whole passes after the end steps (identify.passes: line generation and the selection, the swaps, until a
    pass changes nothing), then the end steps again; at most ROUNDS rounds, until the end steps return the tree they
    started from."""
    from ptid.method.identify import passes
    from ptid.method.sets import canonical, lines_of
    n, rounds = model.n, []
    for _ in range(ROUNDS):
        Y, _, rec, stop = passes(model, lines_of(X, model.leaves), lines_of(X, model.leaves), st)
        added = [C for p in rec for C in p["price"]["added"]]
        swapped = [s for p in rec for s in p.get("swap", {}).get("swaps", [])]
        Z = end_steps(model, Y, st)
        rounds.append(dict(passes=len(rec), added=[len([i for i in C if i < n]) for C in added],
                           added_true=sum(tuple(sorted(i for i in C if i < n)) in Tm for C in added),
                           swaps=[(len(s["old"]), len(s["new"])) for s in swapped],
                           changed=set(canonical(Z)) != set(canonical(X))))
        if set(canonical(Z)) == set(canonical(X)):
            break
        X = Z
    return X, dict(rounds=rounds)


def rs(model, X, st, data, extra):
    from ptid.method import search
    from ptid.method.builders import builder_trees
    from ptid.method.identify import passes, solve, with_load
    from ptid.method.model import balance
    from ptid.method.sets import basis, canonical, children, crossing_map, lines_of
    leaves, n = model.leaves, model.n
    t = time.perf_counter()
    u = balance(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"]) if leaves > n else None
    trees = builder_trees(data["P"], data["Q"], data["Y"], data["V0sq"], u)
    votes = Counter(C for T in trees for C in set(canonical(T)))
    groupings = canonical(C for C in canonical(C for T in trees for C in T) if votes[C] >= st.first_votes)
    pool = with_load(groupings, n) if leaves > n else groupings
    drop, tried = [], 0
    for L in sorted(X, key=lambda C: (-len(C), C)):
        if len([i for i in L if i < n]) < MIN_METERS:
            continue
        rest = [C for C in X if C != L]
        family = canonical([*basis(leaves), *rest])
        parent = min((v for v in family if set(L) < set(v)), key=len)
        kids = children(family, leaves)[parent]
        if len(kids) < MIN_KIDS:
            continue
        wide = len(kids) > st.K
        own = {a for a, kid in enumerate(kids) if set(kid) <= set(L)}
        found, _, _, _ = search.node_miqp_multi(model, rest, kids, st.node_seconds, lines=2,
                                                gamma=st.node_gamma if wide else 0., start=[own])
        drop += [tuple(C) for C in found]
        tried += 1
    t_drop = time.perf_counter()-t
    cands = lines_of([*X, *extra, *pool, *drop], leaves)
    t = time.perf_counter()
    sel, info = solve(model, cands, [frozenset(X)], st.first_seconds, st)
    crosses = crossing_map(lines_of([*cands, *X], leaves))
    out = dict(candidates=len(cands), vote_pool=len(pool), drop_tried=tried, drop_lines=len(set(drop)-set(X)),
               crossing=sum(1 for C in cands if any(D in crosses.get(C, ()) for D in X)),
               selected_crossing=sum(1 for C in sel if any(D in crosses.get(C, ()) for D in X)),
               status=info["status"], gap_closed=info["gap_closed"], seconds_drop=round(t_drop),
               seconds_select=round(time.perf_counter()-t))
    if set(canonical(sel)) == set(canonical(X)):
        return X, dict(out, changed=False)
    t = time.perf_counter()
    tree, _, rounds, stop = passes(model, sel, cands, st)
    out.update(changed=True, passes=len(rounds), stop=stop, seconds_passes=round(time.perf_counter()-t))
    return end_steps(model, tree, st), out


def sp(model, X, st, Tm):
    """SP (T3b): the split proposal at the root's largest line L (root_split_probe.split_miqp): the two-line node MIQP
    with both lines used and their union within SPLIT_D children of L (env SPLIT_D, SPLIT_SECONDS, SPLIT_THREADS; T3b:
    2, 960 s, 4 threads). When the best pair lowers H, it replaces L; then identify.passes from it and the end steps."""
    import root_split_probe as R
    from ptid.method.identify import passes
    from ptid.method.sets import basis, canonical, children, lines_of
    from ptid.runs.node_study import score
    leaves, n = model.leaves, model.n
    X = lines_of(X, leaves)
    top = [C for C in X if not any(set(C) < set(D) for D in X)]
    if not top:
        return X, dict(applied=None, found={})
    L = max(top, key=len)
    rest = [C for C in X if C != L]
    kids = children(canonical([*basis(leaves), *rest]), leaves)[tuple(range(leaves))]
    own = {a for a, kid in enumerate(kids) if set(kid) <= set(L)}
    gamma = st.node_gamma if len(kids) > st.K else 0.
    HX, best = score(model, X), None
    out = dict(L=len([i for i in L if i < n]), L_true=tuple(sorted(i for i in L if i < n)) in Tm, children=len(kids),
               found={})
    for dist in R.DISTANCES:
        t = time.perf_counter()
        pair, value, status, bound = R.split_miqp(model, rest, kids, R.SECONDS, own, dist, gamma, threads=R.THREADS)
        got = dict(status=status, seconds=round(time.perf_counter()-t))
        if pair:
            dH = score(model, lines_of([*rest, *pair], leaves))-HX
            got.update(lines=[len([i for i in C if i < n]) for C in pair], dH=round(dH, 2),
                       true=[tuple(sorted(i for i in C if i < n)) in Tm for C in pair])
            if dH < 0 and (best is None or dH < best[0]):
                best = (dH, pair, dist)
        out["found"]["d = %d" % dist] = got
    if best is None:
        return X, dict(out, applied=None)
    t = time.perf_counter()
    tree, _, rounds, stop = passes(model, lines_of([*rest, *best[1]], leaves), lines_of([*X, *best[1]], leaves), st)
    Y = end_steps(model, tree, st)
    return Y, dict(out, applied=dict(d=best[2], dH=round(best[0], 2), passes=len(rounds), stop=stop,
                                     seconds=round(time.perf_counter()-t)))


def job(path, r, label, part):
    """One tree of row r (label: the x + 0 tree or the rung's end tree) and one strategy."""
    from ptid.method import mast, search
    from ptid.method.identify import place_load
    from ptid.method.sets import canonical, lines_of
    from ptid.runs import households, main_cases as mc, probe_cert as P
    from ptid.runs.node_probe2 import decided, on_leaves
    from ptid.runs.node_study import Simulator, score
    from wrong_cert_check import feeder, model_for, name_of
    name = name_of(r)
    if "arms" in r:
        f = feeder(r, 8)
        data = Simulator(f).history()
        x = r["arms"][mc.proposed_arm(r["arms"])]
        model = model_for(data, x["tree"], f.n, r.get("load_modelled"))
        extra = [*[u["line"] for u in x.get("undecided") or []], *(x.get("pruned") or []),
                 *[C for p in x.get("passes") or [] for C in p.get("added", [])],
                 *[s["new"] for s in x.get("swaps") or []]]
        st = mc.arm_settings(mc.limits(r.get("limits", "mid")))["X240"]
    else:
        S = r["splits"]["1"]
        pool, layout, draw, _, seed = name.replace("main_edp_", "").split("_")
        f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
        f = replace(f, hours=S.get("hours") or f.hours, pf=mc.pf_of(S))
        start = f.hours-24*len(S["days"])
        sim = Simulator(f)
        data = sim.hours(0, start)
        if label.endswith("start"):             # the x-day start tree, on the passive days alone
            x = S["start"]
        else:
            for d, day in enumerate(S["days"]):
                data = P.rebuild_day(f, sim, data, start+24*d, day["hourly"], households.kind_of(S.get("switches")))
            x = S["days"][-1]
        model = model_for(data, x["tree"], f.n, x.get("load") is not None)
        extra = [u["line"] if isinstance(u, dict) else u for u in x.get("undecided") or []]
        st = mc.arm_settings(mc.limits("mid"))["X240"]
    search.THREADS = st.node_threads
    n, leaves = f.n, model.leaves

    def placed(groupings):          # a meter tree as lines; with the load modelled, the load at its best place
        M = canonical(on_meters(groupings, n))
        return lines_of(place_load(model, M)[0] if leaves > n else M, leaves)

    Tm = on_meters(canonical(f.truth()[0]), n)
    T = placed(Tm)
    Td = decided(model, T)[0]
    hT, hTd = score(model, T), score(model, Td)
    X = placed(x["tree"])
    extra = lines_of(on_leaves(canonical(tuple(C) for C in extra), model), leaves)

    from search_check import priced
    pTd = priced(model, Td)

    def measure(lines):             # dP_benchmark: as dH_benchmark, with each wide-node line's price (the search's
        Xm = on_meters(lines, n)    # own objective; > 0: the benchmark is better by it too, so a search loss)
        h = score(model, lines)
        return dict(mast=n-mast.agreement(sorted(Xm), sorted(Tm), n)[0], wrong=sorted(len(C) for C in Xm-Tm),
                    missing=sorted(len(C) for C in Tm-Xm), dH=round(h-hT, 2), dH_benchmark=round(h-hTd, 2),
                    dP_benchmark=round(priced(model, lines)-pTd, 2))

    t0 = time.perf_counter()
    if part == "SW":
        Y, info = sw(model, X, st, Tm)
    elif part == "EP":
        Y, info = ep(model, X, st, Tm)
    elif part == "SP":
        Y, info = sp(model, X, st, Tm)
    else:
        Y, info = rs(model, X, st, data, extra)
    Y = lines_of(Y, leaves)
    return dict(file=Path(path).name, feeder=name, tree=label, part=part, n=n,
                benchmark=n-mast.agreement(sorted(on_meters(Td, n)), sorted(Tm), n)[0],
                before=measure(X), after=measure(Y), same=on_meters(Y, n) == on_meters(X, n), info=info,
                seconds=round(time.perf_counter()-t0))


def summary(*paths):
    rows = [json.loads(x) for p in paths for x in open(p)]
    print("MAST meters against the truth, before and after each strategy (applied to the delivered tree). benchmark: "
          "the truth after the decided step. lost: meters below the benchmark.\n")
    print("| part | rows | trees | changed | MAST better | MAST worse | meters gained | meters lost | lost to the "
          "benchmark before -> after | wrong lines before -> after |")
    print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |")
    groups = {}
    for c in rows:
        groups.setdefault((c["part"], c["file"]+" "+c["tree"]), []).append(c)
    for (part, src), cs in sorted(groups.items()):
        d = [c["after"]["mast"]-c["before"]["mast"] for c in cs]
        lost = lambda k: sum(max(0, c["benchmark"]-c[k]["mast"]) for c in cs)
        print("| %s | %s | %d | %d | %d | %d | %d | %d | %d -> %d | %d -> %d |" % (
            part, src, len(cs), sum(not c["same"] for c in cs), sum(v > 0 for v in d), sum(v < 0 for v in d),
            sum(v for v in d if v > 0), -sum(v for v in d if v < 0), lost("before"), lost("after"),
            sum(len(c["before"]["wrong"]) for c in cs), sum(len(c["after"]["wrong"]) for c in cs)))
    print("\nChanged trees:\n")
    print("| part | rows | case | MAST before -> after (benchmark) | wrong before -> after | missing before -> after | "
          "H - H(benchmark) before -> after | info |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- |")
    for c in sorted(rows, key=lambda c: (c["part"], c["file"], c["tree"], c["feeder"])):
        if c["same"]:
            continue
        b, a = c["before"], c["after"]
        i = c["info"]
        if c["part"] == "SW":
            note = "; ".join(", ".join("%d->%d %+.1f%s" % (s["old"], s["new"], s["gain"], " (true)" if s["new_true"]
                                                           else "") for s in rd) for rd in i["rounds"])
        elif c["part"] == "EP":
            note = "; ".join("%d passes, added %s (%d true), swaps %s" % (
                rd["passes"], rd["added"], rd["added_true"], ", ".join("%d->%d" % tuple(s) for s in rd["swaps"]) or "none")
                for rd in i["rounds"])
        elif c["part"] == "SP":
            a_ = i.get("applied") or {}
            note = "L %d, split d=%s dH %s, %s passes" % (i["L"], a_.get("d"), a_.get("dH"), a_.get("passes"))
        else:
            note = "%d candidates, %d crossing, %d selected crossing, %d passes" % (
                i["candidates"], i["crossing"], i["selected_crossing"], i.get("passes", 0))
        print("| %s | %s %s | %s | %d -> %d (%d) | %s -> %s | %s -> %s | %+.1f -> %+.1f | %s |" % (
            c["part"], c["file"].removesuffix(".jsonl"), c["tree"], c["feeder"].replace("main_edp_dev_", ""),
            b["mast"], a["mast"], c["benchmark"], b["wrong"], a["wrong"], b["missing"], a["missing"],
            b["dH_benchmark"], a["dH_benchmark"], note))


def main():
    if sys.argv[1] == "--summary":
        return summary(*sys.argv[2:])
    out, workers, parts, kinds, files = sys.argv[1], int(sys.argv[2]), sys.argv[3].split(","), \
        set(sys.argv[4].split(",")), sys.argv[5:]
    from wrong_cert_check import name_of
    import os
    only = None                     # ONLY: a file of "rows file|case|tree" lines; only those trees (the imperfect first)
    if os.environ.get("ONLY"):
        only = {tuple(x.rstrip("\n").split("|")) for x in open(os.environ["ONLY"]) if x.strip()}
    done = set()
    if Path(out).exists():
        done = {(c["file"], c["feeder"], c["tree"], c["part"]) for c in map(json.loads, open(out))}
    jobs = []
    for p in files:
        for x in open(p):
            if not x.strip():
                continue
            r = json.loads(x)
            if "arms" in r:
                labels = ["%d+0" % (r["feeder"]["hours"]//24)] if "x+0" in kinds else []
            else:
                S = r["splits"]["1"]
                D = (S["hours"]-24*len(S["days"]))//24
                labels = (["%d days, start" % D] if "start" in kinds else []) + \
                    (["%d+%d end" % (D, len(S["days"]))] if "end" in kinds else [])
            for label in labels:
                if only is not None and (Path(p).name, name_of(r), label) not in only:
                    continue
                for part in parts:
                    if (Path(p).name, name_of(r), label, part) not in done:
                        jobs.append((parts.index(part), -r["feeder"]["n"] if isinstance(r["feeder"], dict) else 0,
                                     p, r, label, part))
    jobs.sort(key=lambda j: j[:2])                  # SW first (cheap), the largest feeders first
    print(f"{len(jobs)} jobs", flush=True)
    with ProcessPoolExecutor(workers) as pool, open(out, "a") as fo:
        futs = {pool.submit(job, p, r, label, part): (p, name_of(r), label, part) for _, _, p, r, label, part in jobs}
        for fu in as_completed(futs):
            p, name, label, part = futs[fu]
            try:
                c = fu.result()
            except Exception as e:
                import traceback
                print(f"{Path(p).name} {name} {label} {part}: FAILED {e!r}\n{traceback.format_exc()}", flush=True)
                continue
            fo.write(json.dumps(c)+"\n")
            fo.flush()
            print(f"{Path(p).name} {name} {label} {part}: MAST {c['before']['mast']} -> {c['after']['mast']} "
                  f"(benchmark {c['benchmark']}), {c['seconds']} s", flush=True)


if __name__ == "__main__":
    main()
