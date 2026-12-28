"""PROP under more voltage noise, other cabinet cables and other layouts, eight passive days, with SB on the same data
(experiments/node_miqp/P3/PLAN_ROBUSTNESS.md). Offline and development evidence only: no probing day, no change to PROP.

  base ROWS OUT.jsonl            the stored rows the run compares with (PROP and SB at the normal condition), reduced
  list [--seeds S]               the runs, by condition and arm (S: 81,82,83,84,85,86)
  run BASE.jsonl OUT --workers N [--seeds S] [--hours H]     seed 81, the gate, then the rest; restartable
  read BASE.jsonl OUT            the registered measures (needs paper/scripts on PYTHONPATH)

Conditions. noise15, noise20: the hourly noise of every voltage reading times 1.5 and 2 (main_cases' --v-noise; the
same draws, scaled). cable05, cable20: the true resistance and reactance of the cabinet cables times 0.5 and 2
(--cable-scale); PROP estimates impedances and is given none. other: four other layouts at the normal condition. same:
the normal condition again, only to check that this code returns the stored trees.

Arms: PROP = main_cases arm WGT; SB. Each run is main_cases.one on one case with one arm.

Run budget (`budget`). PROP allows 3600 s for each node MIQP and the first tree's MIQP. With more noise hundreds of
node MIQPs stop at any limit, so a run could last days. Here a node MIQP gets its 3600 s while the run is younger than
2 h, 240 s until 3 h, and 60 s after that. Nothing else changes. No PROP run at the normal condition reached 2 h (96
runs, longest 1.5 h), so there the budget changes nothing; every row says how many solves were cut."""

import argparse
import hashlib
import json
import os
import sys
import time
import traceback
from collections import Counter, defaultdict
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from dataclasses import replace
from pathlib import Path

sys.path.append(str(Path(__file__).resolve().parents[1]/"certificates"))
import certificates as K  # noqa: E402  (the one definition of a certificate count)

LAYOUTS = ("A1", "A2s2", "A2p", "N0", "M1", "M2s", "M2p", "M0")
CABINETS = tuple(x for x in LAYOUTS if x not in ("N0", "M0"))       # N0 and M0 have no cabinet cable: unchanged
OTHER, OTHER_SEEDS = ("A2s", "A1b", "A2s3", "A2p2"), (81, 82, 83, 84, 85, 86)
CONDITIONS = {"same": (1., 1.), "noise15": (1.5, 1.), "noise20": (2., 1.), "cable05": (1., .5), "cable20": (1., 2.),
              "other": (1., 1.)}                                     # (voltage noise, cabinet cables), times
ARMS = {"PROP": "WGT", "SB": "SB"}
STEPS = ((2*3600., 3600.), (3*3600., 240.), (float("inf"), 60.))     # until this age of the run: at most this per MIQP
SAME = ("main_edp_dev_A1_0_n52_s81", "main_edp_dev_M1_0_n52_s81")    # repeated at the normal condition
HOURS = dict(noise20=3., cable05=1.5, noise15=1.2, other=.4, same=.3, cable20=.3)      # for the order of the runs only


def make(cond, layout, seed, draw):
    from ptid.runs import main_cases as mc
    if seed not in range(81, 87):
        raise SystemExit(f"refused: seed {seed}")
    f, (noise, cable) = mc.make_main(layout, seed, draw, "dev"), CONDITIONS[cond]
    if f.hours != 192:
        raise SystemExit(f"{f.name}: {f.hours} hours")
    return replace(f, v_noise=f.v_noise*noise, roots=tuple((c, r*cable, p) for c, r, p in f.roots))


def jobs(seeds):
    """(stage, condition, layout, seed, draw, arm), stage 1 = seed 81 (with the repeats), stage 2 = the rest."""
    out = [(1, "same", x, 81, 0, a) for x in ("A1", "M1") for a in ARMS]
    for s in seeds:
        for c in ("noise15", "noise20", "cable05", "cable20"):
            out += [(1 if s == 81 else 2, c, x, s, k, a) for x in (CABINETS if c.startswith("cable") else LAYOUTS)
                    for k in (0, 1) for a in ARMS]
    out += [(2, "other", x, s, k, "PROP") for x in OTHER for s in OTHER_SEEDS for k in (0, 1)]
    return out


def expected(j):
    """Rough hours, for the order of the runs only (long ones first)."""
    _, c, x, s, k, a = j
    return (.1 if a == "SB" else HOURS[c])*(1.6 if x in ("A2p", "M2p", "A2p2") else 1.)*(1.3 if x[0] == "M" else 1.)


def key(j):
    return "|".join(map(str, j[1:]))


class Budget:
    """search._params with the time limit of the run's age; counts the solves it shortened."""

    def __init__(self, params, steps, clock=time.perf_counter):
        self.params, self.steps, self.clock, self.t0, self.cut = params, steps, clock, clock(), Counter()

    def __call__(self, m, seconds, seed):
        age = self.clock()-self.t0
        limit = next(s for until, s in self.steps if age < until)
        if limit < seconds:
            self.cut[int(limit)] += 1
        return self.params(m, min(seconds, limit), seed)


def digest(*arrays):
    h = hashlib.md5()
    for a in arrays:
        h.update(a.tobytes())
    return h.hexdigest()


def solve(j, stub=None):
    """One run: main_cases.one, and what the reading needs beside it."""
    import numpy as np
    from ptid.method import search
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import Simulator, model_of, score
    stage, cond, layout, seed, draw, arm = j
    f, plain = make(cond, layout, seed, draw), make("same", layout, seed, draw)
    data, usual = Simulator(f).history(), Simulator(plain).history()
    noise, cable = CONDITIONS[cond]
    pq = digest(data["P"], data["Q"]) == digest(usual["P"], usual["Q"])
    assert pq, "the powers differ from the normal condition"
    if cable == 1.:                              # the same draws, scaled: checked on V0, which no cable changes
        quiet = Simulator(plain)
        quiet.meters.base.v_noise = 0.
        z = np.sqrt(quiet.history()["V0sq"])
        a, b = np.sqrt(data["V0sq"])-z, np.sqrt(usual["V0sq"])-z
        assert np.allclose(a, noise*b, rtol=1e-6, atol=1e-12), "the noise is not the normal draws scaled"
    if stub:
        return stub(j, f)
    old = search._params
    search._params = B = Budget(old, STEPS)
    try:
        row = mc.one(f, "mid", 60., (ARMS[arm],))
    finally:
        search._params = old
    model, _ = model_of(data)
    tree, truth = canonical(tuple(C) for C in row["arms"][ARMS[arm]]["tree"]), canonical(f.truth()[0])
    false = []
    if arm == "PROP":                            # every false cabinet line, certified as the method certifies its lines
        import wrong_cert_check as W
        found, bad = W.false_cabinets(f, tree)
        false = W.certify_all(model, found, bad, f.n, 60.)
    row.update(key=key(j), condition=cond, layout=layout, seed=seed, draw=draw, arm=arm, false_cabinets=false,
               data_md5=digest(data["P"], data["Q"], data["Y"], data["V0sq"]), H=dict(found=float(score(model, tree)),
               true=float(score(model, truth))), budget=dict(shortened=dict(B.cut), steps=[list(s) for s in STEPS[:2]]))
    return row


def guarded(j, stub=None):
    t0 = time.time()
    try:
        return dict(solve(j, stub), wall=time.time()-t0)
    except BaseException:
        return dict(key=key(j), failed=traceback.format_exc(), wall=time.time()-t0)


def write(path, row):
    from ptid.runs.node_study import _plain
    with open(path, "a", encoding="utf-8") as f:
        f.write(json.dumps(row, default=_plain)+"\n")
        f.flush()
        os.fsync(f.fileno())


def rows(path):
    return [json.loads(x) for x in open(path, encoding="utf-8") if x.strip()] if Path(path).exists() else []


def lines(tree):
    return sorted(tuple(sorted(C)) for C in tree)


# ------------------------------------------------------------------ the stored rows and the gate
def base(paths, out):
    """The stored rows, reduced: tree, certificate counts, solver log, eta and N, builder trees."""
    n = Counter()
    with open(out, "w", encoding="utf-8", newline="\n") as f:
        for p in paths:
            for r in rows(p):
                for arm, name in (("WGT", "PROP"), ("SB", "SB"), ("WG", "WG-240s")):
                    if arm in r["arms"]:
                        a = r["arms"][arm]
                        f.write(json.dumps(dict(case=r["feeder"]["name"], arm=name, tree=a["tree"],
                                                certified=sum(a.get("certified", [])), seconds=a["seconds"],
                                                solve_log=a.get("solve_log", []), eta=r["penalty"]["eta"],
                                                N=r["penalty"]["N"], beta=r["penalty"]["beta"],
                                                builders=r["builder_trees"]))+"\n")
                        n[name] += 1
    print(dict(n), hashlib.md5(Path(out).read_bytes()).hexdigest())


def problems(R, B):
    """What is wrong with the finished runs R (B: the stored rows by case and arm). Results are not looked at, except
    that the repeats at the normal condition must return the stored trees."""
    bad = [f"{r['key']}: failed" for r in R if r.get("failed")]
    for r in R:
        if r.get("failed"):
            continue
        noise, cable = CONDITIONS[r["condition"]]
        f, a = r["feeder"], r["arms"][ARMS[r["arm"]]]
        want = [("hours", f["hours"], 192), ("penalty", r["penalty"]["kind"], "p2"), ("eta hours", r["penalty"]["eta_hours"], None),
                ("voltage noise", round(f["v_noise"], 9), round(5e-4*noise, 9)), ("changed files", r["code"]["dirty"], False),
                ("N", r["penalty"]["N"], f["n"]*192)]
        want += [("cable", round(x[1], 9), round(.0025*cable, 9)) for x in f["roots"]
                 if r["condition"] in ("cable05", "cable20")]
        bad += [f"{r['key']}: {k} is {x}, not {y}" for k, x, y in want if x != y]
        s = B.get((f["name"], r["arm"]))
        if r["condition"] == "same":
            if s is None or lines(s["tree"]) != lines(a["tree"]):
                bad.append(f"{r['key']}: not the stored tree")
        if r["condition"] in ("same", "other"):
            s = s or B.get((f["name"], "WG-240s"))
            if s is None or abs(s["eta"]-r["penalty"]["eta"]) > 1e-12 or \
                    any(lines(s["builders"][k]) != lines(T) for k, T in r["builder_trees"].items()):
                bad.append(f"{r['key']}: not the stored data")
    return bad


def run(basefile, out, seeds, workers, stub=None, poll=60., hours=12.):
    """Stage 1 longest first; once every stage-1 run that is short is in (all repeats, SB runs and cable20 runs), the
    gate; if it passes, stage 2 follows, so long stage-1 runs do not hold the box. Any problem stops new runs, and so
    does the age of `hours`."""
    B = {(r["case"], r["arm"]): r for r in rows(basefile)}
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    path = out/"rows.jsonl"
    J = jobs(seeds)
    say = lambda *x: print(time.strftime("%FT%TZ", time.gmtime()), *x, flush=True)
    have = {r["key"] for r in rows(path) if not r.get("failed")}
    todo = {n: sorted((j for j in J if j[0] == n and key(j) not in have), key=lambda j: -expected(j)) for n in (1, 2)}
    short = {key(j) for j in J if j[0] == 1 and (j[1] in ("same", "cable20") or j[5] == "SB")}
    say(f"{len(J)} runs, {len(have)} done; seed 81: {len(todo[1])}, then {len(todo[2])}; {workers} workers")
    passed, stop, t0 = False, False, time.time()
    with ProcessPoolExecutor(workers) as pool:
        # the gate's runs first: they are short and the rest of the box is full of long ones at once
        first = sorted(todo[1], key=lambda j: (key(j) not in short, -expected(j)))
        live = {pool.submit(guarded, j, stub): j for j in first}
        while live or (not passed and not stop):
            done, _ = wait(live, timeout=poll, return_when=FIRST_COMPLETED) if live else ((), ())
            for fu in done:
                j, r = live.pop(fu), fu.result()
                write(path, r)
                say(key(j), "FAILED" if r.get("failed") else "", f"{r['wall']/60:.1f} min")
            R = {r["key"]: r for r in rows(path)}.values() if done or not live else ()
            if R:
                bad = problems(R, B)
                if bad:
                    stop = True
                    say("PROBLEMS, no new run starts:", *bad[:10])
                    for fu in list(live):
                        if fu.cancel():
                            live.pop(fu)
                elif not passed and short <= {r["key"] for r in R}:
                    passed = True
                    say(f"GATE PASSED on {len(R)} runs")
                    live.update({pool.submit(guarded, j, stub): j for j in todo[2]})
            if time.time()-t0 > hours*3600 and any([fu.cancel() for fu in live]):
                live = {fu: j for fu, j in live.items() if not fu.cancelled()}
                say(f"{hours} h: no new run starts, {len(live)} still run")
            if not live and not passed:
                stop = True
    R = {r["key"]: r for r in rows(path)}
    bad, missing = problems(R.values(), B), [key(j) for j in J if key(j) not in R]
    say(f"ENDED: {len(R)} of {len(J)} runs, {len(bad)} problems, {len(missing)} missing")
    return 0 if passed and not bad and not missing else 1


# ------------------------------------------------------------------ the reading
def solver(log):
    xs = [x for x in log if x["kind"] in ("node", "tree") and x.get("step") != "certificate"]
    stopped = [x for x in xs if x["status"] != 2]
    return dict(miqps=len(xs), stopped=len(stopped), over_m=sum(x["gap"] is None or x["gap"] > 4.6 for x in stopped),
                max_gap=max((x["gap"] or 0. for x in stopped), default=0.))


def _measure(x):
    import collect as C
    return C.measures(*x)


def records(basefile, out, workers=4):
    """{(condition, method): {case: record}}; the normal condition from the stored rows. 'best builder': the best of
    the nine builders, chosen for each case with the truth."""
    import collect as C
    X, trees = defaultdict(dict), set()
    for r in rows(basefile):
        trees |= {(r["case"], tuple(lines(T))) for T in (r["tree"], *r["builders"].values())}
    for r in rows(Path(out)/"rows.jsonl"):
        if not r.get("failed"):
            trees |= {(r["feeder"]["name"], tuple(lines(T))) for T in
                      (r["arms"][ARMS[r["arm"]]]["tree"], *r["builder_trees"].values())}
    trees = sorted(trees)
    with ProcessPoolExecutor(workers) as pool:       # the MAST of a poor tree takes a second or more
        known = dict(zip(trees, pool.map(_measure, trees, chunksize=8)))
    C.measures = lambda name, tree: dict(known[name, tuple(lines(tree))])

    def best(cond, name, T):
        X[cond, "best builder"][name] = max((C.rec(name, "8+0", "best builder", t) for t in T.values()),
                                            key=lambda x: (x["kept"], x["f1"]))
    for r in rows(basefile):
        cond = "other" if r["case"].split("_")[3] in OTHER else "normal"
        X[cond, r["arm"]][r["case"]] = C.rec(r["case"], "8+0", r["arm"], r["tree"], **(dict(certified=r["certified"], false_cert=None) if r["arm"] != "SB" else {}),
                                              seconds=r["seconds"], **solver(r["solve_log"]), lines=lines(r["tree"]))
        best(cond, r["case"], r["builders"])
    for r in {r["key"]: r for r in rows(Path(out)/"rows.jsonl")}.values():
        cond, layout, seed, draw, arm = r["key"].split("|")
        if cond == "same":
            continue
        if r.get("failed"):                          # it failed again after a restart: no tree, zero meters
            name = make(cond, layout, int(seed), int(draw)).name
            X[cond, arm][name] = C.rec(name, "8+0", arm, None, seconds=0., miqps=0, stopped=0, over_m=0, max_gap=0.,      # no tree: its certificates are not known
                                       H=dict(found=0., true=0.), load=False, shortened=0, lines=[])
            print("FAILED, counted as zero:", r["key"])
            continue
        a, name = r["arms"][ARMS[r["arm"]]], r["feeder"]["name"]
        X[r["condition"], r["arm"]][name] = C.rec(name, "8+0", r["arm"], a["tree"], **C.certs(name, a["tree"], a.get("certified"), K.row_check(r["false_cabinets"])),
                                                  seconds=a["seconds"], **solver(a["solve_log"]), H=r["H"], load=r["load_modelled"],
                                                  shortened=sum(r["budget"]["shortened"].values()),
                                                  lines=lines(a["tree"]))
        best(r["condition"], name, r["builder_trees"])
    return X


def reading(mast, d):
    """The registered words: d = a condition minus the normal one, paired (points)."""
    return "fails" if mast < 80. else "holds" if d["lo"] >= -2. else "degrades"


def better(d):
    return "better" if d["lo"] > 0. and d["gp"] < .05 and d["gbetter"] > d["gworse"] else "not shown better"


def read(basefile, out, workers=4):
    import lib as L
    X, part = records(basefile, out, workers), lambda Y, s: {c: r for c, r in Y.items() if s == "A+M" or r["set"] == s}
    result = {}
    for cond in ("noise15", "noise20", "cable05", "cable20", "other"):
        P = X[cond, "PROP"]
        ref = X["normal", "PROP"]
        want = Counter(j[5] for j in jobs(sorted({r["seed"] for r in P.values()})) if j[1] == cond)
        whole = len(P) == want["PROP"] and (cond == "other" or len(X[cond, "SB"]) == want["SB"])
        print(f"\n== {cond}: {len(P)} cases"+("" if whole else f", INCOMPLETE ({dict(want)} wanted): no reading"))
        for s in (("A", "M", "A+M") if cond != "other" else ("A",)):
            shown = [(cond, "PROP"), (cond, "SB"), (cond, "best builder"), (cond, "WG-240s")]
            Y = {(k, m): {c: r for c, r in part(X[k, m], s).items() if c in P}
                 for k, m in ([("normal", "PROP")] if cond != "other" else [])+shown}
            for (k, m), Z in Y.items():
                if Z:
                    Z = {c: dict(dict(miqps=0, stopped=0, max_gap=0.), **r) for c, r in Z.items()}
                    t, (_, lo, hi) = L.total(Z), L.interval(Z)
                    print(f"  {s:4s} {k:8s} {m:13s} MAST {t['mast']:5.1f}% [{lo:.1f}, {hi:.1f}], path {t['path']:.1f}%, behind "
                          f"{t['behind']:.1f}%, F1 {t['F1']:.3f}, cabinets {t['cab']:.0f}/{t['cabs']:.0f}, false {t['false']:.0f}, "
                          f"certified {L.count(t, 'certified')}, {t['minutes']:.0f} min")
            Q = Y[cond, "PROP"]
            t = L.total(Q)                       # (every PROP record holds its solver counts)
            res = dict(mast=t["mast"], cases=len(Q), against_SB=L.pair(Q, Y[cond, "SB"]))
            if cond == "other":
                lo = L.interval(Q)[1]
                res.update(reading="holds" if lo >= 97. else "fails" if t["mast"] < 80. else "degrades",
                           same_as_240s=sum(Q[c]["lines"] == Y[cond, "WG-240s"][c]["lines"] for c in Q))
                print("  tree equal to the 240 s version's:", res["same_as_240s"], "of", len(Q))
            else:
                res.update(loss=L.pair(Q, part(ref, s)))
                res["reading"] = reading(t["mast"], res["loss"])
                print(f"  {s}: against normal {L.show(res['loss'])}")
            res["SB"] = better(res["against_SB"])
            print(f"  {s}: against SB {L.show(res['against_SB'])}\n  {s}: READING {res['reading']}; {res['SB']} than SB")
            wrong = [c for c, r in Q.items() if r["lines"] != lines(case_truth(c))]
            search = sum(Q[c]["H"]["true"] < Q[c]["H"]["found"]-1e-6 for c in wrong)
            res.update(wrong=len(wrong), search=search, certified=t["certified"], cabinets=t["cabs"], found=t["cab"],
                       false_cert=t["false_cert"],
                       load=sum(bool(r["load"]) for r in Q.values()), over_2h=sum(r["shortened"] > 0 for r in Q.values()),
                       miqps=sum(r["miqps"] for r in Q.values()), stopped=sum(r["stopped"] for r in Q.values()),
                       over_m=sum(r["over_m"] for r in Q.values()))
            print(f"  {s}: certified: {L.count(t, 'certified')} true cabinet lines and {L.count(t, 'false_cert')} false ones; an unmetered "
                  f"load was modelled in {res['load']} runs")
            print(f"  {s}: {len(wrong)} trees not exact; in {search} the true tree scores better (the search missed it), in the "
                  f"others the data prefer the tree found\n  {s}: solver: {res['miqps']} MIQPs, {res['stopped']} stopped, "
                  f"{res['over_m']} of them with a gap above m; runs with shortened limits: {res['over_2h']}")
            result[f"{cond} {s}"] = dict(res, complete=whole)
    json.dump(result, open(Path(out)/"read.json", "w", encoding="utf-8"), indent=1)


def case_truth(name):
    import collect as C
    from ptid.method.sets import canonical
    return canonical(C.case(name).truth()[0])


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("command", choices=("base", "list", "run", "read"))
    p.add_argument("paths", nargs="*")
    p.add_argument("--seeds", type=lambda s: tuple(int(x) for x in s.split(",")), default=(81, 82, 83, 84, 85, 86))
    p.add_argument("--workers", type=int, default=60)
    p.add_argument("--hours", type=float, default=12.)
    a = p.parse_args()
    if a.command == "base":
        base(a.paths[:-1], a.paths[-1])
    elif a.command == "list":
        J = jobs(a.seeds)
        for (n, c, m), k in sorted(Counter((j[0], j[1], j[5]) for j in J).items()):
            print(f"stage {n} {c:8s} {m:5s} {k}")
        print(len(J), "runs,", len({key(j) for j in J}), "distinct")
    elif a.command == "run":
        if 81 not in a.seeds:
            raise SystemExit("seed 81 comes first")
        sys.exit(run(a.paths[0], a.paths[1], a.seeds, a.workers, hours=a.hours))
    else:
        read(*a.paths, min(a.workers, 8))


if __name__ == "__main__":
    main()
